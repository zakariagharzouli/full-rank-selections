"""Comptage exact de formules mixtes XOR/CNF sur un arbre de clauses.

Entrées CLI : DIMACS CNF, ou JSON avec variables, clauses et xor.
Une entrée xor s'écrit [[indices positif...], second_membre].
"""

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def parity(value):
    return value.bit_count() & 1


class Basis:
    """Base GF(2) avec conversion des vecteurs en coordonnées."""

    def __init__(self, vectors=()):
        self.vectors = []
        self.rows = {}
        for vector in vectors:
            rest, coords = self.reduce(vector)
            if rest:
                pivot = rest.bit_length() - 1
                self.rows[pivot] = rest, coords ^ (1 << len(self.vectors))
                self.vectors.append(vector)

    def reduce(self, vector):
        coords = rest = 0
        while vector:
            pivot = vector.bit_length() - 1
            if pivot in self.rows:
                row, part = self.rows[pivot]
                vector ^= row
                coords ^= part
            else:
                bit = 1 << pivot
                rest |= bit
                vector ^= bit
        return rest, coords

    def coordinates(self, vector):
        rest, coords = self.reduce(vector)
        if rest:
            raise ValueError("Vecteur hors de l'espace annoncé")
        return coords


def merge(first, second):
    return Basis((*first.vectors, *second.vectors))


def intersection(first, second):
    # Quotient by the second space, and track which vector of the first
    # space produces each dependency of the remainders.
    quotient = {}
    common = []
    for vector in first.vectors:
        rest, _ = second.reduce(vector)
        source = vector
        while rest:
            pivot = rest.bit_length() - 1
            if pivot not in quotient:
                quotient[pivot] = rest, source
                break
            row, part = quotient[pivot]
            rest ^= row
            source ^= part
        else:
            common.append(source)
    return Basis(common)


def affine_forms(variables, equations):
    """Renvoie le nombre de variables libres et (forme linéaire, décalage)."""
    pivots = {}
    for scope, rhs in equations:
        row = 0
        for variable in scope:
            row ^= 1 << (variable - 1)
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row, rhs
                break
            reduced, target = pivots[pivot]
            row ^= reduced
            rhs ^= target
        else:
            if rhs:
                return None

    forms = [(0, 0)] * variables
    free = 0
    for i in range(variables):
        if i not in pivots:
            forms[i] = 1 << free, 0
            free += 1
            continue
        row, target = pivots[i]
        shape = 0
        for j in bits(row ^ (1 << i)):
            part, offset = forms[j]
            shape ^= part
            target ^= offset
        forms[i] = shape, target
    return free, forms


def extract_xor_blocks(clauses):
    """Remplace les blocs complets de clauses de largeur 1 à 3 par des XOR."""
    groups = {}
    for i, clause in enumerate(clauses):
        order = sorted(clause, key=abs)
        scope = tuple(map(abs, order))
        if not 1 <= len(scope) <= 3 or len(set(scope)) != len(scope):
            continue
        falsifier = sum((lit < 0) << j for j, lit in enumerate(order))
        groups.setdefault(scope, {}).setdefault(falsifier, i)

    used = set()
    equations = []
    for scope, patterns in groups.items():
        for rhs in (0, 1):
            forbidden = [p for p in range(1 << len(scope)) if parity(p) != rhs]
            if all(p in patterns for p in forbidden):
                equations.append((scope, rhs))
                used.update(patterns[p] for p in forbidden)
    return equations, [clause for i, clause in enumerate(clauses) if i not in used]


@dataclass
class Node:
    space: Basis
    clause: tuple | None = None
    children: tuple | None = None
    interface: Basis | None = None


def balanced_tree(start, end):
    if end - start == 1:
        return start
    mid = (start + end) // 2
    return balanced_tree(start, mid), balanced_tree(mid, end)


def make_tree(clauses, tree):
    seen = set()

    def visit(branch):
        if isinstance(branch, int):
            if branch in seen or not 0 <= branch < len(clauses):
                raise ValueError("Feuille répétée ou hors limites")
            seen.add(branch)
            clause = clauses[branch]
            return Node(Basis(row for row, _ in clause), clause=clause)
        if not isinstance(branch, (list, tuple)) or len(branch) != 2:
            raise ValueError("L'arbre doit être binaire")
        left, right = (visit(child) for child in branch)
        return Node(merge(left.space, right.space), children=(left, right))

    root = visit(tree)
    if len(seen) != len(clauses):
        raise ValueError("L'arbre doit couvrir chaque clause restante")
    return root


def attach_interfaces(node, outside, leaf_interfaces):
    node.interface = intersection(node.space, outside)
    width = len(node.interface.vectors)
    if node.children is None:
        leaf_interfaces.extend(node.interface.vectors)
        return width
    left, right = node.children
    return max(width,
               attach_interfaces(left, merge(outside, right.space), leaf_interfaces),
               attach_interfaces(right, merge(outside, left.space), leaf_interfaces))


def evaluate(coords, state):
    return sum(parity(row & state) << i for i, row in enumerate(coords))


def add_polynomial(table, state, first, second):
    size = len(first) + len(second) - 1
    coeffs = table.setdefault(state, [])
    coeffs.extend([0] * (size - len(coeffs)))
    for i, a in enumerate(first):
        if a:
            for j, b in enumerate(second):
                coeffs[i + j] += a * b


def join_coordinates(node, left, right):
    left_rows = set(left.space.vectors)
    left_parent, right_parent = [], []
    for row in node.interface.vectors:
        parts = [0, 0]
        for j in bits(node.space.coordinates(row)):
            vector = node.space.vectors[j]
            parts[int(vector not in left_rows)] ^= vector
        left_parent.append(left.interface.coordinates(parts[0]))
        right_parent.append(right.interface.coordinates(parts[1]))

    shared = intersection(left.space, right.space).vectors
    left_shared = tuple(left.interface.coordinates(row) for row in shared)
    right_shared = tuple(right.interface.coordinates(row) for row in shared)
    return left_parent, right_parent, left_shared, right_shared


def compute_table(node, histogram, metrics):
    if node.children is None:
        literal_coords = [(node.space.coordinates(row), offset) for row, offset in node.clause]
        interface_coords = [node.space.coordinates(row) for row in node.interface.vectors]
        table = {}
        for assignment in range(1 << len(node.space.vectors)):
            accepted = any(parity(row & assignment) ^ offset for row, offset in literal_coords)
            if accepted or histogram:
                state = evaluate(interface_coords, assignment)
                factor = (1,) if accepted else (0, 1)
                add_polynomial(table, state, factor, (1,))
    else:
        left, right = node.children
        first = compute_table(left, histogram, metrics)
        second = compute_table(right, histogram, metrics)
        left_parent, right_parent, left_shared, right_shared = join_coordinates(node, left, right)
        compatible = {}
        for state, coeffs in second.items():
            shared = evaluate(right_shared, state)
            compatible.setdefault(shared, []).append((evaluate(right_parent, state), coeffs))
        table = {}
        for state, coeffs in first.items():
            shared = evaluate(left_shared, state)
            contribution = evaluate(left_parent, state)
            for other, other_coeffs in compatible.get(shared, ()):
                add_polynomial(table, contribution ^ other, coeffs, other_coeffs)
                metrics["paires_compatibles"] += 1
    metrics["etats_stockes_cumules"] += len(table)
    return table


def solve(variables, clauses, xor=(), *, histogram=False, extract=False,
          tree=None, analyze=False, max_width=None):
    """Compte les solutions. Un histogramme porte sur les clauses résiduelles."""
    if type(variables) is not int or variables < 0:
        raise ValueError("Nombre de variables invalide")
    clauses = [tuple(clause) for clause in clauses]
    equations = [(tuple(scope), rhs) for scope, rhs in xor]
    if any(type(x) is not int or not 1 <= abs(x) <= variables for c in clauses for x in c):
        raise ValueError("Littéral hors limites")
    if any(type(x) is not int or not 1 <= x <= variables for scope, _ in equations for x in scope):
        raise ValueError("Variable XOR hors limites")
    if any(type(rhs) is not int or rhs not in (0, 1) for _, rhs in equations):
        raise ValueError("Second membre XOR invalide")
    if max_width is not None and max_width < 0:
        raise ValueError("Largeur maximale négative")

    extracted = []
    if extract:
        extracted, clauses = extract_xor_blocks(clauses)
        equations.extend(extracted)
    base = {"xor_extraits": len(extracted), "clauses_residuelles": len(clauses)}
    affine = affine_forms(variables, equations)
    if affine is None:
        result = {**base, "affine_dimension": None, "rang_global": None,
                  "rang_interface": None, "rang_noyau_commun": None}
        if not analyze:
            result["solutions"] = 0
            if histogram:
                result["histogramme"] = [0] * (len(clauses) + 1)
        return result

    free, forms = affine
    if not clauses:
        if tree is not None:
            raise ValueError("Aucune clause restante pour cet arbre")
        result = {**base, "affine_dimension": free, "rang_global": 0,
                  "rang_interface": 0, "rang_noyau_commun": 0,
                  "paires_compatibles": 0, "etats_stockes_cumules": 0}
        if not analyze:
            result["solutions"] = 1 << free
            if histogram:
                result["histogramme"] = [1 << free]
        return result

    transformed = []
    for clause in clauses:
        transformed.append(tuple((forms[abs(lit) - 1][0], forms[abs(lit) - 1][1] ^ (lit < 0))
                                 for lit in clause))
    decomposition = balanced_tree(0, len(clauses)) if tree is None else tree
    root = make_tree(transformed, decomposition)
    leaf_interfaces = []
    width = attach_interfaces(root, Basis(), leaf_interfaces)
    rank = len(root.space.vectors)
    result = {**base, "affine_dimension": free, "rang_global": rank,
              "rang_interface": width, "rang_noyau_commun": len(Basis(leaf_interfaces).vectors)}
    if analyze:
        return result
    if max_width is not None and width > max_width:
        raise ValueError(f"Rang d'interface {width} supérieur à la limite {max_width}")

    metrics = {"paires_compatibles": 0, "etats_stockes_cumules": 0}
    coeffs = compute_table(root, histogram, metrics).get(0, [0])
    full = [c << (free - rank) for c in coeffs]
    result.update(metrics)
    result["solutions"] = full[0]
    if histogram:
        full.extend([0] * (len(clauses) + 1 - len(full)))
        result["histogramme"] = full
    return result


def read_dimacs(content):
    header = None
    clauses, pending = [], []
    for line in content.splitlines():
        line = line.strip()
        if not line or line.startswith("c"):
            continue
        if line.startswith("p"):
            fields = line.split()
            if header is not None or len(fields) != 4 or fields[:2] != ["p", "cnf"]:
                raise ValueError("En-tête DIMACS invalide")
            _, _, n, m = fields
            header = int(n), int(m)
            continue
        if header is None:
            raise ValueError("En-tête DIMACS manquant")
        for token in line.split():
            value = int(token)
            if value:
                pending.append(value)
            else:
                clauses.append(pending)
                pending = []
    if header is None or pending or len(clauses) != header[1]:
        raise ValueError("Nombre de clauses DIMACS incorrect ou zéro final manquant")
    return {"variables": header[0], "clauses": clauses}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("entree", type=Path)
    parser.add_argument("--detecter-xor", action="store_true")
    parser.add_argument("--histogramme", action="store_true")
    parser.add_argument("--analyser", action="store_true")
    parser.add_argument("--largeur-max", type=int)
    args = parser.parse_args()
    try:
        if hasattr(sys, "set_int_max_str_digits"):
            sys.set_int_max_str_digits(0)
        content = args.entree.read_text(encoding="utf-8-sig")
        data = json.loads(content) if content.lstrip().startswith("{") else read_dimacs(content)
        args_from_file = {key: data[key] for key in ("variables", "clauses")}
        args_from_file.update({key: data[key] for key in ("xor", "tree") if key in data})
        result = solve(**args_from_file, histogram=args.histogramme, extract=args.detecter_xor,
                       analyze=args.analyser, max_width=args.largeur_max)
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.exit(2, f"{error}\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

