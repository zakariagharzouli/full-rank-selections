"""Comptage exact de contraintes sur des vecteurs binaires par orbites.

Chaque littéral JSON est [indices de vecteurs, capteur, valeur attendue].
Capteur -1 teste si le XOR de ces vecteurs est nul. Les autres capteurs
testent leurs premiers bits, numérotés depuis 0. Une clause est un OU.
"""
import argparse
import json
import sys
from dataclasses import dataclass
from itertools import combinations, product
from pathlib import Path

from solveur_cycle_3 import Basis, attach_interfaces, balanced_tree, bits, intersection, make_tree, merge, parity


def subspaces(dimension):
    """Toutes les bases échelonnées réduites, pivot de poids fort."""
    columns = range(dimension)
    for count in range(dimension + 1):
        for pivots in combinations(columns, count):
            options = []
            for pivot in pivots:
                positions = [i for i in range(pivot) if i not in pivots]
                options.append([
                    (1 << pivot) | sum(1 << positions[j] for j in bits(packed))
                    for packed in range(1 << len(positions))
                ])
            yield from product(*options)


def canonical(vectors):
    basis = Basis(vectors)
    rows = []
    for pivot in sorted(basis.rows):
        row, _ = basis.rows[pivot]
        for old in rows:
            if row & (1 << (old.bit_length() - 1)):
                row ^= old
        rows.append(row)
    return tuple(rows)


@dataclass
class Restriction:
    target: Basis
    coordinates: tuple

    def kernel(self, kernel):
        common = intersection(self.target, kernel)
        return canonical(self.target.coordinates(row) for row in common.vectors)

    def projection(self, projection):
        return tuple(sum(parity(row & vector) << i for i, vector in enumerate(self.coordinates))
                     for row in projection)


def restriction(domain, target):
    coordinates = tuple(domain.coordinates(row) for row in target.vectors)
    return Restriction(Basis(coordinates), coordinates)


def rank(rows):
    if len(rows) <= 1:
        return int(bool(rows and rows[0]))
    return len(Basis(rows).vectors)


def projections(kernel_rows, dimension, observed):
    if observed == 0:
        yield ()
        return
    annihilator = [row for row in range(1 << dimension)
                   if all(not parity(row & k) for k in kernel_rows)]
    yield from product(annihilator, repeat=observed)


def extension_count(hidden, rank_projection, rank_hidden, parent_p, parent_h):
    choices = 1 << (hidden * (rank_projection - parent_p))
    for i in range(parent_h, rank_hidden):
        choices *= (1 << hidden) - (1 << i)
    return choices


def eval_clause(tests, projection, kernel):
    for form, sensor, expected in tests:
        value = (kernel.reduce(form)[0] == 0) if sensor == -1 else parity(form & projection[sensor])
        if value == expected:
            return True
    return False


def table_for_node(node, branch, clauses, observed, hidden, limit, metrics):
    if node.children is None:
        domain = node.space
        left = right = None
        tests = [(domain.coordinates(form), sensor, expected) for form, sensor, expected in clauses[branch]]
    else:
        left, right = node.children
        domain = merge(left.interface, right.interface)

    dimension = len(domain.vectors)
    metrics["rang_jointure"] = max(metrics["rang_jointure"], dimension)
    if limit is not None and dimension > limit:
        raise ValueError(f"Rang local {dimension} supérieur à la limite {limit}")
    parent_map = restriction(domain, node.interface)

    if left is not None:
        first = table_for_node(left, branch[0], clauses, observed, hidden, limit, metrics)
        second = table_for_node(right, branch[1], clauses, observed, hidden, limit, metrics)
        if not first or not second:
            return {}
        left_map = restriction(domain, left.interface)
        right_map = restriction(domain, right.interface)

    result = {}
    for kernel_rows in subspaces(dimension):
        image_rank = dimension - len(kernel_rows)
        if image_rank > hidden + observed:
            continue
        kernel = Basis(kernel_rows)
        parent_kernel = parent_map.kernel(kernel)
        parent_image = len(parent_map.coordinates) - len(parent_kernel)
        if left is not None:
            left_kernel = left_map.kernel(kernel)
            right_kernel = right_map.kernel(kernel)
        for projection in projections(kernel_rows, dimension, observed):
            rank_projection = rank(projection)
            rank_hidden = image_rank - rank_projection
            if rank_hidden > hidden:
                continue
            metrics["profils_examines"] += 1
            if left is None:
                if not eval_clause(tests, projection, kernel):
                    continue
                count = 1
            else:
                left_key = left_map.projection(projection), left_kernel
                right_key = right_map.projection(projection), right_kernel
                count = first.get(left_key, 0) * second.get(right_key, 0)
                if not count:
                    continue

            parent_projection = parent_map.projection(projection)
            parent_p = rank(parent_projection)
            parent_h = parent_image - parent_p
            weight = extension_count(hidden, rank_projection, rank_hidden, parent_p, parent_h)
            state = parent_projection, parent_kernel
            result[state] = result.get(state, 0) + count * weight
    metrics["profils_interface_max"] = max(metrics["profils_interface_max"], len(result))
    return result


def pack_clauses(variables, clauses, observed):
    packed = []
    for clause in clauses:
        literals = []
        for indices, sensor, expected in clause:
            mask = 0
            for index in indices:
                if type(index) is not int or not 1 <= index <= variables:
                    raise ValueError("Indice de vecteur hors limites")
                mask ^= 1 << (index - 1)
            if type(sensor) is not int or not -1 <= sensor < observed:
                raise ValueError("Capteur indisponible")
            if type(expected) is not int or expected not in (0, 1):
                raise ValueError("Valeur de test invalide")
            literals.append((mask, sensor, expected))
        packed.append(literals)
    return packed


def solve_orbits(variables, dimension, observed, clauses, *, tree=None, local_limit=None):
    if any(type(n) is not int or n < 0 for n in (variables, dimension, observed)):
        raise ValueError("Dimensions entières positives ou nulles attendues")
    if observed > dimension:
        raise ValueError("Plus de capteurs que de bits")
    if local_limit is not None and local_limit < 0:
        raise ValueError("Plafond négatif")
    packed = pack_clauses(variables, clauses, observed)
    if not packed:
        if tree is not None:
            raise ValueError("Arbre non vide pour une conjonction vide")
        return {"solutions": 1 << (dimension * variables), "largeur": 0, "rang_jointure": 0,
                "profils_examines": 0, "profils_interface_max": 0, "borne_dimension_temoin": observed}
    branches = balanced_tree(0, len(packed)) if tree is None else tree
    supports = [tuple((form, 0) for form, _, _ in clause) for clause in packed]
    root = make_tree(supports, branches)
    width = attach_interfaces(root, Basis(), [])
    metrics = {"rang_jointure": 0, "profils_examines": 0, "profils_interface_max": 0}
    result = table_for_node(root, branches, packed, observed, dimension - observed,
                            local_limit, metrics)
    count = result.get(((0,) * observed, ()), 0) << (dimension * (variables - len(root.space.vectors)))
    return {"solutions": count, "largeur": width, **metrics,
            "borne_dimension_temoin": observed + metrics["rang_jointure"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("entree", type=Path)
    parser.add_argument("--rang-local-max", type=int)
    args = parser.parse_args()
    try:
        if hasattr(sys, "set_int_max_str_digits"):
            sys.set_int_max_str_digits(0)
        data = json.loads(args.entree.read_text(encoding="utf-8-sig"))
        result = solve_orbits(data["variables"], data["dimension"], data["observes"], data["clauses"],
                              tree=data.get("arbre"), local_limit=args.rang_local_max)
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.exit(2, f"{error}\n")
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

