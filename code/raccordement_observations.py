"""Raccordement exact de sous-espaces d'observations privées sur une interface.

Les vecteurs sont des entiers dont les bits représentent les coordonnées
dans l'espace dual de l'interface, après quotient par le noyau fixé.
"""
from collections import Counter
from itertools import combinations, product

from solveur_cycle_3 import Basis, affine_forms, bits
from solveur_orbites import canonical


def basis_words(dimension, rank):
    """Bases RREF binaires de rang fixé, pivot de poids fort."""
    for pivots in combinations(range(dimension), rank):
        options = []
        for pivot in pivots:
            free = [j for j in range(pivot) if j not in pivots]
            options.append([(1 << pivot) | sum(1 << free[j] for j in bits(state))
                            for state in range(1 << len(free))])
        yield from product(*options)


def span_mask(rows):
    words = [0]
    for row in rows:
        words.extend([value ^ row for value in words])
    return sum(1 << word for word in words)


def dual_word(row, complement):
    value = 0
    for i in bits(row):
        value ^= complement[i]
    return value


def diagonal_exponent(rank, subspace_rank, hidden):
    codim = rank - subspace_rank
    return hidden * subspace_rank + codim * (codim - 1) // 2


def mobius_terms(rank, shared, hidden, precision):
    """Énumère seulement les termes qui survivent à la précision demandée."""
    core = Basis(shared).vectors
    whole = Basis((*core, *(1 << i for i in range(rank)))).vectors
    complement = whole[len(core):]
    for codim in range(len(complement) + 1):
        field_rank = rank - codim
        exponent = diagonal_exponent(rank, field_rank, hidden)
        if precision is not None and exponent >= precision:
            continue
        coefficient = (-1)**codim * (1 << exponent)
        for quotient in basis_words(len(complement), len(complement) - codim):
            rows = (*core, *(dual_word(row, complement) for row in quotient))
            yield span_mask(rows), coefficient


def validate(rank, hidden, shared, precision):
    if any(type(value) is not int or value < 0 for value in (rank, hidden)):
        raise ValueError("Le rang et le nombre de coordonnées cachées doivent être des entiers positifs ou nuls")
    if precision is not None and (type(precision) is not int or precision < 1):
        raise ValueError("La précision doit être un nombre positif de bits")
    for value in shared:
        check_word(rank, value)


def check_word(rank, word):
    if type(word) is not int or not 0 <= word < (1 << rank):
        raise ValueError("Vecteur hors de l'espace dual")


def domain_mask(rank, domain):
    values = set(domain)
    for value in values:
        check_word(rank, value)
    return sum(1 << value for value in values)


def message_lignes(rank, domains, shared=()):
    """Distribution exacte du sous-espace engendré par des lignes indépendantes."""
    shared = tuple(shared)
    validate(rank, 0, shared, None)
    current = {canonical(shared): 1}
    transitions = {}
    for domain in domains:
        allowed = domain_mask(rank, domain)
        following = Counter()
        for space, count in current.items():
            key = space, allowed
            if key not in transitions:
                seen = span_mask(space)
                transitions[key] = Counter(space if (seen >> row) & 1 else canonical((*space, row))
                                           for row in bits(allowed))
            for target, multiplicity in transitions[key].items():
                following[target] += count * multiplicity
        current = following
    return current


def recombine(rank, left, right, *, shared=(), hidden=0, precision=None):
    """Recoller deux distributions définies sur les espaces contenant shared."""
    shared = tuple(shared)
    validate(rank, hidden, shared, precision)
    shared_mask = span_mask(Basis(shared).vectors)

    def pack(message):
        entries = []
        for rows, value in message.items():
            for row in rows:
                check_word(rank, row)
            members = span_mask(Basis(rows).vectors)
            if shared_mask & members != shared_mask:
                raise ValueError("Un espace du message ne contient pas les observations communes")
            if type(value) is not int:
                raise ValueError("Coefficient de message non entier")
            if value:
                entries.append((members, value))
        return entries

    first, second = pack(left), pack(right)
    total = retained = 0
    modulus = None if precision is None else 1 << precision
    for space, weight in mobius_terms(rank, shared, hidden, precision):
        retained += 1
        a = sum(count for members, count in first if (members & space) == members)
        b = sum(count for members, count in second if (members & space) == members)
        total += weight * a * b
        if modulus is not None:
            total %= modulus
    return total, retained


def count_rows(rank, left_domains, right_domains, *, shared=(), hidden=0, precision=None):
    """Compte les lignes qui engendrent tout l'espace, après observation partielle.

    Les lignes de chaque domaine se choisissent indépendamment. Les lignes
    communes sont fixées, les lignes cachées n'ont aucune restriction.
    """
    shared = tuple(shared)
    validate(rank, hidden, shared, precision)
    domains = Counter(domain_mask(rank, domain) for domain in (*left_domains, *right_domains))
    modulus = None if precision is None else 1 << precision
    total = retained = 0
    for space, weight in mobius_terms(rank, shared, hidden, precision):
        retained += 1
        value = weight
        for allowed, n in domains.items():
            size = (allowed & space).bit_count()
            value *= size**n if modulus is None else pow(size, n, modulus)
            if modulus is not None:
                value %= modulus
            if not value:
                break
        total += value
        if modulus is not None:
            total %= modulus
    return total, retained


def parity_rows(rank, left_domains, right_domains, *, shared=(), hidden=0):
    """Parité du nombre de choix de rang plein, par une élimination binaire."""
    shared = tuple(shared)
    validate(rank, hidden, shared, None)
    equations = [(tuple(i + 1 for i in bits(row)), 0) for row in shared]
    for domain in (*left_domains, *right_domains):
        allowed = set(domain)
        row = 0
        for word in allowed:
            check_word(rank, word)
            row ^= word
        equations.append((tuple(i + 1 for i in bits(row)), 1 ^ (len(allowed) & 1)))
    if hidden and rank:
        # A free hidden row ranges over the entire space. Its XOR is nonzero
        # only in dimension one, while its cardinality is even.
        equations.append(((1,) if rank == 1 else (), 1))
    solution = affine_forms(rank, equations)
    return int(solution is not None and solution[0] == 0)

