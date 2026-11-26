"""Vérification indépendante des raccordements et de leurs rangs."""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, prod
from random import Random

from raccordement_observations import (
    count_rows, message_lignes, mobius_terms, parity_rows, recombine,
)
from solveur_orbites import canonical, subspaces


def words(rows):
    members = {0}
    for row in rows:
        members |= {word ^ row for word in members}
    return frozenset(members)


def member_mask(space):
    return sum(1 << x for x in space)


def direct_entries(rank, left, right, hidden):
    union = {a ^ b for a in left for b in right}
    dimension = len(union).bit_length() - 1
    return (1 << (hidden * dimension)) * prod((1 << hidden) - (1 << i)
                                              for i in range(rank - dimension))


def rank_mod(matrix, prime):
    a = [[value % prime for value in row] for row in matrix]
    pivot = 0
    for j in range(len(a[0])):
        selected = next((i for i in range(pivot, len(a)) if a[i][j]), None)
        if selected is None:
            continue
        a[pivot], a[selected] = a[selected], a[pivot]
        inverse = pow(a[pivot][j], -1, prime)
        for i in range(pivot + 1, len(a)):
            factor = a[i][j] * inverse % prime
            if factor:
                a[i] = [(x - factor * y) % prime for x, y in zip(a[i], a[pivot])]
        pivot += 1
    return pivot


def determinant(matrix):
    n = len(matrix)
    total = 0
    for perm in permutations(range(n)):
        inversions = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        total += (-1)**inversions * prod(matrix[i][j] for i, j in enumerate(perm))
    return total


def smith_from_minors(matrix):
    size = len(matrix)
    previous = 1
    diagonal = []
    for order in range(1, size + 1):
        minors_gcd = 0
        for rows in combinations(range(size), order):
            for cols in combinations(range(size), order):
                minor = [[matrix[row][col] for col in cols] for row in rows]
                minors_gcd = gcd(minors_gcd, determinant(minor))
        assert minors_gcd > 0 and minors_gcd % previous == 0
        diagonal.append(minors_gcd // previous)
        previous = minors_gcd
    return diagonal


def verify_join_matrices():
    scenarios = 0
    smith_checks = 0
    for rank in range(5):
        supports = [words(basis) for basis in subspaces(rank)]
        for common_dimension in range(rank + 1):
            shared = tuple(1 << i for i in range(common_dimension))
            required = words(shared)
            spaces = [s for s in supports if required <= s]
            masks = [member_mask(s) for s in spaces]
            for hidden in (0, 1, 3):
                factors = dict(mobius_terms(rank, shared, hidden, None))
                matrix = [[direct_entries(rank, a, b, hidden) for b in spaces] for a in spaces]
                for i, a in enumerate(masks):
                    for j, b in enumerate(masks):
                        combined = a | b
                        factored = sum(weight for space, weight in factors.items()
                                       if combined & space == combined)
                        assert factored == matrix[i][j]
                expected = sorted(abs(weight) for weight in factors.values())
                assert len(expected) == len(spaces)
                assert rank_mod(matrix, 3) == rank_mod(matrix, 5) == len(spaces)
                assert rank_mod(matrix, 2) == sum(value % 2 for value in expected)
                if hidden == 0:
                    assert rank_mod(matrix, 2) == 1 << (rank - common_dimension)
                if len(spaces) <= 5:
                    assert smith_from_minors(matrix) == expected
                    smith_checks += 1
                scenarios += 1
    print(f"{scenarios} matrices de raccordement, rangs et factorisations verifies")
    print(f"{smith_checks} formes de Smith confirmees par le PGCD des mineurs")


def exhaustive_rows(rank, left, right, shared, hidden):
    count = 0
    domains = [*left, *right, *([range(1 << rank)] * hidden)]
    for chosen in product(*domains):
        count += len(words((*shared, *chosen))) == 1 << rank
    return count


def verify_row_models():
    rng = Random(2026112606)
    for _ in range(210):
        rank = rng.randrange(4)
        ambient = list(range(1 << rank))
        shared = tuple(rng.choice(ambient) for _ in range(rng.randrange(3)))
        hidden = rng.randrange(2)
        left = [rng.sample(ambient, rng.randrange(len(ambient) + 1)) for _ in range(rng.randrange(3))]
        right = [rng.sample(ambient, rng.randrange(len(ambient) + 1)) for _ in range(rng.randrange(3))]
        expected = exhaustive_rows(rank, left, right, shared, hidden)
        lhs = message_lignes(rank, left, shared)
        rhs = message_lignes(rank, right, shared)
        actual, _ = count_rows(rank, left, right, shared=shared, hidden=hidden)
        joined, _ = recombine(rank, lhs, rhs, shared=shared, hidden=hidden)
        assert actual == joined == expected
        assert parity_rows(rank, left, right, shared=shared, hidden=hidden) == expected % 2
        for precision in (1, 2, 4):
            value, _ = count_rows(rank, left, right, shared=shared, hidden=hidden, precision=precision)
            value2, _ = recombine(rank, lhs, rhs, shared=shared, hidden=hidden, precision=precision)
            assert value == value2 == expected % (1 << precision)
    print("210 modeles de lignes : deux algorithmes et enumeration, comptes exacts et modulaires")


def verify_overlapping_sensors():
    # Covectors 0011, 0110, 1100, shared covector 0110, one unobserved bit.
    def left_weight(private, common):
        return 2 if private ^ common == 1 else int(not (private & 1))

    def right_weight(private, common):
        return 3 if private & common else int(private == 0)

    def evaluate(covector, columns):
        return sum(((covector & column).bit_count() & 1) << i for i, column in enumerate(columns))

    expected = Counter()
    for columns in product(range(16), repeat=2):
        if len(words(columns)) != 4:
            continue
        a, c, b = [evaluate(o, columns) for o in (3, 6, 12)]
        expected[c] += left_weight(a, c) * right_weight(b, c)

    for c in range(4):
        left, right = Counter(), Counter()
        for value in range(4):
            signature = canonical((c, value))
            left[signature] += left_weight(value, c)
            right[signature] += right_weight(value, c)
        result, _ = recombine(2, left, right, shared=(c,), hidden=1)
        assert result == expected[c]
    print("Observations non coordonnees : 4 valeurs communes confirmees directement")


def verify_large_exact():
    rank = 6
    m = 128
    left = [tuple(x for x in range(1 << rank) if not x & 1)] * m
    right = [tuple(x for x in range(1 << rank) if not x & 2)] * m
    lhs = message_lignes(rank, left)
    rhs = message_lignes(rank, right)
    assert len(lhs) == len(rhs) == 374
    for h in (0, 2):
        q = 1 << (m + h)
        total = (q - 1)**2 - ((1 << h) - 1)
        total *= prod((1 << (2 * m + h)) - (1 << i) for i in range(2, rank))
        first, terms = recombine(rank, lhs, rhs, hidden=h)
        second, _ = count_rows(rank, left, right, hidden=h)
        assert first == second == total
        assert terms == 2825
        print(f"256 bits prives, rang 6, h={h} : 374 etats de chaque cote, "
              f"compte exact de {total.bit_length()} bits")


def gaussian(n, k):
    return prod((1 << n) - (1 << i) for i in range(k)) // prod((1 << k) - (1 << i) for i in range(k))


def verify_large_parity():
    def triangular(n):
        return [(1,), (2,), *((1 << i, (1 << i) | 1, (1 << i) | 2) for i in range(2, n))]

    n = 10
    diagonally_forced = triangular(n)
    computed, terms = count_rows(n, diagonally_forced[:5], diagonally_forced[5:], precision=1)
    assert terms == 1 << n and computed == parity_rows(n, diagonally_forced[:5], diagonally_forced[5:]) == 3**8 % 2
    exact_terms = sum(gaussian(n, k) for k in range(n + 1))
    print(f"Rang {n}, modulo 2 : {terms} termes sur {exact_terms} sous-espaces, "
          f"parite {computed} controlee par le compte 6561")
    large = triangular(256)
    assert parity_rows(256, large[:128], large[128:]) == 3**254 % 2 == 1
    print("Rang 256 : parite 1 par Gauss, controle par le compte ferme 3^254")


def graph_color_count(n, edges, fixed=None):
    adjacency = [set() for _ in range(n)]
    for a, b in edges:
        adjacency[a - 1].add(b - 1)
        adjacency[b - 1].add(a - 1)
    colors = [-1] * n

    def choose(i):
        if i == n:
            return 1
        total = 0
        options = [fixed[i + 1]] if fixed and i + 1 in fixed else range(3)
        for color in options:
            if all(colors[j] != color for j in adjacency[i]):
                colors[i] = color
                total += choose(i + 1)
        colors[i] = -1
        return total

    return choose(0)


def graph_domains(edges):
    return [(0, 1 << (a - 1), 1 << (b - 1), (1 << (a - 1)) | (1 << (b - 1)))
            for a, b in edges]


def gadget_graph(n, clauses):
    # 1 is true, 2 false and 3 the third color, under the fixed triangle.
    edges = {(1, 2), (1, 3), (2, 3)}
    for i in range(n):
        x, negated = 4 + 2 * i, 5 + 2 * i
        edges.update(((3, x), (3, negated), (x, negated)))
    for i, clause in enumerate(clauses):
        auxiliary = 4 + 2 * n + i
        edges.add((2, auxiliary))
        for literal in clause:
            vertex = 4 + 2 * (abs(literal) - 1) + int(literal < 0)
            edges.add((vertex, auxiliary))
    return 3 + 2 * n + len(clauses), sorted(edges)


def verify_mod_four_reduction():
    cases = 0
    for n in range(3, 5):
        possible = list(combinations(range(1, n + 1), 2))
        for mask in range(1 << len(possible)):
            edges = [edge for i, edge in enumerate(possible) if (mask >> i) & 1]
            if len(edges) < 2 or len({v for e in edges for v in e}) != n:
                continue
            colors = graph_color_count(n, edges)
            assert colors % 6 == 0
            domains = graph_domains(edges)
            rem, _ = count_rows(n, domains, (), precision=2)
            assert rem == 2 * ((colors // 6) % 2)
            assert parity_rows(n, domains, ()) == 0
            cases += 1

    rng = Random(2026112617)
    fixed = {1: 0, 2: 1, 3: 2}
    for _ in range(160):
        n = rng.randrange(1, 5)
        clauses = [tuple(rng.choice((-1, 1)) * rng.randrange(1, n + 1)
                         for _ in range(rng.randrange(4))) for _ in range(rng.randrange(6))]
        expected = 0
        for assignment in product((False, True), repeat=n):
            expected += all(any(assignment[abs(lit) - 1] == (lit > 0) for lit in c) for c in clauses)
        vertices, edges = gadget_graph(n, clauses)
        assert graph_color_count(vertices, edges, fixed) % 2 == expected % 2
    for clauses, expected in (([], 0), ([(1,)], 2), ([(1,), (-1,)], 0),
                              ([(1,), (1,)], 2), ([()], 0)):
        vertices, edges = gadget_graph(1, clauses)
        rem, _ = count_rows(vertices, graph_domains(edges), (), precision=2)
        assert rem == expected
    print(f"{cases} graphes, 160 gadgets booleens et 5 reductions completes modulo 4")


def main():
    verify_join_matrices()
    verify_row_models()
    verify_overlapping_sensors()
    verify_large_exact()
    verify_large_parity()
    verify_mod_four_reduction()


if __name__ == "__main__":
    main()

