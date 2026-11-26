"""Reproduce the manuscript's examples and save machine-readable results."""
import csv
import json
import sys
from itertools import combinations
from math import prod
from pathlib import Path

from raccordement_observations import count_rows, parity_rows
from verifier_raccordement import (
    exhaustive_rows, gadget_graph, graph_color_count, graph_domains,
)


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    graph_results = []
    for name, n, edges in (
        ("triangle", 3, [(1, 2), (2, 3), (1, 3)]),
        ("cycle_4", 4, [(1, 2), (2, 3), (3, 4), (1, 4)]),
        ("complete_4", 4, list(combinations(range(1, 5), 2))),
    ):
        domains = graph_domains(edges)
        exact, _ = count_rows(n, domains, ())
        exhaustive = exhaustive_rows(n, domains, (), (), 0)
        modular, _ = count_rows(n, domains, (), precision=2)
        colors = graph_color_count(n, edges)
        assert exact == exhaustive and modular == exact % 4 == 2 * (colors // 6 % 2)
        graph_results.append(dict(graph=name, vertices=n, edges=len(edges),
                                  colorings=colors, color_orbits=colors // 6,
                                  exact=exact, mod4=modular))
    with (output / "graphes.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(graph_results[0]))
        writer.writeheader()
        writer.writerows(graph_results)

    domains = [(1,), (2,), (1, 2, 3)]
    example = {"domains": domains, "xor": [1, 2, 0], "rhs": [0, 0, 0],
               "exact": exhaustive_rows(2, domains, (), (), 0),
               "parity": parity_rows(2, domains, ())}
    assert count_rows(2, domains, ())[0] == example["exact"] == 3
    assert example["parity"] == 1

    domains = [(1,), (2,)] + [
        (1 << i, (1 << i) | 1, (1 << i) | 2) for i in range(2, 256)
    ]
    large = {"rank": 256, "exact_closed_form": 3**254,
             "parity": parity_rows(256, domains, ())}
    assert large["parity"] == large["exact_closed_form"] % 2 == 1

    left = [tuple(x for x in range(64) if x & 1 == 0)] * 128
    right = [tuple(x for x in range(64) if x & 2 == 0)] * 128
    block_results = []
    for h in (0, 2):
        closed_form = ((2**(128 + h) - 1)**2 - (2**h - 1)) * prod(
            2**(256 + h) - 2**i for i in range(2, 6)
        )
        exact, terms = count_rows(6, left, right, hidden=h)
        assert exact == closed_form
        block_results.append(dict(hidden=h, exact=exact, bits=exact.bit_length(), terms=terms))

    n, edges = gadget_graph(1, [(1,)])
    fixed_colors = graph_color_count(n, edges, {1: 0, 2: 1, 3: 2})
    rem = count_rows(n, graph_domains(edges), (), precision=2)[0]
    assert fixed_colors == 3 and rem == 2
    gadget = dict(n=n, edges=edges, clauses=[[1]], satisfying=1,
                  fixed_colorings=fixed_colors, mod4=rem)
    report = dict(small=example, large=large, blocks=block_results, gadget=gadget)
    (output / "resultats.json").write_text(json.dumps(report, indent=2) + "\n",
                                           encoding="utf-8")
    print(f"Reproduced {len(graph_results)} graphs, two row examples, two block counts and one SAT gadget.")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("calculs"))
