"""Compute a full-rank selection count from a JSON instance."""
import argparse
import json
from pathlib import Path

from raccordement_observations import count_rows, parity_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("--mode", choices=("parity", "mod4", "exact"), default="parity")
    args = parser.parse_args()
    try:
        instance = json.loads(args.instance.read_text(encoding="utf-8"))
        rank, domains = instance["rank"], instance["domains"]
        if type(rank) is not int or rank < 0:
            raise ValueError("rank must be a nonnegative integer")
        if not isinstance(domains, list):
            raise ValueError("domains must be a list")
        for domain in domains:
            if not isinstance(domain, list):
                raise ValueError("each domain must be a list")
            for vector in domain:
                if type(vector) is not int or vector < 0 or vector.bit_length() > rank:
                    raise ValueError("each vector must be a nonnegative integer with at most rank bits")
        result = {"mode": args.mode}
        if args.mode == "parity":
            result["value"] = parity_rows(rank, domains, ())
        else:
            result["value"], result["mobius_terms"] = count_rows(
                rank, domains, (), precision=2 if args.mode == "mod4" else None
            )
    except (OSError, KeyError, TypeError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(result))


if __name__ == "__main__":
    main()
