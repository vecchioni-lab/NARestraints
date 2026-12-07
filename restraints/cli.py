
from __future__ import annotations

import argparse

from .base_pairs import read_base_pair_file
from .builder import DEFAULT_PAIR_MODE, build_phil_from_pdb
from .validator import validate_and_fix_pdb


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate Phenix nucleic-acid restraints from a PDB and base-pair range file."
    )
    parser.add_argument("pdb", help="Input PDB file")
    parser.add_argument("pairs", help="Base-pair specification text file")
    parser.add_argument(
        "-o", "--output", default=None,
        help="Output .phil filename (default: <PDB stem>.phil)",
    )
    parser.add_argument(
        "--pair-mode", choices=("native", "edits"), default=DEFAULT_PAIR_MODE,
        help="Use Phenix hydrogen bonds and angles for eligible Watson–Crick pairs "
             "(default). Choose edits to use explicit pair recipes throughout.",
    )
    parser.add_argument("--no-parallels", action="store_true")
    parser.add_argument(
        "--planes", action=argparse.BooleanOptionalAction, default=None,
        help="Restrain both bases to one plane (default on for edits, off for native pairs).",
    )
    parser.add_argument("--no-stacking", action="store_true")

    args = parser.parse_args()

    output = args.output
    if output is None:
        output = args.pdb.rsplit(".", 1)[0] + ".phil"

    pdb = validate_and_fix_pdb(args.pdb)
    stretches = read_base_pair_file(args.pairs)

    build_phil_from_pdb(
        pdb,
        stretches,
        output,
        parallels=not args.no_parallels,
        planes=args.planes,
        pair_mode=args.pair_mode,
        include_stacking=not args.no_stacking,
    )

    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
