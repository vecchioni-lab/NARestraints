from __future__ import annotations

from hashlib import sha256
from io import StringIO
from pathlib import Path
from typing import Iterable

from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

from .base_pairs import BasePairStretch
from .native_pairs import native_base_pair
from .phenix import PairResidue, generate_pair_restraints, write_phil
from .residue_library import base_atom_items, find_residue, load_residue_records
from .stacking import StackingResidue, generate_chain_stacking_restraints


_PAIR_CATEGORIES = {"A", "T", "G", "C", "D", "B", "S", "Z", "P", "K", "X", "I"}
DEFAULT_PAIR_MODE = "native"
_LIBRARY_RECORD_LOADER = load_residue_records
_LIBRARY_PAIR_WRITER = generate_pair_restraints


def _record_score(record: dict, residue) -> int:
    """Prefer the residue-library mapping that actually matches the PDB atoms."""
    score = 0
    for _, value in base_atom_items(record):
        if value != "" and residue.has_id(str(value).strip()):
            score += 1
    return score


def record_for_residue(records: list[dict], residue) -> dict:
    code = residue.get_resname().strip()
    matches = find_residue(records, code)
    if not matches:
        raise ValueError(
            f"Residue {code!r} is not present in the residue library."
        )
    return max(matches, key=lambda record: _record_score(record, residue))


def pair_residue_from_pdb(records: list[dict], residue) -> PairResidue:
    record = record_for_residue(records, residue)
    base_class = record.get("Base Analog")

    if base_class not in _PAIR_CATEGORIES:
        raise ValueError(
            f"{residue.get_resname().strip()} maps to unsupported Base Analog "
            f"{base_class!r}. Add it to the recipe/category configuration first."
        )

    atoms = {}
    for key, value in base_atom_items(record):
        if value != "" and residue.has_id(str(value).strip()):
            atoms[key] = str(value).strip()

    acceptor = record.get("A:T acceptor role")
    if acceptor is not None:
        if (base_class != "T" or not isinstance(acceptor, str)
                or acceptor.strip() not in dict(base_atom_items(record))):
            raise ValueError(f"Invalid A:T acceptor role {acceptor!r} for {record['Ligand code']}")
        acceptor = acceptor.strip()

    return PairResidue(
        chain=residue.get_parent().get_id(),
        resid=str(residue.id[1]),
        atoms=atoms,
        base_class=base_class,
        at_acceptor_role=acceptor,
    )


def _get_residue(structure, chain: str, resid: str, *, unique: bool = False):
    model = next(structure.get_models())
    matches = [r for r in model[chain] if str(r.id[1]) == str(resid)]
    if not matches:
        raise ValueError(f"Could not find {chain}:{resid} in the PDB.")
    if unique:
        if len(matches) != 1 or matches[0].id[2].strip():
            raise ValueError(f"{chain}:{resid} needs one residue without an insertion code "
                             "for a native pair selection.")
        if matches[0].is_disordered():
            raise ValueError(f"{chain}:{resid} has alternate conformations. "
                             "Supply a single conformer for a native pair selection.")
    return matches[0]


def _stacking_residue(records: list[dict], residue) -> StackingResidue | None:
    """Build a stacking record without making unknown chemistry fatal.

    Known residues receive the full workbook mapping needed for explicit
    modified-base stacking. If a residue is not yet mappable, retain its
    identity so the stacking layer can fall back to a generic Phenix
    ``stacking_pair`` and emit a warning rather than dropping the stack.
    """
    mapped = None
    try:
        mapped = pair_residue_from_pdb(records, residue)
    except ValueError:
        # Preserve the boundary in chain order. A protein residue or an ion
        # cannot supply an unrecognised nucleotide plane between two bases.
        if is_aa(residue) or sum(a.element not in {"H", "D"} for a in residue) < 3:
            return None

    return StackingResidue(
        chain=residue.get_parent().get_id(),
        resid=str(residue.id[1]),
        residue_name=residue.get_resname().strip(),
        mapped=mapped,
    )


def build_phil_from_pdb(
    pdb_filename: str | Path,
    stretches: Iterable[BasePairStretch],
    output_filename: str | Path,
    *,
    parallels: bool = True,
    planes: bool | None = None,
    include_stacking: bool = True,
    pair_mode: str = DEFAULT_PAIR_MODE,
) -> None:
    """Use native Phenix for eligible pairs, or select explicit recipes with pair_mode="edits".

    With planes unspecified, explicit recipes retain their joint plane, while
    native pairs use Phenix's relative-plane restraint. An explicit planes
    choice applies to both. Stacking remains independently selectable.
    """
    if pair_mode not in ("edits", "native"):
        raise ValueError("pair_mode must be 'edits' or 'native'.")
    use_native = pair_mode == "native"
    # Existing integrations replace these hooks to supply their own atom roles
    # or force targets. A Phenix selection would bypass both of them.
    if use_native and (load_residue_records is not _LIBRARY_RECORD_LOADER
                       or generate_pair_restraints is not _LIBRARY_PAIR_WRITER):
        print("Using explicit restraints from the caller's atom mappings or pair writer.")
        use_native = False
    parser = PDBParser(QUIET=True)
    source_digest = None
    if use_native:
        snapshot = Path(pdb_filename).read_bytes()
        structure = parser.get_structure("NARestraints", StringIO(snapshot.decode("utf-8")))
        source_digest = sha256(snapshot).hexdigest()
        if len(structure) != 1:
            raise ValueError("Supply one coordinate model for native pair selections.")
    else:
        structure = parser.get_structure("NARestraints", str(pdb_filename))
    records = load_residue_records()

    pair_blocks: list[str] = []
    native_blocks: list[str] = []
    seen_pairs = set()

    for stretch in stretches:
        for pair in stretch.pairs():
            if use_native:
                key = frozenset((pair.base1, pair.base2))
                if key in seen_pairs:
                    continue
                seen_pairs.add(key)
            r1 = _get_residue(structure, pair.base1.chain, pair.base1.resid, unique=use_native)
            r2 = _get_residue(structure, pair.base2.chain, pair.base2.resid, unique=use_native)
            reason = ""
            if use_native:
                declaration, reason = native_base_pair(
                    r1, r2, parallels=parallels, planes=bool(planes),
                )
                if declaration:
                    native_blocks.append(declaration)
                    continue

            p1 = pair_residue_from_pdb(records, r1)
            p2 = pair_residue_from_pdb(records, r2)

            block = generate_pair_restraints(
                p1,
                p2,
                parallels=parallels,
                planes=True if planes is None else planes,
            )
            if block is None:
                print(
                    "WARNING: No restraint recipe for pair "
                    f"{p1.chain}:{p1.resid} ({p1.base_class}) <-> "
                    f"{p2.chain}:{p2.resid} ({p2.base_class}); "
                    "skipping pair-specific restraints."
                )
                continue
            if reason:
                note = (f"{p1.chain}:{p1.resid} / {p2.chain}:{p2.resid} "
                        f"uses explicit restraints ({reason}).")
                print(note)
                block = f"    # {note}\n{block}"
            pair_blocks.append(block)

    stacking_block = ""
    if include_stacking:
        # Match the MATLAB behavior: stacking is generated for consecutive
        # residues in each PDB chain, independently of selected base pairs.
        # Canonical stacks remain Phenix stacking_pair records. Any stack
        # touching a mapped modified residue becomes an explicit parallelity
        # geometry edit so Phenix does not need to infer a plane from the
        # modified residue name.
        for model in structure:
            for chain in model:
                stacking_residues = [
                    _stacking_residue(records, residue)
                    for residue in chain.get_residues()
                ]

                if len(stacking_residues) < 2:
                    continue

                generic, manual, warnings = generate_chain_stacking_restraints(
                    stacking_residues
                )
                if generic:
                    stacking_block += (
                        "\n\n" if stacking_block else ""
                    ) + generic
                pair_blocks.extend(manual)
                for warning in warnings:
                    print(f"WARNING: {warning}")

    write_phil(
        output_filename, pair_blocks, stacking_block,
        native_pairs=native_blocks, source_pdb_sha256=source_digest,
    )
