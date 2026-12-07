"""Select a native Phenix Watson–Crick declaration for a specified PDB pair."""
from __future__ import annotations

from math import dist, isfinite

from .phenix import AT_BONDS, GC_BONDS, NATIVE_HBOND_CUTOFF
from .stacking import is_standard_na


_CLASSES = {frozenset("AT"): (20, AT_BONDS), frozenset("GC"): (19, GC_BONDS)}
# Phenix constructs one angle at each endpoint, with the following ring carbon.
_ANGLE_CARBON = {"N1": "C2", "N2": "C2", "N3": "C2", "O2": "C2",
                 "N4": "C4", "O4": "C4", "N6": "C6", "O6": "C6"}


def native_base_pair(first, second, *, parallels: bool, planes: bool) -> tuple[str, str]:
    """Return a native declaration or the reason for using the explicit recipe.

    A component's actual PDB name determines eligibility. A workbook analogue
    may share the contacts of a standard base while needing different targets.
    """
    codes = [r.get_resname().strip() for r in (first, second)]
    if not all(is_standard_na(code) for code in codes):
        return "", f"{'/'.join(codes)} includes a modified or unrecognised component"

    roles = [code[-1].replace("U", "T") for code in codes]
    definition = _CLASSES.get(frozenset(roles))
    if definition is None:
        return "", f"{'/'.join(codes)} uses a non-Watson–Crick recipe"

    saenger_class, contacts = definition
    residues = dict(zip(roles, (first, second)))
    outside = []
    for role1, role2, _, _ in contacts:
        endpoints = []
        for role in (role1, role2):
            base, atom = role.split(".")
            residue = residues[base]
            for name in (atom, _ANGLE_CARBON[atom]):
                if name not in residue or residue[name].element != name[0]:
                    chain = residue.get_parent().id
                    raise ValueError(f"{chain}:{residue.id[1]} needs {name} ({name[0]}) "
                                     "for the native hydrogen bond and its angles.")
            endpoints.append(residue[atom].coord)
        distance = dist(*endpoints)
        if not isfinite(distance):
            raise ValueError(f"Nonfinite coordinates for {role1}–{role2}.")
        # The source PDB reports Å to three decimal places. At the cutoff
        # that precision cannot guarantee Phenix's strict less-than test.
        if round(distance, 3) >= NATIVE_HBOND_CUTOFF:
            outside.append(f"{role1}–{role2} {distance:.3f} Å")
    if outside:
        return "", f"native {NATIVE_HBOND_CUTOFF:g} Å cutoff at " + ", ".join(outside)

    return "\n".join([
        "        base_pair {",
        f"          base1 = chain {first.get_parent().id} and resid {first.id[1]}",
        f"          base2 = chain {second.get_parent().id} and resid {second.id[1]}",
        f"          saenger_class = {saenger_class}",
        "          restrain_hbonds = True",
        "          restrain_hb_angles = True",
        f"          restrain_parallelity = {parallels}",
        f"          restrain_planarity = {planes}",
        "        }",
    ]), ""
