"""Optional live check. Set PHENIX_PYTHON to the installation's phenix.python."""
from __future__ import annotations

import io
import json
import os
from pathlib import Path
import subprocess
import sys


def interpreted_terms(model, params_file):
    # This function runs in Phenix's interpreter. Extra parameters must reach
    # the refinement master scope before we ask for the actual geometry manager.
    from cctbx.geometry_restraints import linking_class
    from iotbx import phil
    from mmtbx.monomer_library import pdb_interpretation, server
    from phenix.refinement import master_params

    params, unused = master_params().fetch(
        source=phil.parse(file_name=str(params_file)), track_unused_definitions=True,
    )
    assert not unused, [row.path for row in unused]
    refinement = params.extract().refinement
    processed = pdb_interpretation.process(
        mon_lib_srv=server.server(), ener_lib=server.ener_lib(), file_name=str(model),
        params=refinement.pdb_interpretation, strict_conflict_handling=True, log=io.StringIO(),
        # Cell-free NMR excerpts need a computational box for a geometry manager.
        substitute_non_crystallographic_unit_cell_if_necessary=True,
    )
    geom = processed.geometry_restraints_manager(
        params_edits=refinement.geometry_restraints.edits,
        params_remove=refinement.geometry_restraints.remove,
    )
    acp = processed.all_chain_proxies
    origins = linking_class.linking_class()
    hb = origins.get_origin_id("hydrogen bonds")
    pair_plane = origins.get_origin_id("basepair parallelity")
    stack = origins.get_origin_id("basepair stacking")
    joint = origins.get_origin_id("basepair planarity")
    edit = origins.get_origin_id("edits")

    def label(i):
        atom = acp.pdb_atoms[i]
        loc = atom.fetch_labels()
        return f"{loc.chain_id.strip()}:{int(loc.resseq)}:{atom.name.strip()}"

    bonds = geom.pair_proxies(sites_cart=acp.sites_cart_exact()).bond_proxies.simple
    return {
        "ss_enabled": refinement.pdb_interpretation.secondary_structure.enabled,
        "na_enabled": refinement.pdb_interpretation.secondary_structure.nucleic_acid.enabled,
        "hbonds": sorted((sorted(label(i) for i in v.i_seqs), v.distance_ideal,
                          round(v.weight**-0.5, 6)) for v in bonds if v.origin_id == hb),
        "angles": sorted(([label(i) for i in v.i_seqs], v.angle_ideal,
                          round(v.weight**-0.5, 6)) for v in geom.angle_proxies if v.origin_id == hb),
        "explicit_bonds": sum(v.origin_id == edit for v in bonds),
        "explicit_edges": sorted(sorted(label(i) for i in v.i_seqs)
                                 for v in bonds if v.origin_id == edit),
        "explicit_angles": sum(v.origin_id == edit for v in geom.angle_proxies),
        "explicit_planes": sorted((sorted(label(i) for i in v.i_seqs),
                                   sorted(label(i) for i in v.j_seqs))
                                  for v in geom.parallelity_proxies if v.origin_id == edit),
        "planes": sorted((sorted(label(i) for i in v.i_seqs), sorted(label(i) for i in v.j_seqs),
                          round(v.weight**-0.5, 6))
                         for v in geom.parallelity_proxies if v.origin_id == pair_plane),
        "stacks": [round(v.weight**-0.5, 6) for v in geom.parallelity_proxies if v.origin_id == stack],
        "joint_planes": sum(v.origin_id == joint for v in geom.planarity_proxies),
    }


def native_reader(tmp_path):
    import pytest

    python = os.environ.get("PHENIX_PYTHON")
    if not python:
        pytest.skip("Set PHENIX_PYTHON to run the native geometry-manager check")
    def read(model, request):
        result = tmp_path / "terms.json"
        subprocess.run(
            [python, "-B", str(Path(__file__).resolve()), str(model), str(request), str(result)],
            cwd=tmp_path, check=True, timeout=120, capture_output=True, text=True,
        )
        return json.loads(result.read_text())
    return read


def test_generated_phil_in_phenix(tmp_path):
    from restraints.base_pairs import read_base_pair_file
    from restraints.builder import build_phil_from_pdb

    read = native_reader(tmp_path)
    model = Path(__file__).resolve().parents[1] / "examples" / "1BNA.pdb"
    pairs = tmp_path / "pairs.txt"
    pairs.write_text("A 5\nB 20\n\nB 24\nA 1\n")
    request = tmp_path / "pairs.eff"

    def run(**kwargs):
        build_phil_from_pdb(model, read_base_pair_file(pairs), request, **kwargs)
        return read(model, request)

    obs = run(pair_mode="native")
    distances = {tuple(atoms): (ideal, sigma) for atoms, ideal, sigma in obs["hbonds"]}
    assert len(obs["hbonds"]) == len(distances) == 5
    assert distances == {
        ("A:5:N6", "B:20:O4"): (3.0, .11), ("A:5:N1", "B:20:N3"): (2.82, .08),
        ("A:1:N4", "B:24:O6"): (2.93, .10), ("A:1:N3", "B:24:N1"): (2.88, .07),
        ("A:1:O2", "B:24:N2"): (2.78, .10),
    }
    at_centre = {atoms[1]: (ideal, sigma) for atoms, ideal, sigma in obs["angles"]}
    assert len(obs["angles"]) == len(at_centre) == 10
    assert at_centre == {
        "B:20:O4": (121.2, 4.22), "A:5:N6": (115.6, 8.34),
        "B:20:N3": (115.8, 2.88), "A:5:N1": (116.2, 3.46),
        "B:24:O6": (122.8, 3.00), "A:1:N4": (117.3, 2.86),
        "B:24:N1": (119.1, 2.59), "A:1:N3": (116.3, 2.66),
        "B:24:N2": (122.2, 2.88), "A:1:O2": (120.7, 2.20),
    }
    assert obs["explicit_bonds"] == obs["explicit_angles"] == obs["joint_planes"] == 0
    assert obs["stacks"] == [.027]*22
    assert len(obs["planes"]) == 2
    for first, second, sigma in obs["planes"]:
        assert sigma == .0335 and all(any(label.endswith(":C1'") for label in plane)
                                      for plane in (first, second))

    joint_only = run(pair_mode="native", planes=True, parallels=False, include_stacking=False)
    assert joint_only["hbonds"] == obs["hbonds"] and joint_only["angles"] == obs["angles"]
    assert joint_only["joint_planes"] == 2
    assert not joint_only["stacks"] and not joint_only["planes"]

    explicit = run(include_stacking=False)
    assert explicit["ss_enabled"] and not explicit["na_enabled"]
    assert (explicit["explicit_bonds"], explicit["explicit_angles"]) == (5, 8)
    assert not any(explicit[k] for k in ("hbonds", "angles", "stacks", "planes", "joint_planes"))


def test_rna_mixed_native_and_explicit_in_phenix(tmp_path):
    from restraints.base_pairs import read_base_pair_file
    from restraints.builder import build_phil_from_pdb

    read = native_reader(tmp_path)
    model = Path(__file__).parent / "data" / "2j02-rna-pairs.pdb"
    pairs = tmp_path / "rna.txt"
    pairs.write_text("A 237\nA 124\n\nA 1528\nA 1507\n\nA 783\nA 799\n")
    request = tmp_path / "rna.eff"
    build_phil_from_pdb(model, read_base_pair_file(pairs), request,
                        pair_mode="native", planes=False, include_stacking=False)
    observed = read(model.resolve(), request)
    counts = [len(observed[k]) for k in ("hbonds", "angles", "planes", "stacks")]
    assert counts == [5, 10, 2, 0]
    assert (observed["explicit_bonds"], observed["explicit_angles"]) == (3, 6)
    native_edges = {tuple(atoms) for atoms, _, _ in observed["hbonds"]}
    assert ("A:1507:N6", "A:1528:O4") in native_edges
    assert ("A:124:O6", "A:237:N4") in native_edges
    assert all(":783:" not in atom and ":799:" not in atom for edge in native_edges for atom in edge)


def test_noncanonical_rna_contact_classes_in_phenix(tmp_path):
    from restraints.base_pairs import read_base_pair_file
    from restraints.builder import build_phil_from_pdb
    from restraints.phenix import write_phil

    read = native_reader(tmp_path)
    model = (Path(__file__).parent / "data" / "2j02-rna-pairs.pdb").resolve()
    pairs = tmp_path / "noncanonical.txt"
    pairs.write_text("A 1357\nA 1365\n\nA 1052\nA 1206\n")
    request = tmp_path / "noncanonical.eff"
    build_phil_from_pdb(model, read_base_pair_file(pairs), request,
                        pair_mode="native", planes=False, include_stacking=False)
    obs = read(model, request)
    expected = {
        ("A:1357:N6", "A:1365:O6"), ("A:1357:N1", "A:1365:N1"),
        ("A:1052:N3", "A:1206:O6"), ("A:1052:O2", "A:1206:N1"),
    }
    assert {tuple(edge) for edge in obs["explicit_edges"]} == expected
    assert obs["explicit_angles"] == 0 and not obs["angles"] and not obs["hbonds"]
    assert len(obs["explicit_planes"]) == 2
    assert any("A:1357:N6" in side for pair in obs["explicit_planes"] for side in pair)

    def declared_class(res1, res2, saenger):
        return (f"base_pair {{\nbase1 = chain A and resid {res1}\n"
                f"base2 = chain A and resid {res2}\nsaenger_class = {saenger}\n"
                "restrain_hbonds = True\nrestrain_hb_angles = True\n"
                "restrain_parallelity = False\nrestrain_planarity = False\n}")

    # The historical public recipe key AG_IX uses class VIII contacts.
    # Phenix class IX uses A N7, 6.23 Å from G N1 in this measured pair.
    for ag_class in (8, 9):
        write_phil(request, [], native_pairs=[declared_class(1357, 1365, ag_class),
                                             declared_class(1052, 1206, 28)])
        obs = read(model, request)
        edges = {tuple(atoms) for atoms, _, _ in obs["hbonds"]}
        expected_native = expected if ag_class == 8 else expected - {("A:1357:N1", "A:1365:N1")}
        assert edges == expected_native
        assert not obs["angles"] and not obs["explicit_edges"] and not obs["explicit_angles"]


def test_native_uridine_and_workbook_pseudouridine_in_one_model(tmp_path):
    from restraints.base_pairs import read_base_pair_file
    from restraints.builder import build_phil_from_pdb

    read = native_reader(tmp_path)
    model = (Path(__file__).parent / "fixtures" / "6i1v-canonical-pairs.pdb").resolve()
    pairs = tmp_path / "mixed.txt"
    pairs.write_text("A 5\nB 14\n\nB 16\nA 3\n")
    request = tmp_path / "mixed.eff"
    build_phil_from_pdb(model, read_base_pair_file(pairs), request, pair_mode="native",
                        planes=False, include_stacking=False)
    obs = read(model, request)
    assert {tuple(atoms) for atoms, _, _ in obs["hbonds"]} == {
        ("A:3:N6", "B:16:O4"), ("A:3:N1", "B:16:N3"),
    }
    assert {tuple(edge) for edge in obs["explicit_edges"]} == {
        ("A:5:O2", "B:14:N6"), ("A:5:N3", "B:14:N1"),
    }
    assert len(obs["angles"]) == 4 and obs["explicit_angles"] == 2
    assert len(obs["explicit_planes"]) == len(obs["planes"]) == 1
    sides = obs["explicit_planes"][0]
    psu_plane, = (side for side in sides if "A:5:N3" in side)
    assert {"A:5:O2", "A:5:O4", "A:5:N1"}.issubset(psu_plane)
    assert "A:5:C1'" not in psu_plane


if __name__ == "__main__":
    Path(sys.argv[3]).write_text(json.dumps(interpreted_terms(sys.argv[1], sys.argv[2])))
