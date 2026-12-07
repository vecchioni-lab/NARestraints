"""Exercise pair dispatch through the public PDB and range-file builder."""
from hashlib import sha256
from pathlib import Path
import sys

import pytest

from restraints.base_pairs import read_base_pair_file
from restraints import builder
from restraints.builder import build_phil_from_pdb
from restraints.cli import main
from restraints.guesser import _template
from restraints.phenix import AT_PARALLEL_A, AT_PARALLEL_T


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "1BNA.pdb"


def make_output(tmp_path, spec="A 5\nB 20", *, lines=None, **kwargs):
    source = tmp_path / "input.pdb"
    if lines is None:
        lines = [line for line in EXAMPLE.read_text().splitlines() if line.startswith("ATOM  ")]
    source.write_text("\n".join(lines) + "\nEND\n")
    pairs = tmp_path / "pairs.txt"
    pairs.write_text(spec + "\n")
    output = tmp_path / "pairs.phil"
    build_phil_from_pdb(source, read_base_pair_file(pairs), output, **kwargs)
    return output.read_text()


def atoms():
    return [line for line in EXAMPLE.read_text().splitlines() if line.startswith("ATOM  ")]


def b20(line):
    return line[21:26] == "B  20"


def test_builder_and_command_default_to_native_with_an_edits_opt_out(tmp_path, monkeypatch):
    default = make_output(tmp_path)
    native = make_output(tmp_path, pair_mode="native")
    edits = make_output(tmp_path, pair_mode="edits")
    assert default == native
    assert "saenger_class = 20" in native and "    bond {" not in native
    assert "base_pair {" not in edits and edits.count("    bond {") == 2

    output = tmp_path / "cli.eff"
    args = ["narestraints", str(tmp_path / "input.pdb"), str(tmp_path / "pairs.txt"),
            "-o", str(output)]
    for option, expected in [([], native), (["--pair-mode", "edits"], edits)]:
        monkeypatch.setattr(sys, "argv", args + option)
        main()
        assert output.read_text() == expected


@pytest.mark.parametrize("hook", ["mapping", "writer"])
def test_caller_supplied_pair_chemistry_takes_precedence(tmp_path, monkeypatch, hook):
    if hook == "mapping":
        original = builder.load_residue_records

        def mapped():
            return [dict(row, **{"A:T acceptor role": "O2"})
                    if row["Ligand code"] == "DT" else row for row in original()]

        monkeypatch.setattr(builder, "load_residue_records", mapped)
    else:
        original = builder.generate_pair_restraints

        def written(*args, **kwargs):
            return original(*args, **kwargs).replace("distance_ideal = 2.8", "distance_ideal = 2.95")

        monkeypatch.setattr(builder, "generate_pair_restraints", written)
    expected = make_output(tmp_path, pair_mode="edits", include_stacking=False)
    if hook == "mapping":
        assert ("atom_selection_1 = chain B and resid 20 and name O2\n"
                "      atom_selection_2 = chain A and resid 5 and name N6") in expected
    else:
        assert "distance_ideal = 2.95" in expected
    assert make_output(tmp_path, include_stacking=False) == expected


def test_canonical_native_pairs_in_both_orders_once(tmp_path):
    text = make_output(tmp_path, "B 20\nA 5\n\nA 5\nB 20\n\nA 1\nB 24",
                       pair_mode="native", include_stacking=False)
    assert text.count("base_pair {") == 2
    assert text.count("saenger_class = 19") == text.count("saenger_class = 20") == 1
    assert sha256((tmp_path / "input.pdb").read_bytes()).hexdigest() in text
    assert "base1 = chain B and resid 20" in text
    assert text.count("restrain_hbonds = True") == text.count("restrain_hb_angles = True") == 2
    assert text.count("restrain_parallelity = True") == text.count("restrain_planarity = False") == 2
    assert "enabled = True" in text and "hbond_distance_cutoff = 3.4" in text
    assert "    bond {" not in text and "    angle {" not in text and "stacking_pair {" not in text


def test_plane_controls_operate_independently_of_stacking(tmp_path):
    text = make_output(tmp_path, pair_mode="native", parallels=False, planes=True)
    assert "restrain_parallelity = False" in text and "restrain_planarity = True" in text
    assert text.count("stacking_pair {") == 22
    assert "    planarity {" not in text


def test_explicit_recipes_retain_legacy_targets_and_plane_defaults(tmp_path):
    text = make_output(tmp_path, pair_mode="edits", include_stacking=False)
    assert "base_pair {" not in text and text.count("    bond {") == 2
    assert text.count("distance_ideal = 2.8") == 2 and text.count("    angle {") == 2
    assert text.count("    planarity {") == text.count("    parallelity {") == 1
    assert "enabled = False" in text


def test_modified_and_noncanonical_pairs_keep_reviewed_edits(tmp_path):
    # Relabel just one residue to exercise routing; this fixture is not an LNA model.
    lines = [line[:17] + "ATL" + line[20:] if b20(line) else line for line in atoms()]
    text = make_output(tmp_path, "A 5\nB 20\n\nA 6\nA 4", lines=lines,
                       pair_mode="native", include_stacking=False)
    assert "base_pair {" not in text and text.count("    bond {") == 4
    assert text.count("    planarity {") == 2 and "enabled = False" in text
    assert "ATL" in text and "explicit" in text.lower()


@pytest.mark.parametrize("separation", [3.4, 4.2])
def test_one_outside_contact_keeps_whole_pair_explicit(tmp_path, separation):
    lines = atoms()
    adenine = next(line for line in lines if line[21:26] == "A   5" and line[12:16].strip() == "N6")
    x, y, z = [float(adenine[k:k+8]) for k in (30, 38, 46)]
    for i, line in enumerate(lines):
        if b20(line) and line[12:16].strip() == "O4":
            lines[i] = line[:30] + f"{x+separation:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
    text = make_output(tmp_path, "A 5\nB 20\n\nA 1\nB 24", lines=lines,
                       pair_mode="native", include_stacking=False)
    assert "saenger_class = 20" not in text and text.count("saenger_class = 19") == 1
    assert text.count("    bond {") == 2 and text.count("    angle {") == 2
    assert "cutoff" in text.lower() and "O4" in text


def test_missing_angle_anchor_does_not_silently_drop_an_angle(tmp_path):
    lines = [line for line in atoms() if not (b20(line) and line[12:16].strip() == "C4")]
    out = tmp_path / "pairs.phil"
    out.write_text("earlier output\n")
    with pytest.raises(ValueError, match=r"B:20.*C4"):
        make_output(tmp_path, lines=lines, pair_mode="native", include_stacking=False)
    assert out.read_text() == "earlier output\n"


def test_native_rejects_ambiguous_selected_residue(tmp_path):
    lines = [line[:16]+"A"+line[17:] if b20(line) and line[12:16].strip()=="N3" else line
             for line in atoms()]
    with pytest.raises(ValueError, match="alternate"):
        make_output(tmp_path, lines=lines, pair_mode="native", include_stacking=False)


@pytest.mark.parametrize("pair_mode", ["edits", "native"])
def test_crystallographic_water_is_never_a_stacking_partner(tmp_path, pair_mode):
    lines = [line for line in EXAMPLE.read_text().splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    text = make_output(tmp_path, lines=lines, pair_mode=pair_mode)
    assert text.count("stacking_pair {") == 22
    assert "base2 = chain A and resid 25\n" not in text


def test_invalid_pair_mode_is_reported_before_writing(tmp_path):
    with pytest.raises(ValueError, match="pair_mode"):
        make_output(tmp_path,pair_mode="unexpected")
    assert not (tmp_path / "pairs.phil").exists()


def test_non_nucleic_neighbours_do_not_make_base_planes(tmp_path):
    # Same chain to exercise mixed inputs. Inserting a protein or an ion never
    # declares a stack across it, even when both flanking bases are present.
    lines = atoms()
    insert_at = next(i for i, row in enumerate(lines) if row[21:26] == "A   6")
    protein = [
        f"ATOM  {9000+i:5d} {name:>4s} ALA A  45    "
        f"{30.+i:8.3f}{32.:8.3f}{18.:8.3f}{1.:6.2f}{25.:6.2f}          {element:>2}  "
        for i, (name, element) in enumerate((("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")))
    ]
    magnesium = "HETATM 9010 MG    MG A  46      40.000  35.000  25.000  1.00 25.00          MG  "
    lines[insert_at:insert_at] = [*protein, magnesium]
    text = make_output(tmp_path, lines=lines)
    assert text.count("stacking_pair {") == 21
    for number in (45, 46):
        assert f"= chain A and resid {number}\n" not in text
    assert "base1 = chain A and resid 5\n          base2 = chain A and resid 6" not in text


def test_rna_pairs_and_partial_cutoff_from_2j02(tmp_path):
    # Published RNA coordinates and the pair identities from the bundled
    # 2j02.pdb_ss.eff. G799 N2–C783 O2 is the single over-cutoff contact.
    reference = Path(__file__).parent / "data" / "2j02-rna-pairs.pdb"
    lines = reference.read_text().splitlines()
    text = make_output(tmp_path, "A 237\nA 124\n\nA 1528\nA 1507\n\nA 783\nA 799",
                       lines=lines, pair_mode="native", include_stacking=False, planes=False)
    assert text.count("saenger_class = 19") == text.count("saenger_class = 20") == 1
    assert text.count("    bond {") == 3 and text.count("    angle {") == 6
    assert "G.N2–C.O2 3.498 Å" in text


def test_native_keeps_workbook_sulfur_recipe(tmp_path):
    # Atom-name fixture only. Use the workbook's DF sulfur names on a known
    # pyrimidine. Its coordinates carry no claim about sulfur geometry.
    lines = []
    for line in atoms():
        if b20(line):
            line = line[:17] + " DF" + line[20:]
            if line[12:16].strip() == "O2":
                line = line[:12] + " S1 " + line[16:76] + " S" + line[78:]
        lines.append(line)
    explicit = make_output(tmp_path, lines=lines, pair_mode="edits", include_stacking=False)
    native = make_output(tmp_path, lines=lines, pair_mode="native", include_stacking=False)
    assert "base_pair {" not in native and "DF" in native
    assert "name S1" in explicit
    without_comments = "\n".join(line for line in native.splitlines() if not line.lstrip().startswith("#"))
    assert without_comments == explicit.rstrip("\n")


def test_adenine_guanine_uses_adenine_for_both_pair_plane_controls(tmp_path):
    model = Path(__file__).parent / "data" / "2j02-rna-pairs.pdb"
    pairs = tmp_path / "ag.txt"
    pairs.write_text("A 1365\nA 1357\n")
    output = tmp_path / "ag.eff"
    build_phil_from_pdb(model, read_base_pair_file(pairs), output,
                        pair_mode="native", include_stacking=False)
    text = output.read_text()
    # This is the A(N1)–G(N1), A(N6)–G(O6) family annotated as VIII in 2J02.
    # Check the two distinct geometries separately from the distance selections.
    for kind in ("parallelity", "planarity"):
        block = text.split(f"    {kind} {{", 1)[1].split("    }", 1)[0]
        adenine = block.split("chain A and resid 1357 and (", 1)[1].split(")", 1)[0]
        assert set(adenine.replace("name ", "").split(" or ")) == set(AT_PARALLEL_A)
    assert "saenger_class" not in text and "    angle {" not in text
    assert _template("AG_IX")[2] == AT_PARALLEL_A


def test_diaminopurine_guesser_uses_the_written_thymine_plane():
    assert _template("D_T")[3] == AT_PARALLEL_T


def test_relative_planes_require_three_distinct_atoms_per_base(tmp_path):
    lines = [line for line in atoms()
             if not b20(line) or line[12:16].strip() in {"N3", "O4"}]
    with pytest.raises(ValueError, match=r"B:20.*three distinct"):
        make_output(tmp_path, lines=lines, pair_mode="edits", planes=False, include_stacking=False)
    # A single joint plane can still include both atoms alongside a complete
    # adenine. The two donor–acceptor distance edits remain meaningful.
    text = make_output(tmp_path, lines=lines, pair_mode="edits",
                       parallels=False, planes=True, include_stacking=False)
    assert "    planarity {" in text and "    parallelity {" not in text
    assert text.count("    bond {") == 2
