# Hydrogen bonds, pair planes and stacks in Phenix

A pair range identifies two residues in the written PDB. For an eligible
Watson–Crick pair, `narestraints model.pdb pairs.txt -o pairs.eff`
asks Phenix to create its secondary-structure restraints. Supply the same
coordinate model and the generated PHIL to refinement. The output coordinate
mmCIF describes these interactions as `hydrog`. Phenix can describe a
user-added `bond` edit as `covale`, even when its chemical purpose was to
hold a base pair together. That distinction matters to a downstream reader.
[Phenix secondary-structure restraints](https://phenix-online.org/documentation/reference/secondary_structure.html).

Retain the generated PHIL and its source model with the checkpoint. In a
fixed-coordinate test, reinterpreting either returned mmCIF with secondary
structure disabled recreated zero of the two inter-base distances or four
angles. Supplying the declared native pair again restored all six terms
for both coordinate files. Changing only the two contact-type strings in
the native mmCIF had no effect on that result.

## Which pairs reach Phenix

The native mode recognizes standard DNA DA, DT, DG, DC and RNA A, U, G, C.
It requests Saenger class 20 for A:T or A:U, and class 19 for G:C, in
either input order. Repeated or reversed declarations of the same pair produce
one request. Both selected residues must have unambiguous identities in one
model. The generator checks the donor, acceptor and adjoining ring-carbon
atoms against the PDB. Native mode requires a single conformer for selected
residues. The pair range format identifies residues by chain and integer
residue number in the written asymmetric unit.

Phenix 2.2.1-6174 constructs a native distance and its adjoining angles only
while the donor–acceptor separation is strictly below 3.4 Å at interpretation.
If any expected distance rounds to 3.400 Å or more in the input, the generator
keeps the whole pair on its explicit recipe and lists the offending contacts.
That prevents a partially open G:C pair from silently losing one of its three
contacts. A recognized modified or noncanonical pair also uses its reviewed
explicit recipe. The original workbook rules still govern missing mappings.
The SHA-256 comment identifies the PDB that NARestraints used to choose the
pair recipes. To continue the same refinement, supply its saved PHIL. Phenix
reads the new coordinates and applies its cutoff to each requested native
contact. In a fixed-coordinate G:C check, the pose with one contact beyond
the cutoff retained two native distances, four adjoining angles and the pair plane.
The same PHIL at the closer coordinates gave all three distances and six
angles. Check the atom identities in the `Bond | Bond-like` and
`Bond angle | Secondary Structure restraints around h-bond` sections of the
new Phenix `.geo` report. Explicit pair terms appear under `User supplied`.

Regenerating the PHIL on a returned model reassesses the whole pair. An open
pair that kept its explicit recipe can qualify for native restraints after
refinement. Keep that new file and its source PDB together if you branch the
refinement to test the new choice.

The Python builder uses the same default as the command. To generate all
reviewed pairs as explicit edits, pass `pair_mode="edits"` in Python or
`--pair-mode edits` on the command line. Existing integrations that replace
the builder's residue loader or pair writer supply their own chemical
instructions. Those calls continue through the supplied explicit recipes.

## Distances and adjoining angles

These are the active native ideals and sigmas in Phenix 2.2.1-6174 with its
default bond-sigma scale of one. Each angle is centred at the named donor or
acceptor, between its bonded ring carbon and the atom on the partner base.

| Contact | Distance ± σ (Å) | Angle at first atom ± σ (°) | Angle at second atom ± σ (°) |
| --- | ---: | ---: | ---: |
| A N6 ··· T/U O4 | 3.00 ± 0.11 | 115.6 ± 8.34 | 121.2 ± 4.22 |
| A N1 ··· T/U N3 | 2.82 ± 0.08 | 116.2 ± 3.46 | 115.8 ± 2.88 |
| G O6 ··· C N4 | 2.93 ± 0.10 | 122.8 ± 3.00 | 117.3 ± 2.86 |
| G N1 ··· C N3 | 2.88 ± 0.07 | 119.1 ± 2.59 | 116.3 ± 2.66 |
| G N2 ··· C O2 | 2.78 ± 0.10 | 122.2 ± 2.88 | 120.7 ± 2.20 |

The explicit canonical recipes use 2.80 ± 0.20 Å for these distances. The old
A:T recipe supplies two adenine-side angles. The old G:C recipe supplies six
angles, with A:T values at the N1 and N3 centres. The `edits` option
keeps those numerical recipes. D:T has its own
three distances and four angles. B:S, P:Z and X:K use six-angle explicit
recipes with their own atom mappings. A:G and G:T have two distances each and
no reviewed angle set. The historic I:C assignment fails with the shipped DI
and DC mappings because the assigned pyrimidine template asks for O4.

An added bond changes the local nonbonded interaction list. The direct
donor–acceptor repulsion can disappear along with neighbouring repulsions.
In a matched crystal control both forms gave the same nonbonded interaction
list. Matching the angles, targets and weights gave identical Cartesian
forces and identical refined atom positions. An unusually short contact can
therefore survive either representation. Check its two local angles, density
and geometry alongside the working and free R values.

## What each plane switch controls

| User control | Geometric meaning | Default for a native pair | Default for an explicit pair |
| --- | --- | --- | --- |
| `--no-parallels` | Turn off the relative orientation restraint between the two base planes | On, σ 0.0335 | On, σ 0.027 |
| `--planes` / `--no-planes` | Restrain both bases to a **single** plane | Off, σ 0.176 if requested | On, σ 0.176 |
| `--no-stacking` | Turn off generated stacking between consecutive residues of each chain | Stacking on | Stacking on |

In the complete canonical DNA control, Phenix’s native pair and stack
planes included each base’s C1′ sugar atom. The explicit pair planes used
workbook-mapped base atoms. A relative plane can allow two bases to occupy
different planes with similar normals. A joint plane also penalizes their
separation perpendicular to that plane. Monomer ring planarity is supplied
by the chemical dictionary. For stacking, canonical neighbours use native
plane restraints with σ 0.027. Mapped modified neighbours use explicit planes.
The written chain order is a stacking convention. A designed crossover,
physical nick or symmetry-mate pair requires the construct’s own declarations.

For explicit A:G pairs the adenine plane now includes its exocyclic N6.
For D:T the guesser now measures the same thymine plane as the writer,
including O4 and the methyl carbon when present. Each side of a relative
plane needs at least three distinct mapped atoms. A review of 618 workbook
rows with representative partners found 1,407 generatable combinations.
All retained their distance and angle definitions in this plane correction.
Four rows have categories without a registered pair recipe. Screening a mapping
does not establish the chemistry of a particular modified residue in a crystal.

The generator asks for zero relative and stacking target angles. In a separate
1BNA check, Phenix parsed manually requested nonzero angles of 7° for pairs and
11° for stacks but built zero-angle restraints for both in this version. Read
back the active terms before using these parameters to model a bend.

We also displaced each participating Cartesian coordinate by ±0.00001 Å and
repeated the measurement at half that displacement. On 1BNA, the analytic
forces for the ten hydrogen-bond angles and the two joint planes agreed with
the slopes of their energies. The relative-plane force disagreed even for
a single base pair. For two pairs plus 22 stacks, the largest discrepancy at
the first displacement was 56.46 geometry-target units/Å. Cedar’s previously
qualified plane-force calculation retained the native energy and reduced
that discrepancy below 0.00000004. Generating a PHIL file does not activate
that correction in a standalone Phenix installation.
[NASolve’s native geometry checks](https://github.com/vecchioni-lab/NASolve/blob/cedar/docs/cif-doctor-human-overview.md).

To request the native hydrogen bonds and adjoining angles alone, add
`--no-parallels --no-planes --no-stacking` to the command above.

## Reproduce the public controls

The live test uses published 1BNA DNA and a ten-residue excerpt of 2J02 RNA.
It passes the generated PHIL through the Phenix refinement master parameters
and reads back the actual geometry manager. The two selected DNA pairs have
five hydrogen bonds, ten adjoining angles and two relative planes. All 22
consecutive nucleotide stacks in the duplex are present. Selecting just a
joint plane gives two joint planes and zero relative or stack planes. With
only explicit pair edits, `--no-stacking` also disables automatic nucleic-acid
detection. The earlier empty declaration let Phenix discover 32 additional
native hydrogen-bond terms and 20 stack planes on this input. Earlier generated
requests also listed water as possible stacking partners. Phenix built no
water stack in the measured control. The generator now omits those requests.

```bash
PHENIX_PYTHON=/path/to/phenix.python python -m pytest -q tests/test_native_phenix.py
```

The RNA control recovers the native G:C and A:U angles and routes a second G:C
with one 3.498 Å separation to three explicit distances and six explicit angles.
At A1357/G1365, the two recorded A:G contacts match native Saenger VIII.
Requesting IX on the same coordinates loses the second contact because A N7
is 6.23 Å from G N1. U1052/G1206 matches native class XXVIII. These two
classes produced no adjoining hydrogen-bond angles in the measured build.
NARestraints retains both explicit recipes and their historical Python keys.
The deposited 6I1V RNA control contains both uridine and pseudouridine.
Phenix builds the native U O4···A N6 contact (2.90 Å in model 1) and the
workbook-specified PSU O2···A N6 contact (2.94 Å). PSU O4 is 5.33 Å away.
Both physical PSU carbonyl oxygens belong to its base plane. This geometry
check uses a computational box for the cell-free NMR coordinates.
[Pseudouridine measurements and workbook scope](release-v1.1.5.md).

A separate Cedar control used the installed default on a scaffold carrying
six modified residues. Its original component and link dictionaries, stack
selections and reflection flags accompanied the generated PHIL through one
complete Phenix refinement cycle. The starting and final geometry reports
accounted for all 19 declared pairs. Ten used native targets and nine used
explicit recipes. All 38 backbone links and 23 monitored stereocentres
survived. The diffraction observations belonged to the unmodified host.
The control tests mixed-policy refinement and chemical identity. Local geometry
and experimental support for a modified structure still need their own review.
