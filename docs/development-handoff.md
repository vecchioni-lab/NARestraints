# NARestraints development handoff

The native base-pair change builds on the pseudouridine pairing correction.
Eligible canonical A:U/T and G:C pairs use the Phenix secondary-structure
definitions by default in version 1.2.0.
Modified pairs keep the workbook edge, including O2 opposite adenine N6
in a canonical pseudouridine pair. See the [native pair guide](phenix-base-pairs.md)
and the [pseudouridine measurements](release-v1.1.5.md). The earlier handoff
is [archived with checksums](history/README.md).

**November workbook correction.** PSU, P2U, B8H and UY1 attach through
C1′–C5. The current wwPDB and Phenix 2.2.1-6174 component graphs agree
atom-for-atom and bond-for-bond for all four. The corrected workbook retains
both N1 and C5 in the base and drops C1′ from base-plane and stack selections.
All 614 other loaded records matched the source parent. The two existing
A–U hydrogen bonds still resolve for each of the four. The packaged 1.1.3
release predates these corrections. Use the workbook with its corresponding
loader. [Exact edits and source fingerprints](workbook-audit-2026-11-26.json).

**October workbook review, included in v1.1.4.** the [human audit](workbook-audit-2026-10-11.md)
and [machine-readable cell manifest](workbook-audit-2026-10-11.json) document
138 corrections: swapped 5BU/BRU sugar metadata/abbreviations and sorting copies,
the reviewed DF S1 mapping, and all 129 literal C5 trailing-space mappings.
The original workbook hash remains the v1.1.3 historical receipt; corrected
source hash is `afed0f332c3d70cd14c395005fcbccf38201e2818bb9b765c86decda309707f5`.
Artifact Tool authored the values; transplantation of only authored cell-string
indices preserves every other cell value/type/style and unrelated XLSX part.
Focused regressions: initially 6 failed/2 passed for the first corrections,
then 1 failed/8 passed for the remaining 128 spaces; final **9 passed**.
Full command `env PYTHONDONTWRITEBYTECODE=1 ../docs-check-venv/bin/python -m pytest -q`
passes **42 tests (1.69 s)**. No recipe or loader behavior changes, package
release, laptop update, or native Phenix execution is claimed.

Read the [README](../README.md) for installation and the [v1.1.5 release
record](release-v1.1.5.md) for the workbook and package evidence. NASolve's
[current handoff](https://github.com/vecchioni-lab/NASolve/blob/cedar/docs/development-handoff.md)
and [native validation ledger](https://github.com/vecchioni-lab/NASolve/blob/cedar/docs/native-modified-pair-live-validation.md)
own its integration status and next execution steps.

## Completed and bounded evidence

- [x] Installable `restraints` package, bundled workbook, working-directory-independent
  resource lookup, and generation/guessing/mirroring console tools.
- [x] Modified stacking is implemented (PR #1) and released in v1.1.2 and v1.1.3:
  mapped modified neighbours use explicit parallelities; canonical neighbours
  retain native stacking; an unknown mapping retains a generic stack with a
  warning. The September ED interpretation accounted for all 38 expected stacks.
- [x] v1.1.3 corrects Z:P and K:X role orientation to P/X G-like and Z/K C-like;
  B:S remains B G-like/S C-like, and D:T retains its separate `D_T` recipe.
  Workbook-backed tests cover these roles, atom selections, and reversed order.
  The committed workbook and sulfur targets were not changed.
- [x] The source-tree pair-matrix stager creates isolated checked inputs and hash
  manifests. It is a development helper, not a packaged runtime command.
- [x] NASolve's earlier synthetic Z:P challenge reached native PostMR and numerical
  AutoRefine success after its separate Saenger-overlay correction. The user
  reported good bonds/planes in Coot; this is software-integration evidence.
- [x] The later combined WC-like challenge containing D:T, B:S, Z:P and K:X passed
  Phaser, PostMR with 42/42 target identities, a generic-linkage diagnostic, and
  exact custom-restraint coverage checks. These were native user-run diagnostics
  using a prepared bundle; the linkage diagnostic substituted a fresh IMC
  candidate. They are **not a completed geometry/refinement test or a
  from-scratch full-auto acceptance run**.

For the combined challenge, effective sugar/glycosidic torsions and phosphate
protonation still require review before geometry qualification. Frozen inputs,
native logs and exact counts belong in NASolve's ledger rather than a second
cross-repository transcript. Synthetic target chemistry on the donor diffraction
data does not establish experimental chemical identity.

## Ownership and immediate order

NARestraints owns atom mappings, reviewed pair recipes, stacking recipes and
mirroring. NASolve owns component acquisition/cache, justified dictionary
exceptions, numerical monomer preparation, polymer linkage, explicit phosphate
intent and propagation through PostMR/refinement. A component code or a SMILES
string alone does not select a reviewed pair recipe.

NASolve's first CIF Doctor slice now implements offline dictionary assessment,
explicit same-code comparison and bounded reviewed preparation, with report-only
PostMR audits around mutation and ReadySet. The
[human overview](https://github.com/vecchioni-lab/NASolve/blob/cedar/docs/cif-doctor-human-overview.md)
explains its algorithm, tools and limits. Native/proxy validation, broader
chemical descriptors, geometry qualification and guided Topo/Scout work remain
separate follow-up in the NASolve roadmap. Source self-consistency is distinct
from independent chemical validation; numerical restraint checks stay separate.
This adds neither a NARestraints monomer generator nor a geometry-trial gate.

The target preparation workflow remains a fresh full-auto run from ligand codes
and sequence context, with no student-maintained component patches. Routine
source caching must not grow the curated exception registry. The successful
prepared-bundle diagnostic does not yet satisfy that target.

## Open NARestraints work

- [x] **Native hydrogen bonds, adjoining angles and planes.** The default
  `--pair-mode native` routes eligible canonical DNA/RNA pairs to Phenix,
  keeps supported modified and open pairs on explicit recipes, and records
  the coordinate checksum. Published 1BNA and 2J02 controls read back the
  active terms in Phenix 2.2.1-6174. A matched crystal refinement reproduces
  the same coordinates with numerical target-matched edits, while the native
  output correctly identifies the hydrogen bonds. Select `--pair-mode edits`
  for the earlier numerical targets. Calls with custom residue mappings or
  pair writers retain their explicit chemistry. See the [methods, options and
  reproduction command](phenix-base-pairs.md).
- [ ] **NASolve adoption.** Cedar owns an explicit opt-in in its revisioned
  PostMR/AutoRefine input and repeat-run checks. Preserve the original
  checkpoint’s effective restraints, component dictionaries, pair/stack
  identities and working/free observations when choosing an alternative.
- [ ] **I:C workbook/recipe mismatch.** The old AT template asks for
  pyrimidine O4 whereas DC supplies N4. The template fails on DI:DC in
  both residue orders. Qualify a named recipe against independently justified
  donor/acceptor, angle and plane geometry before enabling this family.
- [x] The A:G contact pattern is Saenger VIII in published 2J02.
  Existing callers keep the historical key `AG_IX`. Explicit A:G now
  includes adenine N6 in its plane, and D:T guessing uses the writer’s
  thymine plane. The evidence and workbook scope are in the methods above.

- [x] **Legacy workbook mappings:** reviewed DF's canonical O2 mapping (`S2` in the
  legacy workbook versus reviewed A1AAZ/DF atom `S1`) and trimmed canonical C5 spaces,
  including S6G. The correction is included in the v1.1.4 workbook.
  Keep downstream compatibility adapters until an upstream data change is
  reviewed, released and tested. Do not mutate an installed workbook at runtime.
- [x] **PSU attachment metadata.** Explicit attachment and base membership
  now cover the four confirmed rows. The 8YN pseudoisocytidine mapping still
  needs a separate whole-base review. Its source uses different atom names.
  Mirroring is a separate coordinate operation and has its own coverage item below.
- [ ] **Sulfur geometry:** audit the 3.04 A contact target / 0.2 A sigma against
  appropriate evidence. The historical 2.498 A contact was measured on a prepared
  starting model, not a demonstrated final refined distance. Keep the current
  values until a sound comparison separates monomer, starting-model and pair
  effects. DE monomer repair and the full ED comparison remain NASolve work.
- [ ] **Noncanonical angles:** `AG_IX` and `GU_XXVIII` have distance restraints but
  empty angle arrays. Add angles only from reviewed native or published geometry,
  with source provenance and atom-selection tests; do not invent precise targets.
- [ ] **Explicit geometry API:** allow a caller to select a reviewed G:C, A:T or
  G:T template independently of residue identity. Unknown templates must fail
  clearly; do not infer a geometry override from pH or relabel the residues.
- [ ] **`Other` extension lane:** `AUTHORITATIVE_SHEETS` still excludes `Other`
  and the builder limits pair categories. Permit reviewed mapping/manual use
  without inventing automatic pair eligibility or dropping unrelated output.
- [ ] **Mirroring coverage:** add DNA/RNA D→L→D, inventory, coordinate and modified/
  unsupported-residue policy checks beyond the installed CLI smoke check.
- [ ] **Small repository cleanup:** document workbook schema/recipe provenance;
  decide the role of `gu_phil.txt` and committed `.DS_Store` files before deleting
  them; review licensing. `pyproject.toml` is the installation declaration;
  `requirements.txt` is the existing pinned environment snapshot, not a second
  package specification. These files have not been changed by this docs pass.

## Maintenance contract

Preserve the public `restraints` import namespace. New scientific behavior needs
regression coverage and, for Phenix-facing syntax, an appropriate native check.
Release verification remains `bash scripts/verify_release.sh` and the recorded
CI result for the exact candidate, rather than a historical test count.

Before local implementation, inspect both repositories' status and verify the
NARestraints import in the consuming NASolve environment. The user's separate
dirty NARestraints feature checkout includes unpublished workbook edits; this
released baseline does not authorize overwriting or adopting them. Preserve
models, reflections, frozen runs and Free-R assignments.

Promote stable contracts to focused user documentation. Keep this handoff short;
retain prior evidence in the dated archive instead of appending another transcript.
Maintain a human feature descriptor explaining purpose, method, tools and
limitations for readers and manuscript authors. Update it whenever behavior,
dependencies or scientific claims change; distinguish implemented and planned work.
