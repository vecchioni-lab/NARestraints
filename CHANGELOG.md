# Changelog

## Unreleased

- Clarified how to continue a saved base-pair recipe, check its active
  hydrogen bonds and angles in Phenix, and branch a new coordinate-based
  choice after refinement.

## 1.2.0 — 2026-12-07

- Document how a Phenix base-pair distance edit affects neighbouring steric
  contacts and how to investigate an unusually short hydrogen bond.
- Use `--pair-mode native` by default for declared Watson–Crick DNA and RNA pairs.
  Phenix supplies atom-specific hydrogen bonds, both adjoining angles and
  an optional pair plane. The coordinate-bound generator keeps reviewed
  explicit recipes for modified or noncanonical pairs and for whole pairs
  outside the native contact cutoff. Select `--pair-mode edits` or Python
  `pair_mode="edits"` for the explicit recipes. Callers supplying a custom
  residue loader or pair writer keep their explicit chemical choices.
- Distinguish substituent atom labels from descriptions in the workbook's
  optional C5/C7 modification columns. The coordinate validator accepts 5MC
  and still checks named substituent atoms.
- Fix unintended automatic nucleic-acid restraints when the requested
  output contains only edits. The stacking generator skips water,
  recognized protein residues and isolated ions in a nucleotide chain.
  Relative base-plane, joint-plane and stacking controls are independent.
- Include adenine N6 in explicit A:G pair planes and align D:T guessing
  with the written thymine plane. Require three distinct mapped atoms per
  relative plane. The guesser labels the existing A:G contact pattern as
  Saenger VIII. Python callers keep the historical `AG_IX` key.

## 1.1.5 — 2026-11-27

- Use O2 opposite adenine N6 when building and scoring a canonical pair with
  PSU, P2U, B8H or UY1. Their N3–H contact to adenine N1 and the C1′–C5
  sugar attachment remain the same. All other workbook rows retain their
  previous atom roles. The optional workbook field applies to the canonical
  A:T recipe. [Measurements and scope](docs/release-v1.1.5.md).

## 1.1.4 — 2026-11-26

- Correct the sugar attachment in PSU, P2U, B8H and UY1. Their sugar C1′ bonds
  to ring C5. Pairing and stacking use the ring atoms, including N1. The
  optional workbook columns also let the base-pair guesser identify the exact
  attachment vector. Older workbooks retain their original behavior.

- Correct swapped 5BU/BRU sugar types and abbreviations, including the sorting
  view; align reviewed DF O2 mapping with atom S1, and trim all 129 literal
  `C5 ` role mappings. Document the exact 138 changed cells, source evidence
  and before/after workbook hashes; preserve unrelated values and workbook parts.
  Pair targets, numerical dictionaries and protonation are unchanged.
- Add workbook-backed regression coverage, a wheel/source integrity check
  and the machine-readable records of both workbook audits.

- Refresh the active documentation checkpoint against v1.1.3 and the subsequent
  native NASolve combined-run receipts, retaining the boundary between
  preparation/linkage/coverage passes and pending geometry/full-auto validation.
- Put the planned SMILES/CIF audit after the geometry test and before Topo/Scout
  in the NASolve-owned workflow. No audit implementation or scientific code changes.
- Consolidate current recipe documentation in the README; preserve the superseded
  port README and September handoff as exact, checksummed historical backups.

## 1.1.3 — 2026-10-08

- Preserve the existing named B:S, Z:P, K:X and D:T recipes and their
  experimental identities. NARestraints' `GC` is the shared three-contact
  *geometry template*, not a user-forced G:C identity substitution.
- Correct the reversed Z:P and K:X roles: B/P/X are guanine-like (N1/N2/O6)
  and S/Z/K cytosine-like (O2/N3/N4). Keep B:S unchanged.
- Align modified-base stacking-plane selection with those role assignments.
- Replace misleading Z/K guanine-like synthetic fixtures and add tests using
  actual `Ligands.xlsx` records from the B, S, Z, P, K, X and D sheets,
  plus a thymine partner for the separate `D_T` recipe. Also verify pair order
  reversal and the exact contact/plane atom selections.
- D denotes the reviewed diaminopurine-like role in D:T; no D:A recipe is
  registered, and none is invented in this patch. I:C stays unchanged pending
  a separate evidence-based assessment; all other recipes and the ligand
  workbook are untouched.
- GitHub candidate CI passed Python 3.10/3.12/3.14 (source and installed
  wheel/sdist) before release version bump; final 1.1.3 CI must also pass.
  The user reported 21/21 focused and a green corrected full NARestraints
  regression from the independent candidate worktree.
- The corrected Z:P pair passed native NASolve PostMR with three checked
  P:Z contacts and no geometry-force override. After an independent
  NASolve Saenger-template compatibility correction for modified off-pair
  bases, native Phenix AutoRefine reached numerical SOLVED/refine-001 with
  frozen input integrity OK. User reported good visual bonds and planes in
  Coot (mild plane deviations acceptable).
- Real B:S/K:X native NASolve tests with unavailable local component
  dictionaries remain pending and are **not** represented as passing.
  The synthetic modified-base W challenge is not proof of the true
  experimental chemistry. Existing historical runs and the dirty local
  NARestraints feature checkout remain untouched.

## 1.1.2 — 2026-09-15

- Release the previously merged modified-residue stacking fix (PR #1): explicit
  parallelity restraints for mapped modified neighbours, native stacking for
  canonical neighbours, and a warning-preserving fallback for unknown mappings.
- Bump the distribution version from 1.1.1 so the release is distinguishable
  from the older installation that lacked the stacking module.
- Preserve the dictionary-audit handoff and add an authoritative current release
  checkpoint rather than losing historical reasoning during branch cleanup.
- Add wheel/source-distribution build and non-editable installation checks,
  including all console tools and the unchanged committed ligand workbook.
- No changes to pair recipes, sulfur target values, or the ligand workbook.
  NASolve's 1AP/OP3 integration and unfinished DE repair are separate projects.

## 1.1.1 — 2026-08-25

Installable package, bundled ligand workbook, working-directory-independent
resource lookup, and CLI entry points for restraints, guessing, and mirroring.
