# NARestraints v1.2.0

Generating restraints for a declared, closed A:T, A:U or G:C pair now asks
Phenix to create its native hydrogen bonds, an angle at each end of each bond,
and a relative base plane. Targets and widths depend on the actual contact.
Phenix identifies these contacts as hydrogen bonds in its output mmCIF.

```sh
narestraints model.pdb pairs.txt -o pairs.eff
narestraints model.pdb pairs.txt --pair-mode edits -o explicit-pairs.eff
```

The second command selects the explicit recipes used in earlier refinements.
The Python equivalents are `pair_mode="native"` and `pair_mode="edits"`.
Modified, noncanonical and partially open pairs with supported recipes retain
their explicit chemistry. A modified pyrimidine can therefore keep its own
adenine-facing oxygen in the same model as a native A:U pair. The coordinate
PDB determines eligibility. Retain it and the generated PHIL with the run.

The pair and plane controls were checked against Phenix 2.2.1-6174 using
1BNA DNA, 2J02 RNA and uridine/pseudouridine in 6I1V. The workbook reader
also distinguishes real substituent atom labels from descriptive names such
as “5-methylcytidine (RNA)”. The v1.1.5 workbook is included byte for byte.
A six-substitution scaffold completed one checked Cedar/Phenix refinement
cycle with both native and explicit contacts active and its original
work/free assignments preserved.
[Methods, numerical targets, plane-force checks and scope](https://github.com/vecchioni-lab/NARestraints/blob/v1.2.0/docs/phenix-base-pairs.md).
