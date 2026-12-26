# ABL1 docking examples (2GQG)

Run the commands in `example/ABL1` after installing TetherDockKit and its docking engines. The supplied receptor and cavity are shared by all examples. Adjust executable names in `tether_dock.yaml` if needed. No cavity generation is required. For detailed settings, inputs and results, see the [user manual](../../docs/USER_MANUAL.md).

```bash
SMILES='c1c(C(=O)Nc2c(cccc2Cl)C)sc(Nc2cc(nc(C)n2)N2CCN(CCO)CC2)n1'
OXAZOLE='c1c(C(=O)Nc2c(cccc2Cl)C)oc(Nc2cc(nc(C)n2)N2CCN(CCO)CC2)n1'
```

## 1. Prepare reference cores

The two reference PDB files are supplied, but can also be generated from the ligand PDB. The numbers 5 and 8 refer to heavy atoms (the generated PDBs also contain hydrogens).

```bash
prepare_core.py 'c1nccs1' pdb/2GQGA_1N1.pdb -c mol_ref_core5.pdb
prepare_core.py 'Nc1ncc(C=O)s1' pdb/2GQGA_1N1.pdb -c mol_ref_core8.pdb
```

## 2. Reference-based position tethering without annotation

```bash
run_tdock.py "$SMILES" mol_ref_core5.pdb --random-seed 1234 -o dock_reference5
```

## 3. Reference-based position tethering with annotation

Both annotation files allow changes to the ring element at the reference S position. The oxazole analogue demonstrates this usage. Atom rules specify permitted elements and external substituents using reference PDB atom names. The eight-atom example matches the ring plus amino N and carbonyl C/O, but tethers only the five ring atoms. The five-atom example tethers the whole match. See the YAML comments for each option.

```bash
run_tdock.py "$OXAZOLE" mol_ref_core5.pdb --core-annotation core_annotation5.yaml --random-seed 1234 -o dock_annotation5
run_tdock.py "$OXAZOLE" mol_ref_core8.pdb --core-annotation core_annotation8.yaml --random-seed 1234 -o dock_annotation8
```

## 4. Direct position tethering

The same chemical rules and five target positions can be specified without a reference PDB. Integer keys refer to the SMARTS atom order (1-based). Only atoms with supplied coordinates are tethered; do not specify `tether_atoms`. Atom rules apply even to matched atoms without coordinates.

```bash
run_tdock.py "$OXAZOLE" --core-annotation core_annotation_direct5.yaml --random-seed 1234 -o dock_direct5
run_tdock.py "$OXAZOLE" --core-annotation core_annotation_direct8.yaml --random-seed 1234 -o dock_direct8
```

## 5. Distance-only restraint

A recursive SMARTS matches either an aromatic N acceptor or a carbonyl O as one query atom. The upper-bound restraint to MET318 backbone N is 3.5 Angstrom. This example requires an rDock build with the NOE atom-name fix (see [installation](../../docs/INSTALLATION.md)). The toolkit generates the NOE-enabled receptor parameters automatically. Do not add an NMR section to `receptor.prm`.

```bash
run_tdock.py "$SMILES" --core-annotation core_annotation_distance.yaml --random-seed 1234 -o dock_distance
```

## 6. Batch docking and restart

```bash
run_tdock_batch.py molecules.csv mol_ref_core5.pdb --num-workers 3 --random-seed 1234 -o dock_batch
```

To resume an interrupted batch, stop surviving processes and repeat the same command with identical inputs and settings. Completed molecules with valid caches are skipped by default. Final CSVs are written to `dock_batch/`.

For a 3D ligand input, use `pdb/2GQGA_1N1.pdb` instead of the SMILES in example 2 and select a different output directory. The analogues, atom rules and 3.5 Angstrom cutoff illustrate usage; they are not validated activity or screening criteria.
