# TetherDockKit user manual

TetherDockKit 1.0 — functionality as of 2026-12-26.

For installation and target preparation, see [Installation](INSTALLATION.md).
For runnable commands using a prepared receptor, see [ABL1 examples](../example/ABL1/README.md).
For NOE-specific configuration, see [Distance restraints](DISTANCE_RESTRAINT.md).
The files in [configs](../configs/) are editable configuration examples, not complete target systems.

## 1. Workflow and restraint modes

TetherDockKit uses a user-defined chemical binding motif to restrict docking with rDock and optionally refine the resulting poses with smina. It does not predict binding motifs, protonation states, experimental activity, or synthetic accessibility automatically.

A normal SMILES workflow enumerates undefined stereochemistry, finds valid motif mappings, prepares conformers, aligns each eligible conformer when position tethering is active, runs rDock, optionally minimizes each successful pose with smina, and evaluates the final restraints. The identifiers have distinct meanings:

| Identifier | Meaning |
|---|---|
| EZRS | A stereochemical variant (E/Z and R/S) |
| CORE | A particular ligand-to-reference or ligand-to-SMARTS atom mapping |
| CONF | A selected starting conformer within an EZRS state |
| POSE | An individual docking result |
| Rank | Rank among final successful results for that input ligand |

Three restraint modes are supported. Position has two alternative ways of specifying the target coordinates.

| `restraint_mode` | Required restraint inputs | Final PASS condition |
|---|---|---|
| `position` (reference) | Reference core PDB; optional SMARTS/annotation | Core RMSD at or below cutoff |
| `position` (direct) | SMARTS and `tether_coordinates` | Core RMSD at or below cutoff |
| `distance` | SMARTS and `distance_restraints` | Every specified distance at or below its limit |
| `combined` | One position input and distance restraints sharing one SMARTS | Both position and all distance criteria |

The optional `restraint_mode` belongs to the core annotation YAML, not the method YAML. If omitted, the presence of the `distance_restraints` key selects distance mode; otherwise position mode is selected. Reference PDB input alone therefore retains its usual positional behavior. Combined mode must be requested explicitly.

- In distance mode, the reference PDB is ignored (the CLI does not read the file), as are `tether_coordinates`, `tether_atoms` and the core RMSD cutoff. Atom annotations use SMARTS indices.
- In position mode, distance restraints are ignored. Reference PDB and direct coordinates remain mutually exclusive.
- Combined mode requires both types of restraint. It uses one common SMARTS mapping; independent position and distance SMARTS queries are not supported.
- Missing active inputs, malformed active fields, unknown annotation keys and invalid mode names are configuration errors. Inactive restraint fields are not used. Common atom rules must still be valid.

The same behavior applies to both CLIs and the public Python API. No caller-side restraint selection is required. The actual mode appears in startup output and in the batch `run.log`.

## 2. Inputs and command-line interface

### 2.1 Ligand formats

| Input | Treatment |
|---|---|
| SMILES | Parse graph; optional EZRS enumeration and conformer generation |
| 2D MOL | Read graph and specified stereochemistry; same workflow as SMILES |
| 2D SDF/SD | Each readable record is an independent ligand |
| 3D MOL | Fixed-3D starting geometry; bypass EZRS and CONF generation |
| 3D SDF/SD | Each readable record is an independent fixed-3D input |
| 3D PDB | One molecular graph and at most one MODEL; fixed-3D starting geometry |
| Batch CSV | One row per ligand, with `Mol_ID` and `SMILES` |

Fixed-3D does **not** mean immobile during docking or smina refinement. Existing coordinates are used as the starting geometry; missing hydrogens are added. For position restraint the molecule is still rigidly aligned to the reference before docking. Existing stereochemistry and molecular graph are retained rather than enumerated. Supply separate SDF records for multiple 3D structures on the CLI. The Python API can use multiple 3D conformers of the same RDKit Mol with `fixed_3d=True`.

PDB input must contain valid chemistry and 3D coordinates. TDock attempts to read it using RDKit; correct bond orders, connectivity, protonation and stereochemistry are the user's responsibility. Use MOL/SDF if PDB chemistry is uncertain. Multi-MODEL output PDBs are not supported as multi-conformer input. Unreadable SDF records are skipped with a warning; no readable records is an input error.

### 2.2 Preparing a reference core

```bash
prepare_core.py CORE_SMILES LIGAND_PDB [-m MATCH_INDEX] [-c CORE_PDB]
```

The first argument is the SMILES of the desired core (not an arbitrary SMARTS query). The ligand PDB should be in the receptor's coordinate frame. The utility extracts the matching heavy-atom positions and adds hydrogens to the isolated core; it does not create a protein cavity. If multiple core matches exist, inspect the listed matches and supply the desired **zero-based** `-m/--match_idx`. Printed atom indices are 1-based. The default output of `-c/--core_pdb_file` is `mol_ref_core.pdb`. Check that the output was actually created and that the selected substructure is correct.

The ABL1 example shows extraction of a five-heavy-atom thiazole ring and an eight-heavy-atom motif including its exocyclic amino N and carbonyl group.

### 2.3 Single and batch commands

```bash
run_tdock.py LIGAND [REF_CORE_PDB] [options]
run_tdock_batch.py MOLECULES_CSV [REF_CORE_PDB] [options]
```

In reference-position mode the reference PDB is required. In direct-position or distance-only mode it can be omitted. The optional reference argument is not a receptor protein file.

Common options:

| Option | Default | Meaning |
|---|---|---|
| `--config FILE` | `tether_dock.yaml` | Method settings |
| `--core-annotation FILE` | None | Motif and restraint YAML |
| `--core-smarts SMARTS` | None | Optional core query; if also supplied in annotation, the definitions must be identical |
| `--core-eligible-atoms 1,2,...` | All input atoms | All matched core atoms must belong to this list (1-based original input indices) |
| `--mapped-smiles` | Off | Display 1-based atom-index-mapped SMILES for debugging |
| `--core-rmsd-cutoff FLOAT` | 1.0 Å | Nonnegative final RMSD threshold, ignored in distance mode |
| `--random-seed INT` | None | Seed for stochastic steps; integer from 0 through 2³¹ − 1 |
| `-o/--out-dir DIR` | `dock` | Final outputs |
| `--tmp-dir DIR` | `tmp` | Working files |
| `--keep-tmp` | Off | Keep intermediate files |
| `--score-print MODE` | Single: `all`; batch: `none` | Console report selection |
| `--structure-write MODE` | `all` | Final structure selection |

Single only:

| Option | Default | Meaning |
|---|---|---|
| `--input-type auto/smiles/file` | `auto` | Auto treats existing files and recognized file suffixes as files, otherwise as SMILES |
| `-m/--mol-id ID` | Input-derived | Override output ID; SMILES default `molid`, file IDs may use title or stem; SDF records get unique suffixes as needed |

Batch only (see section 7):

| Option | Default | Meaning |
|---|---|---|
| `--num-workers INT` | 1 | Serial at 1; 0 auto CPU selection; positive values set worker limit |
| `--score-write MODE` | `all` | Per-molecule text reports |
| `--skip-existing / --no-skip-existing` | True | Reuse valid completed per-ID caches or force recalculation |

The available output modes are `none`, `best`, `best_per_ezrs_core`, and `all`. They control presentation/storage, not sampling, ranking or the full return bundle. Use the installed scripts' `-h` for syntax. Refer to the ABL1 example README for complete commands; there is no need to invent new target coordinates to follow it.

## 3. Chemical matching and annotation

### 3.1 Reference position and SMARTS

With only a reference PDB, the reference heavy-atom molecular graph is the query. Alternatively, provide a SMARTS query that matches both the reference and intended ligands. This enables controlled scaffold changes such as ring-element substitution while keeping the selected positions.

Matching respects stereochemistry specified by the query. Unspecified query stereochemistry does not impose a stereochemical restriction. Every valid distinct atom mapping can generate a CORE; chemical symmetry does not automatically collapse different positional correspondences. The full mapping is evaluated against atom annotation and core eligibility before reducing to a tether subset. A reference-side SMARTS must match the reference; a ligand without a valid match produces a normal docking failure.

### 3.2 Core annotation options

| Key | Meaning |
|---|---|
| `restraint_mode` | Optional explicit mode (section 1) |
| `core_smarts` | SMARTS shared by active restraints, optional for reference-only position docking |
| `tether_atoms` | Reference heavy-atom names or positive integer indices used for alignment, rDock tethering and final RMSD; omitted/null means all mapped atoms |
| `tether_coordinates` | Mapping of positive 1-based SMARTS indices to XYZ in Å for direct position |
| `distance_restraints` | List of independent upper-bound distance conditions (see [distance restraints](DISTANCE_RESTRAINT.md)) |
| `atoms` | Optional rules on matched atoms; default empty mapping |

The annotation and method configuration are separate files. Unknown keys are errors. Quote SMARTS strings and use unquoted integer keys when referring to SMARTS indices.

Atom identification differs by mode:

| Reference position | Direct position or distance-only |
|---|---|
| PDB heavy-atom name, integer reference index (1-based), or legacy `index_N` for `atoms` | Unquoted positive 1-based SMARTS atom index for `atoms` |
| `tether_atoms` accepts PDB names or integers | `tether_coordinates` specifies the tethered atoms; distance mode ignores tether selection |

For reference-based combined mode, `atoms` and `tether_atoms` refer to reference atoms, but distance `ligand_atoms` always refers to the SMARTS order. Reference atom names are the PDB atom-name field, not atom serial numbers. Named reference atoms must resolve uniquely and be covered by every reference SMARTS match.

### 3.3 Atom rules

An entry in `atoms` must contain at least one of the following rules:

| Rule | Meaning |
|---|---|
| `allowed_elements` | Allowed heavy elements for the matched ligand atom |
| `min_external_heavy_atoms` | Minimum number of external heavy atoms in connected substituent branches |
| `max_external_heavy_atoms` | Maximum number of external heavy atoms in connected substituent branches; zero prevents external growth |
| `allowed_external_elements` | Allowed elements of directly attached external heavy atoms |

External means outside the **entire ligand SMARTS match**, not outside the tether subset. The count includes connected external heavy atoms reachable without crossing another matched core atom; it is not merely the number of immediate neighbors. Element restrictions on attached external atoms apply only to the immediate attachment. Hydrogens are excluded. Use the min count to require attachment, not just an allowed-element list. All specified rules must hold. Omitting a rule leaves that condition unrestricted.

In the ABL1 five- and eight-atom annotation examples, the ring-element rule permits S, O or C and attachment rules constrain the directions of growth. These are illustrative rules, not universal medicinal chemistry filters.

### 3.4 Partial tethering and direct coordinates

For reference-based partial tethering, use a larger SMARTS/coordinate-containing reference to match a larger chemical motif than the part used for positioning. List the physically tethered atoms in `tether_atoms`. The eight-atom ABL1 example matches eight atoms but positions only five.

For direct position, specify only the target coordinates used for alignment. For a six-atom SMARTS with coordinates for indices 1–3, all six atoms must match the query and satisfy their rules; only the three listed atoms are aligned, tethered and included in RMSD. Do not provide a reference PDB or non-null `tether_atoms` in direct positional mode. Numeric keys refer to the SMARTS order.

Ligand geometry is generated independently and rigidly aligned to the target coordinates; the numbers do not overwrite atom coordinates or set bond lengths. RMSD is calculated with the fixed mapping in the receptor coordinate system, without a new best-fit superposition. A one-atom positional restraint fixes a point, not orientation; multiple points define position more tightly. Choose rDock rotational and translational settings in the receptor PRM accordingly. RMSD is an aggregate metric, not an individual maximum distance for every atom.

### 3.5 Distance and combined

Distance mode can match chemically different motifs using recursive SMARTS and only the specified atom(s). It uses free rDock translational, rotational and dihedral sampling, with NOE penalties. Each `restraint_distance` sets the penalty threshold; an optional `cutoff_distance` separately controls final-pose filtering and defaults to no cutoff when omitted or null. Combined mode retains the positional sampling settings in the receptor PRM and adds NOE. Both are experimental extensions requiring an rDock build with working NOE atom-name registration. See [Distance restraints](DISTANCE_RESTRAINT.md) for endpoint naming, reduction modes, penalty/cutoff behavior, and limitations.

## 4. EZRS and ring conformational sampling

### 4.1 EZRS

EZRS enumeration resolves unspecified tetrahedral R/S and double-bond E/Z configurations while retaining specified stereochemistry, deduplicating R/S variants using canonical isomeric SMILES internally and using RDKit unique E/Z enumeration. Output stereoisomer SMILES and mapped indices preserve the atom-order convention of the processed molecule. Disable enumeration only when the input stereochemistry is already resolved or when that is intentional. Unspecified stereoisomers can increase the docking workload substantially. The toolkit does not enumerate tautomeric/protonation alternatives automatically.

### 4.2 CONF

Ordinary docking searches rotatable bonds; starting ring conformations may require separate sampling. TDock identifies candidate rings of at least six atoms in the RDKit SymmSSSR with at least two nonaromatic ring atoms not participating in any double bond (including exocyclic double bonds). This is a heuristic, not a full ring-barrier calculation. If no target ring is present or CONF enumeration is disabled, one starting conformer is used (unless fixed 3D inputs supply conformers).

For target rings, ETKDG generates candidates and UFF optimizes them. The default descriptor is the signed distance of ring atoms from their best-fit plane; an alternative uses cyclic ring torsions. Distances combine the maximum ring-wise RMS differences, with complete-linkage clustering. Whole-molecule stereochemistry-preserving automorphisms may reduce symmetry-equivalent ring descriptions; ring-to-ring exchange is not handled. The lowest UFF energy represents each basin. When the number of basins exceeds `max_states`, diversity selection retains the lowest-energy representative followed by farthest-point states with ring-wise scaling; `uff` instead takes the lowest-energy representatives. UFF scores are for starting-state selection, not binding affinity or a hard energy-window filter.

Optional stereo QC checks generated conformers against assigned stereo and can reject inconsistent 3D states. It is off by default. The ETKDG timeout is for conformer generation per stereoisomer (seconds; zero allows unrestricted generation), not for the whole docking job or UFF optimization.

For debugging the standalone conformer analyzer, run `python -m tetherdockkit.tdock_conf -h`. For stereoisomer inspection, run `python -m tetherdockkit.tdock_ezrs -h`.

## 5. Method configuration reference

The method file is a YAML mapping. Omitted keys inherit defaults, and unknown keys are errors (additional positive integer thresholds are allowed within `rdock.runs_by_conformer`). Use ordinary YAML booleans and unquoted numeric values. Explicit executable paths and method file paths are resolved relative to the YAML directory; executable names such as `rbdock` are searched on PATH. Paths inside external-engine configuration files must conform to those engines' rules. The working directory of the target remains important.

All current defaults:

| Key | Default | Meaning |
|---|---|---|
| `ezrs.enabled` | true | Enumerate undefined E/Z and R/S |
| `conformation.enabled` | true | Select ring CONF states; false uses a single generated conformer |
| `conformation.num_samples` | 30 | Number of ETKDG conformers requested for ring sampling |
| `conformation.conf_generation_timeout` | 10 | ETKDG timeout in seconds per stereoisomer; 0 unlimited |
| `conformation.max_states` | 5 | Maximum selected CONF states per generated stereoisomer |
| `conformation.uff_iters` | 300 | UFF optimization iteration limit |
| `conformation.descriptor` | plane | `plane` or `torsion` |
| `conformation.plane_cutoff` | 0.15 | Clustering cutoff in Å RMS for plane descriptor |
| `conformation.torsion_cutoff` | 15.0 | Clustering cutoff in degrees RMS for torsion descriptor |
| `conformation.symmetry` | true | Use symmetry-equivalent ring index mappings |
| `conformation.selection` | diversity | `diversity` or `uff` |
| `conformation.stereo_qc` | false | Optional stereo quality control |
| `rdock.run` | rbdock | rDock executable |
| `rdock.prm` | dock_tether.prm | Docking search parameter file |
| `rdock.receptor_prm` | receptor.prm | Target receptor, cavity and ligand sampling parameters |
| `rdock.noe_weight` | 5.0 | Positive NOE penalty weight when distance restraints are active |
| `rdock.noe_quadratic` | true | Quadratic penalty; false selects linear penalty |
| `rdock.runs_by_conformer` | 1:20, 2:10, 3:7, 4:5, 5:4 | Repetitions per selected conformer, per CORE |
| `refinement.method` | smina | `none` for rDock alone or `smina` for optional minimization |
| `refinement.smina_run` | smina.static | smina executable |
| `refinement.smina_config_file` | config.txt | smina receptor/grid settings |
| `ligand.prepare_run` | prepare_ligand4 | Ligand PDBQT preparation executable for smina |

The positional RMSD cutoff is a run-level option, not a method YAML setting. For N selected conformers choose the first threshold in ascending order that is at least N; if N exceeds all keys, use the largest key's value. Default five CONF states therefore give 4 rDock replicates each. Different EZRS can have different CONF counts, and the budget is repeated for each compatible CORE.

Use `configs/dock_tether.prm` for a shorter search followed by smina refinement. When operating rDock alone, consider setting `rdock.prm: dock_tether_full.prm`, using the longer rDock search protocol in configs. Both are editable templates. The receptor PRM sets positional translation/rotation/dihedral modes independently of the search PRM. Compare protocols consistently across ligands and targets; the default is not a universal optimum.

## 6. Scores, final restraints and structure output

Each successful rDock pose is refined by smina if requested. The final ranking source is:

| Refinement | Final score | Structure format |
|---|---|---|
| none | rDock SCORE.INTER, fallback SCORE | SDF |
| smina | smina affinity | PDB |

The engines' scores are not interchangeable experimental binding free energies. Lower scores rank first within the applicable restraint group. The final PASS flag uses applicable RMSD and explicitly enabled distance cutoffs after optional refinement. A successful pose passes if no cutoffs apply. The selection orders successful PASS results before successful FAIL results, then errors. If there is no PASS result, the best successful FAIL is returned as a fallback. A valid result is not necessarily cutoff-passed. No successful poses means no best result, not zero affinity. For reliable downstream decisions, check both the failure field and `cutoff_passed`.

**Boron in smina.** To accommodate smina's lack of ligand boron atom type support, TDock identifies B using the mapped RDKit atomic number and substitutes C only as a temporary ligand PDBQT atom type. Original atom names, mapping, partial charges, rDock input and final chemical identity are retained. The final score source is `smina affinity (B->C)` for affected molecules. This is compatibility approximation, not physically validated boron scoring or covalent docking support.

Final files are grouped as `Mol_ID_EZRSn_COREn.sdf` or `Mol_ID_EZRSn_COREn.pdb`; CONF and POSE distinguish records/models inside a group. `all` writes all successful structures (including successful FAILs), `best` writes the global best, `best_per_ezrs_core` writes one best per pair, and `none` writes no structures. No structure is written for an unsuccessful result. Single-run CLI does not produce the aggregate batch CSVs. Output selection does not change ranks, scores or number of poses calculated.

## 7. Batch docking, restart and outputs

Batch inputs require UTF-8 CSV headers `Mol_ID,SMILES`. Extra columns are ignored. IDs must be unique, nonempty, and safe as filename components: alphanumeric characters, hyphen, underscore and dot; leading/trailing underscore or dot are forbidden. IDs are not silently normalized. Invalid SMILES entries are retained as failed results. A common core eligible index set applies to every molecule; only use this if it is meaningful for all input orders.

`--num-workers 0` automatically selects the CPUs available to the process (process CPU count or affinity when available, otherwise CPU count), capped by the number of molecules. Scheduler quotas are not necessarily detected. Use explicit workers when resource allocation matters. There is no multi-node scheduling or automatic input splitting; for large screens, partition input at the caller level. Each worker handles a molecule independently. The full result dictionary is gathered in memory; choose a manageable batch size.

The CLI writes:

| File/directory | Content |
|---|---|
| `results_mols.csv` | One row per input ID, in input order; best result or failure |
| `results_poses.csv` | Complete pose and error records, grouped by input order and rank |
| `structures/` | Selected structures per ID/EZRS/CORE |
| `scores/` | Selected text reports, one per input ID |
| `run.log` | Version, input arguments, effective method settings, restraint mode, relevant distances, elapsed time, errors and status |

Headers (in order):

```csv
Mol_ID,SMILES,Best_EZRS_SMILES,Dock_Score,Score_Source,Core_RMSD,Cutoff,EZRS,CORE,CONF,POSE,Rank,Error,Distances
```

```csv
Mol_ID,EZRS_SMILES,EZRS,CORE,CONF,POSE,Rank,Dock_Score,Score_Source,Core_RMSD,Cutoff,Error,Distances
```

`SMILES` is the input; EZRS SMILES identifies the actual evaluated stereo variant. `Distances` is a JSON list in YAML restraint order; CSV quoting is normal. Blank score/RMSD fields represent missing values (RMSD is not applicable to distance-only). `Error` can include partial failures even if a successful best result exists. Use the PASS/FAIL field rather than treating absence of an error as proof of constraint satisfaction.

### Restart

In a batch run, each worker writes the required individual structure and score files, then atomically publishes an uncompressed per-ID cache bundle at `.cache/Mol_ID.pkl`. A normal recorded docking failure is a completed result; an interrupted job without valid cache and expected nonempty outputs is recomputed. Caches contain Python results, not duplicated structures. Reuse is enabled by default; `--no-skip-existing` forces recalculation for all current IDs. Existing artifacts for recalculated IDs may be replaced; unrelated IDs are preserved.

After successful aggregate CSV output the CLI removes current input IDs' caches. A completely finished batch with no cache cannot skip docking just by reading the old PDB, SDF and TXT files. To resume an interrupted batch, stop all surviving processes and keep the same output directory, ID-to-SMILES mapping, settings, and write options. The toolkit does not compare configuration or SMILES hashes. Use a new directory for different calculations, including changed restraint modes. Never run simultaneous jobs in one output directory. Use only trusted pickle caches; normal atomic publication does not protect against arbitrary corruption.

## 8. Python API

Public entry points: `load_tether_config`, `tether_dock`, `select_score_results` in `tetherdockkit` and `BatchDocking`, `clear_batch_cache` in `tetherdockkit.tdock_batch`. These use the same mode-selection rules as the CLI. Example below assumes execution in the prepared ABL1 directory with working external engines:

```python
from rdkit import Chem
from tetherdockkit import load_tether_config, tether_dock

cfg = load_tether_config("tether_dock.yaml")
ref = Chem.MolFromPDBFile("mol_ref_core5.pdb", removeHs=True,
                          proximityBonding=False)
mol = Chem.MolFromSmiles("c1c(C(=O)Nc2c(cccc2Cl)C)sc(Nc2cc(nc(C)n2)N2CCN(CCO)CC2)n1")
result = tether_dock(mol, ref, "test", config=cfg, random_seed=1234,
                     structure_write="none")
best = result["best_global"]
if best is not None and best.get("cutoff_passed") is True:
    print(result["best_score"], result["best_smiles"])
```

Use `core_annotation="core_annotation_distance.yaml"` or its dictionary equivalent for distance-only; `m_ref_dock=None` is recommended, but a supplied reference Mol is ignored in distance mode. No additional caller logic is needed. Direct-position likewise uses a None reference and a direct annotation. Core eligible indices in the API are zero-based input RDKit atom indices, **not** the CLI convention. With fixed-3D input explicitly set `fixed_3d=True`. Do not use unsupported kwargs from the CLI.

### Single API options

`tether_dock(m, m_ref_dock, mol_id, config=None, tmp_dir="tmp", out_dir="dock", keep_tmp=False, structure_write="best", core_rmsd_cutoff=1.0, random_seed=None, analysis=False, fixed_3d=False, tmp_id=None, core_smarts=None, core_annotation=None, core_eligible_atoms=None)`

The method config accepts a loaded config or a raw dictionary (resolved against current directory). A raw dictionary without explicit values uses the method defaults. `tmp_id` is an optional work-file ID; use distinct IDs for simultaneous calculations. For independently parallelized calls use unique temporary and output paths/IDs. `analysis=True` additionally retains EZRS-level core and CONF details. API defaults differ from CLI (notably structure writing defaults to `best`).

Essential bundle keys:

| Key | Meaning |
|---|---|
| `best_global`, `best_score`, `best_smiles` | Best successful result, score and selected SMILES; None if absent |
| `best_ezrs`, `best_core`, `best_conf`, `best_pose` | Identifiers of selected pose |
| `all_results`, `best_per_ezrs`, `best_per_ezrs_core` | Full metadata records and grouped bests |
| `structure_files`, `structure_writes` | Paths actually written and counts |
| `core_rmsd_cutoff`, `distance_restraints`, `core_index_basis` | Applicable restraints and indexing convention |
| `stereo_analysis`, `ezrs_results` (analysis) | Input stereo diagnostics and optional generation/mapping details |
| `random_seed`, `refinement_method`, `fixed_3d` | Run metadata |

Pose keys include `dock_score`, `score_source`, `smiles`, `rmsd_core`, `rmsd_cutoff_passed`, `cutoff_passed`, `restraint_distances` and `distance_cutoff_passed` when applicable (None if no distance cutoff is enabled); `error_code` and optional `error_detail` identify failures. Intermediate rDock scores, smina score/RMSD, before/after core RMSD and runs are retained where available. Use `get` for conditional fields, particularly failures. Internal error records can carry placeholder numeric values; always test `error_code` before using scores. Public rows contain metadata rather than RDKit pose Mol objects. Request structure writing to obtain actual pose coordinates. The package version and legacy internal bundle version label are not necessarily the same.

`select_score_results(bundle, mode)` returns selected metadata rows without altering the full bundle or writing structures.

### Batch API

```python
from rdkit import Chem
from tetherdockkit import load_tether_config
from tetherdockkit.tdock_batch import BatchDocking

if __name__ == "__main__":
    cfg = load_tether_config("tether_dock.yaml")
    ref = Chem.MolFromPDBFile("mol_ref_core5.pdb", removeHs=True,
                              proximityBonding=False)
    docking = BatchDocking(ref, cfg, num_workers=4)
    results = docking.run({"ABC001": "c1c(C(=O)Nc2c(cccc2Cl)C)sc(Nc2cc(nc(C)n2)N2CCN(CCO)CC2)n1"},
                          out_dir="batch_001", structure_write="none",
                          score_write="none")
```

For use from other programs, construct `BatchDocking(m_ref_dock, config=None, num_workers=1, *, core_smarts=None, core_annotation=None, core_eligible_atoms=None, core_rmsd_cutoff=1.0, random_seed=None)`. Its `run(molecules, *, out_dir="dock", tmp_dir="tmp", keep_tmp=False, structure_write="all", score_write="all", mapped_smiles=False, skip_existing=True, keep_cache=False)` takes an ordered dictionary `{Mol_ID: SMILES}` and returns an ordered dictionary of single-ligand bundles with `elapsed_seconds` added (compatible failure bundles for invalid inputs). It does **not** read or aggregate CSV; that is the caller's responsibility. A Python caller needing to durably save external results before deleting caches should use `keep_cache=True`, then call `clear_batch_cache(out_dir, molecules)` only after successful saving. Do not independently split the same output directory among jobs. Use an entry-point guard for multiprocessing spawn environments.

## 9. Troubleshooting and scope

| Symptom | Checks |
|---|---|
| Config startup error | Check unknown keys, active restraint information and supplied mode; use filename and executable paths appropriate for the configuration directory |
| No core match | Inspect SMARTS, aromaticity/stereo, reference connectivity, rules and eligibility indices; compare mapped SMILES |
| No CONF or embedding failure | Inspect input chemistry, charges and assigned stereo; adjust ETKDG sampling/timeout if appropriate |
| rDock cannot find receptor/cavity | Run from target directory; check PRM paths, .as basename, engine data paths and installation |
| NOE atom names fail to register | Use a fixed rDock build and exact receptor MOL2 atom names; see distance guide |
| smina/prepare_ligand4 fails | Check executable and Python environment, file format, atom types and score error details; verify both receptor files share coordinates |
| No PASS but successful scores | Review thresholds, matching, pose geometry and target restraints; a FAIL fallback is not a successful constraint match |
| Unexpected reuse after changing conditions | Use a new output directory or disable skip-existing; inspect run.log |

Use the same inputs, conformer/docking settings, engine builds and fixed random seed when comparing runs. Timing may vary; exact numerical identity across platforms and engine versions is not guaranteed. Use `--keep-tmp` for debugging, then remove only your own generated files after inspection.

TetherDockKit is a docking workflow, not a receptor preparation, reaction chemistry, ligand force-field validation, covalent docking, or induced-fit prediction system. Distance results use fixed input receptor coordinates, not a dynamically updated receptor pose. Conformer and restraint thresholds are target-specific. Binding motif-guided docking does not establish binding, potency or selectivity without appropriate independent validation.
