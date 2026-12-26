# TetherDockKit (TDock)

TetherDockKit is a molecular docking toolkit for binding motif-guided drug discovery.

It supports E/Z and R/S stereoisomer enumeration, ring conformational sampling, multiple core matching, core annotations, partial tethering, direct position tethering, NOE distance restraints (development extension), rDock docking, and optional smina refinement. Both single-molecule and parallel batch docking are supported through command-line interfaces and a Python API.

## Documentation

- [Installation and target preparation](docs/INSTALLATION.md)
- [Detailed user manual](docs/USER_MANUAL.md)
- [Distance restraints](docs/DISTANCE_RESTRAINT.md)
- [Runnable ABL1 examples](example/ABL1/README.md)

## Installation

```bash
conda env create -f environment.yml
conda activate tetherdockkit
pip install .
```

The provided Conda environment specifies the dependency versions for installation; minimum supported dependency versions have not been established. It installs AutoDockTools separately from the TetherDockKit Python package. rDock must be installed separately using one of the following routes:

- **Conda (position tethering):** `conda install -c conda-forge -c bioconda rdock=24.04.204_legacy`. This known package does not support distance restraints correctly.
- **Source build (position and distance):** use a build containing the NOE atom-name fix (`57b6db3` or equivalent). See [Installation guide](docs/INSTALLATION.md) for compilation, environment variables and compatibility checks. Future fixed binary packages may also be used after verification.

If using smina refinement, download the upstream Linux static binary (not bundled):

```bash
wget https://downloads.sourceforge.net/project/smina/smina.static -O "$CONDA_PREFIX/bin/smina.static"
chmod +x "$CONDA_PREFIX/bin/smina.static"
smina.static --version
```

Upstream downloads: https://sourceforge.net/projects/smina/files/. Check platform compatibility. Use `refinement.smina_run` to specify an explicit alternative executable path. Bare executable names resolve through PATH; relative explicit paths resolve relative to the YAML. The external programs retain their own licenses.

## Usage

```bash
prepare_core.py -h
run_tdock.py -h
run_tdock_batch.py -h
```

Copy the templates from `configs/` into your target directory. Prepare the reference core PDB, rDock receptor/cavity files, and (if enabled) smina configuration. These target-specific inputs are not provided by the templates. Set `refinement.method: none` to omit smina refinement.

Method configuration (`tether_dock.yaml`): unknown keys are startup errors; omitted keys retain defaults. `rdock.runs_by_conformer` accepts additional positive integer thresholds.

```python
import tetherdockkit as tdock
```

Public functions: `load_tether_config`, `tether_dock`, `select_score_results`. The single-molecule API accepts RDKit Mol objects. Caller programs can manage their own multiprocessing.

## Direct position tethering

Instead of matching a reference core PDB, specify target XYZ coordinates directly in the receptor coordinate frame (in Angstrom). The following example uses the five atoms of a thiazole ring from an ABL1 reference core, in SMARTS atom order. The same example is provided in `configs/core_annotation_direct.yaml`.

```yaml
restraint_mode: position
core_smarts: "c1nccs1"
tether_coordinates:
  1: [45.012, 80.868, 38.742]
  2: [45.540, 81.939, 38.102]
  3: [46.611, 82.620, 38.841]
  4: [46.775, 82.067, 40.044]
  5: [45.812, 80.677, 40.296]
atoms: {}
```

```bash
run_tdock.py 'c1nccs1' --core-annotation core_annotation_direct.yaml
run_tdock_batch.py molecules.csv --core-annotation core_annotation_direct.yaml --num-workers 4
```

Ligand conformers are generated independently of the target coordinates (or taken from an existing 3D input) and then rigidly aligned to the specified positions before docking. The target coordinates do not overwrite ligand atom coordinates or impose bond lengths. Differences in core geometry may nevertheless affect the alignment RMSD and final cutoff.

In the Python API pass `m_ref_dock=None` to `tether_dock` or `BatchDocking`, with `core_annotation` as a YAML path or dictionary. In direct mode, `tether_coordinates` and `atoms` use unquoted integer keys (1-based SMARTS atom order). The complete SMARTS is matched; only the atoms with supplied coordinates are aligned and tethered, and only these atoms enter final core RMSD. Existing annotation and core eligibility still apply to the full match. A single tether atom has RMSD equal to its distance from the target point; multiple atoms use RMSD, not a maximum per-atom distance. Do not specify a reference PDB or non-null `tether_atoms` in direct mode. In reference mode, integer indices may also be used alongside existing PDB names (and legacy `index_N` annotation keys).

The rDock receptor `.prm` controls translation and rotation independently; TDock does not change those parameters. For one tether atom, consider `ROT_MODE FREE`. The final `--core-rmsd-cutoff` is independent of rDock motion settings and is applied after optional refinement.

## Distance restraints (development extension)

Distance restraint support depends on the rDock build. Use a build containing the NOE atom-name fix (commit `57b6db3` or equivalent). The Bioconda `24.04.204_legacy` release cannot match the generated ligand atom names correctly. See [installation](docs/INSTALLATION.md) and [distance restraint usage](docs/DISTANCE_RESTRAINT.md) for build requirements and usage.

```yaml
restraint_mode: distance
core_smarts: "[nH0;+0]"
distance_restraints:
  - ligand_atoms: [1]
    receptor_atoms: ["MET_318:N"]
    restraint_distance: 3.2
    cutoff_distance: 3.5
atoms: {}
```

```bash
run_tdock.py 'c1ccncc1' --core-annotation core_annotation_distance.yaml
```

Use one common SMARTS, with one or more independent restraints. `ligand_mode` and `receptor_mode` each default to `MIN`; `MAX` and `MEAN` (center of mass) are supported. The ligand group is reduced before the receptor group. Indices refer to the SMARTS order, not the ligand's SDF indices. The required `restraint_distance` is the rDock NOE penalty threshold. The optional `cutoff_distance` is a separate final-pose upper bound (must be at least `restraint_distance`); omit it or set it to null to disable that final cutoff. Older YAML files without `cutoff_distance` now use soft restraints only; specify the same value for both fields to retain the previous cutoff behavior. Distance-only mode uses free ligand sampling and ignores `--core-rmsd-cutoff`. The optional core annotation key `restraint_mode` selects `position`, `distance`, or `combined`. If omitted, the presence of `distance_restraints` selects distance-only mode; otherwise position-only is used. Distance mode ignores the reference PDB, `tether_coordinates`, `tether_atoms`, and the core RMSD cutoff; atom rules must use 1-based SMARTS indices. Position mode ignores distance restraints. Combined mode must be explicitly selected and requires both position and distance inputs with one shared SMARTS; the RMSD cutoff and all explicitly enabled distance cutoffs must pass. The same selection applies to both CLIs and the Python API. Final distances are evaluated after optional refinement using fixed receptor input coordinates. See the manual for limitations, temporary-file behavior, and output fields.

## Batch docking

```csv
Mol_ID,SMILES
M000001,CCOc1ccccc1
M000002,CCNc1ccccc1
```

```bash
run_tdock_batch.py molecules.csv mol_ref_core.pdb --num-workers 16
```

The CSV and reference PDB are required in reference mode. Direct position and distance-only modes omit the reference PDB and require the appropriate core annotation. By default the method settings are read from `tether_dock.yaml` in the current working directory; `--config` overrides this path. The same core SMARTS, annotation, RMSD cutoff, seed, and temporary-file options as the single runner are available. `--core-annotation core_annotation.yaml` is optional. `--core-eligible-atoms` uses the same 1-based input indices for every molecule, so use it only if that constraint is meaningful for the whole batch.

`--num-workers` defaults to 1 (serial); 0 selects the logical CPUs available to the process, using `process_cpu_count`, Linux CPU affinity, or `cpu_count` as available. The actual worker count is capped at the number of molecules. This is not a guarantee of scheduler CPU-quota detection; specify a worker count explicitly when needed.

Output defaults to `dock/` (override with `-o`). Existing directories are allowed. Use the same directory and molecule IDs, SMILES, configuration and output options to resume an interrupted batch.

- `results_mols.csv`: one row per input molecule, best result across all EZRS/CORE/CONF/poses; input order preserved. Best selection prefers RMSD PASS; otherwise a valid FAIL pose may be best. `Error` lists unique recorded failures, including partial failures when a valid best pose exists. Failed molecules have blank best scores rather than sentinel scores.
- For smina refinement only, ligand boron atom types are automatically represented as carbon in the temporary PDBQT. The original molecule, atom mapping, rDock input and final structures retain boron. Such scores are labeled `smina affinity (B->C)` and are approximate; this is not covalent docking support.
- Consolidated CSVs contain final docking results only. `Best_EZRS_SMILES` identifies the selected stereoisomer; per-molecule timing and intermediate refinement metadata remain in the Python API, not the CSVs.
- `results_poses.csv`: all pose results and failure records, grouped in input molecule order and retaining the engine's ranking within each molecule. `Mol_ID` is the original input ID; `EZRS`, `CORE`, `CONF`, `POSE` and `Rank` are separate columns. `Score_Source` distinguishes scoring engines. Failed records have blank final scores and RMSD.
- `structures/`: `Mol_ID_EZRSn_COREn.sdf` for rDock alone, `.pdb` for smina refinement. Structure files include docking scores and pose metadata.
- `scores/`: one `Mol_ID.txt` report per input molecule, using the single runner's reporting functions.
- `run.log`: arguments, configuration, environment, elapsed time, failure codes and completion status.

`--structure-write` and `--score-write` independently accept `none`, `best`, `best_per_ezrs_core`, `all` (both default to `all`). `--score-print` controls per-molecule reports to the console after batch completion (default `none`). Both CSV files are always saved, independently of these options. Invalid SMILES and normal engine failure results are recorded; unexpected uncaught worker exceptions abort the batch. IDs must be unique and safe as filename components (letters/digits, hyphen, underscore, dot; no leading/trailing underscore or dot). IDs are never silently renamed. Additional CSV columns are ignored.

### Batch restart

`--skip-existing` is enabled by default; `--no-skip-existing` forces recalculation of the input IDs. Each worker saves structures, score text, then the existing public result bundle as `out_dir/.cache/Mol_ID.pkl` (uncompressed, atomic replacement). A valid cache and all expected nonempty individual output files are required for reuse. No structure coordinates are duplicated in the cache. Normal docking failures are completed results; interrupted workers without a valid cache are recalculated. Existing outputs for recalculated IDs are replaced, while unrelated IDs are untouched. The CLI regenerates the two consolidated CSV files for the current input list, appends to `run.log`, and removes the completed input IDs' caches after successful output; an empty cache directory is removed. Caches for other IDs remain. A previously completed batch with no cache is not reusable merely from its PDB/SDF/TXT files.

Use identical inputs and settings when resuming; no SMILES or configuration hash comparison is performed. Do not run concurrent batches against the same output directory. Stop any surviving worker/external processes before restarting. Only use trusted cache files (Python pickle). File existence and nonzero length are checked, not full structure/score contents; atomic publication handles ordinary process interruption, not arbitrary disk damage or power loss. Use a fixed seed for reproducible newly computed poses; elapsed time of recalculated molecules may differ.

### Python API

```python
from rdkit import Chem
from tetherdockkit import load_tether_config
from tetherdockkit.tdock_batch import BatchDocking

ref = Chem.MolFromPDBFile('mol_ref_core.pdb', removeHs=True, proximityBonding=False)
docking = BatchDocking(ref, load_tether_config('tether_dock.yaml'), num_workers=16)
results = docking.run({'M000001': 'CCOc1ccccc1'}, out_dir='batch_001')
```

The ordered input dictionary is mapped to an ordered result dictionary. Each result uses the single-molecule engine result format with `elapsed_seconds` added; invalid SMILES use a compatible failure bundle. The API does not read/write CSV. Use distinct output directories for different calculation settings. `run(..., skip_existing=True)` enables restart; the default `keep_cache=False` removes completed caches once the complete result dictionary is assembled. If external output must be saved before cleanup, use `keep_cache=True` and then `from tetherdockkit.tdock_batch import clear_batch_cache; clear_batch_cache(out_dir, molecules)` only after successful saving. `run()` creates and cleans up its own processes and temporary subdirectory; the same object can run successive batches. `keep_tmp=True` preserves the per-batch temporary directory. Protect the application entry point with `if __name__ == '__main__':` when multiprocessing uses spawn. There is no internal batch splitting, mid-molecule resume, stop-file control, or distributed scheduling. The caller owns those policies. The full batch's results are collected in memory; choose a suitable batch size.

## License

TetherDockKit is released under the MIT License. See [LICENSE](LICENSE).

External software dependencies, including rDock, smina, and AutoDockTools, are distributed separately and remain subject to their respective licenses.
