# TetherDockKit (TDock)

TetherDockKit is an automated tethered molecular docking toolkit for virtual screening and de novo molecular design.

It supports E/Z and R/S stereoisomer enumeration, ring conformational sampling, multiple core matching, core annotations, partial tethering, direct position tethering, NOE distance restraints (development extension), rDock docking, and optional smina refinement. Both single-molecule and parallel batch docking are supported through command-line interfaces and a Python API.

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

```python
import tetherdockkit as tdock
```

Public functions: `load_tether_config`, `tether_dock`, `select_score_results`. The single-molecule API accepts RDKit Mol objects. Caller programs can manage their own multiprocessing.

## Direct position tethering (development extension)

A reference ligand PDB is not required when the core annotation supplies direct XYZ coordinates. Use coordinates in the receptor coordinate frame, in Angstrom. For example:

```yaml
core_smarts: "[c]C(=O)"
tether_coordinates:
  3: [45.081, 81.680, 37.982]
atoms: {}
```

```bash
run_tdock.py 'CC(=O)c1ccccc1' --core-annotation direct.yaml
run_tdock_batch.py molecules.csv --core-annotation direct.yaml --num-workers 4
```

In the Python API pass `m_ref_dock=None` to `tether_dock` or `BatchDocking`, with `core_annotation` as a YAML path or dictionary. In direct mode, `tether_coordinates` and `atoms` use unquoted integer keys (1-based SMARTS atom order). The complete SMARTS is matched; only the atoms with supplied coordinates are aligned and tethered, and only these atoms enter final core RMSD. Existing annotation and core eligibility still apply to the full match. A single tether atom has RMSD equal to its distance from the target point. Multiple atoms use the existing RMSD, not a maximum per-atom distance. Do not specify a reference PDB or non-null `tether_atoms` in direct mode. In reference mode, integer indices may also be used alongside existing PDB names (and legacy `index_N` annotation keys).

The rDock receptor `.prm` controls translation and rotation independently; TDock does not change those parameters. For one tether atom, consider `ROT_MODE FREE`; a single-atom position tether has been run successfully by the developer, but its sampling efficiency may be poor; two-atom behavior has not been verified. The final `--core-rmsd-cutoff` is independent of rDock motion settings and is applied after optional refinement. The direct-position extension passed simulated-engine regression tests; a developer-side rDock test confirmed single-atom tethering.

## Distance restraints (development extension)

Requires an rDock build containing commit `57b6db3` (2024-09-05, removal of `std::ends`). The Bioconda `24.04.204_legacy` release cannot match the generated ligand atom names correctly. The developer verified NOE registration and single-atom scoring using a locally compiled main-branch build reporting `v26.12-alpha`. See [installation](docs/INSTALLATION.md) and [distance restraint usage](docs/DISTANCE_RESTRAINT.md). The TDock integration has passed simulated-engine tests, not real-engine end-to-end validation.

```yaml
core_smarts: "[nH0;+0]"
distance_restraints:
  - ligand_atoms: [1]
    receptor_atoms: ["MET_318:N"]
    restraint_distance: 3.5
atoms: {}
```

```bash
run_tdock.py 'c1ccncc1' --core-annotation core_annotation_distance.yaml
```

Use one common SMARTS, with one or more independent restraints. `ligand_mode` and `receptor_mode` each default to `MIN`; `MAX` and `MEAN` (center of mass) are supported. The ligand group is reduced before the receptor group. Indices refer to the SMARTS order, not the ligand's SDF indices. The same `restraint_distance` is the rDock penalty threshold and final TDock distance cutoff. Distance-only mode uses free ligand sampling and ignores `--core-rmsd-cutoff`. Position + distance mode requires both cutoffs. Final distances are evaluated after optional refinement using fixed receptor input coordinates. See the manual for limitations, temporary-file behavior, and output fields.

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

Output defaults to `dock/` (override with `-o`). The directory must be new or empty.

- `results_mols.csv`: one row per input molecule, best result across all EZRS/CORE/CONF/poses; input order preserved. Best selection prefers RMSD PASS; otherwise a valid FAIL pose may be best. `Error` lists unique recorded failures, including partial failures when a valid best pose exists. Failed molecules have blank best scores rather than sentinel scores.
- `results_poses.csv`: all pose results and failure records, grouped in input molecule order and retaining the engine's ranking within each molecule. `Mol_ID` is the original input ID; `EZRS`, `CORE`, `CONF`, `POSE` and `Rank` are separate columns. `Score_Source` distinguishes scoring engines. Failed records have blank final scores and RMSD.
- `structures/`: `Mol_ID_EZRSn_COREn.sdf` for rDock alone, `.pdb` for smina refinement. Structure files include docking scores and pose metadata.
- `scores/`: one `Mol_ID.txt` report per input molecule, using the single runner's reporting functions.
- `run.log`: arguments, configuration, available input/executable hashes, environment, elapsed time, failure codes and completion status.

`--structure-write` and `--score-write` independently accept `none`, `best`, `best_per_ezrs_core`, `all` (both default to `all`). `--score-print` controls per-molecule reports to the console after batch completion (default `none`). Both CSV files are always saved, independently of these options. Invalid SMILES and normal engine failure results are recorded; unexpected uncaught worker exceptions abort the batch. IDs must be unique and safe as filename components (letters/digits, hyphen, underscore, dot; no leading/trailing underscore or dot). IDs are never silently renamed. Additional CSV columns are ignored.

### Python API

```python
from rdkit import Chem
from tetherdockkit import load_tether_config
from tetherdockkit.tdock_batch import BatchDocking

ref = Chem.MolFromPDBFile('mol_ref_core.pdb', removeHs=True, proximityBonding=False)
docking = BatchDocking(ref, load_tether_config('tether_dock.yaml'), num_workers=16)
results = docking.run({'M000001': 'CCOc1ccccc1'}, out_dir='batch_001')
```

The ordered input dictionary is mapped to an ordered result dictionary. Each result uses the single-molecule engine result format with `elapsed_seconds` added; invalid SMILES use a compatible failure bundle. The API does not read/write CSV. Use separate output directories for separate batches, or disable individual outputs if not needed. `run()` creates and cleans up its own processes and temporary subdirectory; the same object can run successive batches. `keep_tmp=True` preserves the per-batch temporary directory. Protect the application entry point with `if __name__ == '__main__':` when multiprocessing uses spawn. There is no internal batch splitting, stop/restart, or distributed scheduling. The caller owns those policies. The full batch's results are collected in memory; choose a suitable batch size.

## License

TetherDockKit is released under the MIT License. See [LICENSE](LICENSE).

External software dependencies, including rDock, smina, and AutoDockTools, are distributed separately and remain subject to their respective licenses.
