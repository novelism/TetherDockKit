# TetherDockKit (TDock)

TetherDockKit is an automated tethered molecular docking toolkit for virtual screening and de novo molecular design.

It supports E/Z and R/S stereoisomer enumeration, ring conformational sampling, multiple core matching, core annotations, partial tethering, rDock docking, and optional smina refinement. Both single-molecule and parallel batch docking are supported through command-line interfaces and a Python API.

## Installation

```bash
conda env create -f environment.yml
conda activate tetherdockkit
pip install .
```

The provided Conda environment specifies the dependency versions for installation; minimum supported dependency versions have not been established. It installs rDock and AutoDockTools separately from the TetherDockKit Python package. If using smina refinement, download the upstream Linux static binary (not bundled):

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

## Batch docking

```csv
Mol_ID,SMILES
M000001,CCOc1ccccc1
M000002,CCNc1ccccc1
```

```bash
run_tdock_batch.py molecules.csv mol_ref_core.pdb --num-workers 16
```

The only required arguments are the CSV and reference PDB. By default the method settings are read from `tether_dock.yaml` in the current working directory; `--config` overrides this path. The same core SMARTS, annotation, RMSD cutoff, seed, and temporary-file options as the single runner are available. `--core-annotation core_annotation.yaml` is optional. `--core-eligible-atoms` uses the same 1-based input indices for every molecule, so use it only if that constraint is meaningful for the whole batch.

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
