# Installation and target preparation

See [user manual](USER_MANUAL.md) for all TDock settings and [ABL1 examples](../example/ABL1/README.md) for runnable examples.

## 1. Python toolkit

From the TetherDockKit repository:

```bash
conda env create -f environment.yml
conda activate tetherdockkit
python -m pip install .
```

The supplied environment requests Python 3.12 and RDKit 2026.9.1, plus NumPy, SciPy, PyYAML and AutoDockTools_py3. These are the environment settings, not validated minimum dependency versions. AutoDockTools is installed separately by the environment's pip section, from the upstream Git repository. The docking executables are not bundled.

Verify the active environment:

```bash
python -c "import tetherdockkit, rdkit; print(tetherdockkit.__version__, rdkit.__version__)"
prepare_core.py -h
run_tdock.py -h
run_tdock_batch.py -h
```

If a Python version was changed in an existing environment, verify that the command-line entry points still use its current interpreter, including `prepare_ligand4`. A missing AutoDockTools import requires installing the package into that same interpreter/environment, not editing the ligand or its coordinates.

## 2. rDock

Choose an engine build appropriate to the restraints.

| Build | Position | Distance or combined |
|---|---|---|
| Bioconda 24.04.204_legacy | Supported option | Known NOE ligand atom-name mismatch; do not use |
| Build including NOE atom-name fix | Supported | Required; verify on the distance example |

The position-only shortcut is:

```bash
conda install -c conda-forge -c bioconda rdock=24.04.204_legacy
```

For distance restraints, the TetherDockKit compatibility requirement is the NOE atom-name fix [57b6db3](https://github.com/CBDD/rDock/commit/57b6db3e613530d96d2a7af761b84969933d0e89) or an equivalent correction. A version string alone is insufficient: make sure the installed executable contains the fix, and check registration in an actual distance run.

### Source build

Use the [CBDD/rDock upstream repository](https://github.com/CBDD/rDock) and follow its build instructions for the selected revision. The current upstream Makefile-based guide describes a C++ compiler, make, Git and popt development headers (on Debian/Ubuntu, `libpopt-dev`). A typical newer Makefile-based build is:

```bash
git clone https://github.com/CBDD/rDock.git
cd rDock
# Choose a release or revision verified to contain the NOE atom-name fix.
make -j4
make test
PREFIX="$HOME/.local" make install
```

For this installation layout, if the paths match the built files, configure the runtime environment:

```bash
export PATH="$HOME/.local/bin:$PATH"
export LD_LIBRARY_PATH="$HOME/.local/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export RBT_ROOT="$HOME/.local/rDock"
```

Installation layouts and compiler requirements vary by revision. Consult the selected source tree and its [build guide](https://github.com/CBDD/rDock/blob/main/README.md) before changing compiler flags or patching errors; legacy tmake instructions are a different build procedure. Check that `rbdock` and `rbcavity` are discoverable and that the engine can find its libraries and data. If multiple builds are installed, explicitly set `rdock.run` to the intended executable. The commands above describe upstream installation; they are not a fresh build certification by TDock.

## 3. Optional smina refinement

The default method is `smina`; set `refinement.method: none` for rDock-only calculations. When refinement is off, neither smina nor ligand PDBQT preparation is required for docking.

For Linux with a compatible CPU/platform, the README uses the upstream static binary:

```bash
wget https://downloads.sourceforge.net/project/smina/smina.static -O "$CONDA_PREFIX/bin/smina.static"
chmod +x "$CONDA_PREFIX/bin/smina.static"
smina.static --version
```

Source and releases: [smina](https://sourceforge.net/projects/smina/files/). Choose a build appropriate to your system and confirm working executable paths and versions. Use `refinement.smina_run` and `ligand.prepare_run` for other explicit paths. The smina configuration file requires the target receptor in the correct coordinate frame.

## 4. Target-specific files

The ready-to-run example supplies receptor and cavity files. For a new target, use your own receptor preparation and cavity mapping workflow. Copy only the needed settings from [configs](../configs/), then create target-specific inputs. For example:

```text
target/
  tether_dock.yaml
  dock_tether.prm
  dock_tether_full.prm    # alternative extended search
  receptor.prm
  receptor.as            # rDock cavity for receptor.prm
  receptor.mol2          # receptor coordinates for rDock
  receptor.pdbqt         # for smina, if enabled
  config.txt             # smina configuration, if enabled
  mol_ref_core.pdb       # for reference-position mode
  core_annotation.yaml   # direct positions, distance restraints or optional rules
  molecules.csv          # batch input, if used
```

These are illustrative names. The receptor PRM identifies the receptor, cavity mapping method and ligand sampling modes. Generate its matching `.as` using rDock's cavity mapper and check the site geometry before docking. See the [rDock documentation](https://rdock.github.io/documentation/) and the supplied example receptor PRM. The smina grid should cover the intended ligand binding region. Protein protonation, alternate conformations, missing atoms/cofactors, waters and ligand protonation must be decided as part of your target preparation; TDock does not perform this process automatically.

The receptor coordinate systems used by rDock and smina, and the positional reference coordinates, must be consistent. Run from the target directory to avoid problems with paths inside the external programs' configuration files. Explicit paths in the TDock method YAML are relative to that YAML, whereas the external tools interpret their own file paths. For distance or combined runs, the receptor must be a single MOL2 file and the original receptor PRM must not already contain NMR scoring. See [Distance restraints](DISTANCE_RESTRAINT.md).

## 5. Installation verification

1. Activate the intended environment and run the TDock CLI help commands.
2. Set the actual rDock/smina executable paths in the ABL1 example method YAML as necessary.
3. Run the reference-position example. Check successful poses, score source and final structures.
4. If distance restraints are required, run the distance-only example with a compatible rDock build. Check successful NOE registration and reported distances. An engine banner alone does not validate this feature.
5. Run the small batch example to verify independent workers, CSV output and mode reporting.

External programs retain their own licenses. Keep engine versions and target preparation settings with any reproducible calculation.
