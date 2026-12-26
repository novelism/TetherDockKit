# Distance restraints (NOE extension)

This guide describes the distance and combined modes of TetherDockKit. Read [installation requirements](INSTALLATION.md#2-rdock) before using these features and the [user manual](USER_MANUAL.md) for shared configuration, core rules and result interpretation.

## 1. When to use a distance restraint

A distance restraint requires one or more specified ligand atoms to remain near specified receptor atoms, without imposing a reference ligand's absolute coordinates. Use it when an interaction hypothesis is known but a fixed positional motif is not appropriate. This is an upper-bound geometric restraint, not a chemical hydrogen-bond detector. There is no lower-bound or angular restraint in this interface.

In distance-only mode the ligand can translate, rotate and change dihedrals in the rDock docking site. rDock NOE scoring penalizes distances exceeding their upper limits. In combined mode a positional tether is also active and the original receptor PRM ligand sampling settings remain in effect. Combined mode must be deliberately selected and is limited to one common SMARTS query. It does not support independent queries or a Cartesian product of independent motif matches.

## 2. Mode selection

Set `restraint_mode` in core annotation if desired:

```yaml
restraint_mode: distance
core_smarts: "[$([nH0;+0;D2]),$([O;H0;+0]=[#6])]"
distance_restraints:
  - ligand_atoms: [1]
    ligand_mode: MIN
    receptor_atoms: ["MET_318:N"]
    receptor_mode: MIN
    restraint_distance: 3.2
    cutoff_distance: 3.5
atoms: {}
```

This is the distance-only YAML from [the ABL1 examples](../example/ABL1/core_annotation_distance.yaml). The recursive SMARTS represents one outer query atom matching either an aromatic N acceptor or a carbonyl O. It is not necessary to match both groups simultaneously. Each distinct eligible mapping is considered separately. The 3.2 Å restraint and 3.5 Å final cutoff are illustrative ABL1 starting values, not validated universal hydrogen-bond distances.

If `restraint_mode` is omitted, the presence of `distance_restraints` selects distance-only by default, even if a reference PDB is supplied. It ignores positional reference inputs, direct coordinates, tether atom selection, and core RMSD cutoff. Explicit `position` ignores the distance list. Explicit `combined` requires a position reference or direct coordinates, as well as the distance list. All active information must be valid.

### Combined configuration

For example, to add a distance limit for the exocyclic N of the eight-atom motif while positionally tethering the ring, a reference-based configuration can be constructed as follows:

```yaml
restraint_mode: combined
core_smarts: "Nc1ncc(C=O)[s,o,c]1"
tether_atoms: [C1, N2, C2, C3, S1]
distance_restraints:
  - ligand_atoms: [1]
    receptor_atoms: ["MET_318:O"]
    restraint_distance: 3.2
    cutoff_distance: 3.5
atoms: {}
```

This illustrates syntax with `mol_ref_core8.pdb` from ABL1. The receptor atom name and example geometry match that target; this combined example has not been run as part of the example suite. It imposes a positional restriction on the five named ring atoms and a distance limit on the first SMARTS atom. One may instead provide direct `tether_coordinates` without a reference PDB and without a non-null `tether_atoms`. RMSD and all explicitly enabled distance cutoffs must then pass. Use combined restraints only when both restrictions describe the intended interaction geometry.

## 3. Endpoint definitions

| Field per restraint | Required/default | Meaning |
|---|---|---|
| `ligand_atoms` | Required | Unique nonempty list of positive 1-based SMARTS indices; selected ligand atoms must be heavy atoms |
| `receptor_atoms` | Required | Unique nonempty list of receptor MOL2 atom identifiers |
| `restraint_distance` | Required | Positive finite NOE penalty threshold in Å |
| `cutoff_distance` | Optional; null | Final-pose distance upper bound in Å, finite and at least `restraint_distance`; absent/null disables this cutoff |
| `ligand_mode` | MIN | MIN / MAX / MEAN for the ligand endpoint |
| `receptor_mode` | MIN | MIN / MAX / MEAN for the receptor endpoint |

Keys other than those listed are errors. A restraint list must be nonempty. `max_distance` is an obsolete key; use `restraint_distance`.

The receptor identifiers have form `RESNAME_residueNumber:atomName` (for example, `MET_318:N`) or `segment:RESNAME_residueNumber:atomName` to distinguish ambiguous names. The parser uses the actual receptor MOL2 residue and atom names and chain/segment information; PDB line numbering is not the source of these names. The short form must resolve to exactly one atom. A missing or ambiguous atom is an error. Duplicate names resolving to the same receptor atom are not permitted.

The ligand indices are the query atom positions, not the RDKit ligand's indices or SDF atom serials. A recursive query with one outer atom has one available query index, even if its internal recursive SMARTS contains several atoms. In combined mode, distance indices refer to the **full** SMARTS match even when positional tethering uses a subset. Additional `atoms` rules can restrict the chemical matching but, in distance-only mode, must be keyed by unquoted SMARTS indices.

## 4. Multiple atoms and group modes

One atom per endpoint gives the usual Euclidean heavy-atom separation. Multiple atoms in an endpoint use these reductions:

- **MIN:** use the closest member.
- **MAX:** use the farthest member.
- **MEAN:** replace the group by its mass-weighted center of mass using the atom masses and implicit/nonpolar hydrogen conventions used by rDock.

For two groups the ligand endpoint is reduced first, independently for each receptor member (or for the receptor center if receptor MEAN is used), and then the receptor reduction is applied. Thus MIN/MIN gives the smallest pairwise distance, MAX/MAX the largest, and MEAN/MEAN the distance between the centers. Mixed MIN/MAX is not symmetric under swapping endpoints. MEAN is a distance involving a center of mass, not the arithmetic mean of all pairwise distances. The group reductions are distinct from multiple independent entries in `distance_restraints`: each entry must be satisfied separately.

For example, matching alternative receptor contact atoms can use one MIN group. Requiring two independent contacts should instead use two restraint entries. Specify the chemistry deliberately; proximity alone does not establish a favorable interaction.

## 5. rDock setup, NOE penalties and final results

A build including the NOE atom-name fix is necessary. The known Bioconda legacy build cannot match TDock's generated ligand names correctly. Configure the target PRM to read one receptor MOL2 and supply its original cavity `.as`. Do not add your own NMR section or `RbtNmrSF` entry to the receptor PRM; TDock generates the NOE-enabled version for each CORE automatically.

The method configuration contains:

```yaml
rdock:
  noe_weight: 5.0
  noe_quadratic: true
```

The positive weight controls the NOE penalty, with quadratic or linear distance violation behavior selected by the boolean. The required `restraint_distance` is only the rDock NOE threshold. The optional `cutoff_distance` is a separate final-pose cutoff; it does not enter the NOE input or penalty. A value of 3.2 Å for the restraint and 3.5 Å for the cutoff permits a softly penalized region between them. Old YAML files without `cutoff_distance` no longer apply a final distance cutoff; to preserve the old behavior, explicitly set it equal to `restraint_distance`. In distance mode TDock sets translation, rotation and dihedral sampling to FREE in the temporary PRM. Combined mode retains the user's position-related settings. The original receptor PRM and cavity are not modified. Temporary NOE/PRM files and a cavity symlink are generated for each CORE and shared by its CONF states, then removed unless `keep_tmp` is enabled. Avoid whitespace in NOE temporary paths, and use a target working directory consistent with external engine relative paths.

TDock checks rDock's NOE trace for the registered atom groups and limits. Successful engine exit alone is not considered sufficient proof that a restraint was registered. Errors can appear when a legacy executable is used, when atom names cannot be matched, or when the original target PRM already contains NMR scoring.

smina refinement does not directly apply these generated rDock NOE penalties. TDock evaluates the final pose after optional refinement using the receptor MOL2 input coordinates and the reconstructed ligand coordinates. For rDock-only, the final rDock pose is evaluated. Every distance with an explicitly enabled cutoff must be at or below that cutoff; other distances are still measured but not filtered. A successful FAIL can still be the fallback best score if no PASS exists. In distance-only output there is no meaningful core RMSD; if no distance cutoffs are enabled, all successful poses pass and rank by score. In combined mode the RMSD cutoff and every enabled distance cutoff must pass. Results may contain:

- `restraint_distances`: values in the YAML order.
- `distance_cutoff_passed`: all enabled distance cutoffs pass; None when none is enabled.
- `rmsd_cutoff_passed`: applicable positional status, otherwise None.
- `cutoff_passed`: logical AND of the applicable conditions (True for a successful pose if no cutoffs apply).

Batch output has `Distances` as a JSON list within each CSV row. Read the actual cutoff flag and score source, not only the best score. The console and structure metadata also report applicable restraints.

## 6. Scope and limitations

The receptor distance reference is the fixed input MOL2, not flexible receptor atom coordinates from a final optimized receptor. Use receptor and ligand structures with consistent protonation, connectivity and atom typing. Receptor movement may change real interaction geometry; TDock's final evaluation does not reconstruct a moved receptor. The implemented heavy-atom/mass conventions are designed for rDock's standard implicit hydrogen treatment. Independent SMARTS combinations, arbitrary distance windows, angular/ring-vector constraints and covalent docking are outside this interface.

The supplied examples show functional usage. Choose scientifically justified restraint distances and validate them using the original receptor–ligand complex coordinates, preferably across relevant structures; a single aligned reference can be misleading. Neither a PASS flag nor a favorable docking score demonstrates binding by itself.
