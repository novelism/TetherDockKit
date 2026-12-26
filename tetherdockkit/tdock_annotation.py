"""Optional constraints on ligand atoms corresponding to named reference PDB atoms.

External means outside the *current ligand SMARTS match*, not outside the
reference PDB or a ring. Hydrogen atoms are excluded from external checks.
"""

from pathlib import Path
import os
import math
import yaml
from rdkit import Chem

_RULES = frozenset({
    "min_external_heavy_atoms", "max_external_heavy_atoms", "allowed_elements", "allowed_external_elements"
})


def _validate_atom_rules(name, opts):
    if not isinstance(opts, dict) or not opts:
        raise ValueError("atom %s must define at least one annotation rule" % name)
    unknown = set(opts) - _RULES
    if unknown:
        raise ValueError("unknown annotation rules for %s: %s" % (name, sorted(unknown)))
    for key in ("min_external_heavy_atoms", "max_external_heavy_atoms"):
        if key in opts and (type(opts[key]) is not int or opts[key] < 0):
            raise ValueError("%s for %s must be a nonnegative integer" % (key, name))
    minimum = opts.get("min_external_heavy_atoms", 0)
    maximum = opts.get("max_external_heavy_atoms")
    if maximum is not None and minimum > maximum:
        raise ValueError("min_external_heavy_atoms exceeds max_external_heavy_atoms for %s" % name)
    for key in ("allowed_elements", "allowed_external_elements"):
        if key not in opts:
            continue
        elements = opts[key]
        if not isinstance(elements, list) or not elements:
            raise ValueError("%s for %s must be a nonempty list" % (key, name))
        table = Chem.GetPeriodicTable()
        valid_elements = {table.GetElementSymbol(i) for i in range(2, 119)}
        for element in elements:
            if not isinstance(element, str) or element not in valid_elements:
                raise ValueError("invalid heavy element for %s: %r" % (name, element))
        if len(set(elements)) != len(elements):
            raise ValueError("duplicate %s for %s" % (key, name))


def _valid_atom_identifier(name):
    return (type(name) is int and name > 0) or (isinstance(name, str) and bool(name.strip()))


def _validate_annotation_keys(obj):
    if not isinstance(obj, dict):
        raise ValueError("core annotation must be a YAML mapping")
    unknown = set(obj) - {"core_smarts", "atoms", "tether_atoms", "tether_coordinates", "distance_restraints", "restraint_mode"}
    if unknown:
        raise ValueError("unknown core annotation keys: %s" % sorted(unknown))
    mode = obj.get("restraint_mode")
    if "restraint_mode" in obj and (not isinstance(mode, str) or mode not in ("position", "distance", "combined")):
        raise ValueError("restraint_mode must be position / distance / combined")


def _validate_annotation(obj):
    _validate_annotation_keys(obj)
    smarts = obj.get("core_smarts")
    if smarts is not None and (not isinstance(smarts, str) or not smarts.strip()):
        raise ValueError("core annotation core_smarts must be a nonempty string")
    if "distance_restraints" in obj:
        from .tdock_distance import validate_distance_restraints
        validate_distance_restraints(obj["distance_restraints"])
    coordinates = obj.get("tether_coordinates")
    if coordinates is not None:
        if not isinstance(coordinates, dict) or not coordinates:
            raise ValueError("tether_coordinates must be a nonempty mapping")
        for idx, xyz in coordinates.items():
            if type(idx) is not int or idx < 1:
                raise ValueError("tether_coordinates keys must be positive 1-based SMARTS indices")
            if (not isinstance(xyz, (list, tuple)) or len(xyz) != 3 or
                    any(type(v) not in (int, float) or not math.isfinite(v) for v in xyz)):
                raise ValueError("tether_coordinates values must contain three finite numbers")
        if obj.get("tether_atoms") is not None:
            raise ValueError("tether_coordinates and tether_atoms cannot both be specified")
    tether_atoms = obj.get("tether_atoms")
    if tether_atoms is not None:
        if (not isinstance(tether_atoms, list) or not tether_atoms
                or any(not _valid_atom_identifier(name) for name in tether_atoms)):
            raise ValueError("tether_atoms must be a nonempty list of reference atom names or positive integer indices")
        if len(set(tether_atoms)) != len(tether_atoms):
            raise ValueError("duplicate atom name in tether_atoms")
    atoms = obj.get("atoms", {})
    if not isinstance(atoms, dict):
        raise ValueError("core annotation atoms must be a mapping")
    for name, opts in atoms.items():
        if not _valid_atom_identifier(name) or (coordinates is not None and type(name) is not int):
            raise ValueError("annotation atom identifier must be a name or positive integer (integer only in direct mode)")
        _validate_atom_rules(name, opts)
    return obj


def _effective_annotation(annotation):
    if annotation is None:
        return None, "position"
    _validate_annotation_keys(annotation)
    mode = annotation.get("restraint_mode", "distance" if "distance_restraints" in annotation else "position")
    effective = dict(annotation)
    if mode == "distance":
        effective.pop("tether_coordinates", None)
        effective.pop("tether_atoms", None)
    elif mode == "position":
        effective.pop("distance_restraints", None)
    if mode in ("distance", "combined") and "distance_restraints" not in effective:
        raise ValueError("restraint_mode %s requires distance_restraints" % mode)
    return _validate_annotation(effective), mode


def resolve_restraints(reference, annotation):
    """Select the effective restraints before loading/validating the reference."""
    if isinstance(annotation, (str, os.PathLike)):
        annotation = load_core_annotation(annotation)
    annotation, mode = _effective_annotation(annotation)
    if mode == "distance":
        reference = None
    elif mode == "combined" and reference is None and annotation.get("tether_coordinates") is None:
        raise ValueError("restraint_mode combined requires reference PDB or tether_coordinates")
    return reference, annotation, mode


def load_core_annotation(path):
    """Load and validate the effective core annotation."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError("core annotation file not found: %s" % path)
    try:
        with path.open(encoding="utf-8") as stream:
            obj = yaml.safe_load(stream)
    except yaml.YAMLError as exc:
        raise ValueError("invalid core annotation YAML: %s" % exc) from exc
    _validate_annotation_keys(obj)
    return _effective_annotation(obj)[0]


def resolve_core_smarts(cli_smarts, annotation):
    config_smarts = annotation.get("core_smarts") if annotation else None
    if cli_smarts is not None and config_smarts is not None and cli_smarts != config_smarts:
        raise ValueError("Conflicting core SMARTS definitions: CLI (--core-smarts)=%r, YAML (core_smarts)=%r" % (cli_smarts, config_smarts))
    result = cli_smarts if cli_smarts is not None else config_smarts
    if annotation and annotation.get("atoms") and result is None:
        raise ValueError("core annotation atoms requires core SMARTS (--core-smarts or YAML core_smarts)")
    return result


def _reference_atom_names(ref_mol):
    names = {}
    for atom in ref_mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        idx = atom.GetIdx()
        info = atom.GetPDBResidueInfo()
        name = info.GetName().strip() if info is not None else ""
        if name:
            names.setdefault(name, []).append(idx)
    return names


def _resolve_atom_name(names, name):
    matches = names.get(name, [])
    if not matches:
        raise ValueError("reference heavy atom name not found: %s" % name)
    if len(matches) != 1:
        raise ValueError("reference heavy atom name is ambiguous: %s" % name)
    return matches[0]


def resolve_tether_atoms(ref_mol, annotation):
    """Resolve optional reference PDB atom names or integers to 0-based indices."""
    if annotation is None:
        return None
    _validate_annotation(annotation)
    if annotation.get("tether_atoms") is None:
        return None
    names = _reference_atom_names(ref_mol)
    resolved = []
    for name in annotation["tether_atoms"]:
        # Keep legacy PDB names; integer keys use RDKit reference order.
        if type(name) is int:
            idx = name - 1
            if idx >= ref_mol.GetNumAtoms() or ref_mol.GetAtomWithIdx(idx).GetAtomicNum() == 1:
                raise ValueError("invalid tether heavy atom index: %s" % name)
        else:
            idx = _resolve_atom_name(names, name)
        resolved.append(idx)
    if len(set(resolved)) != len(resolved):
        raise ValueError("same tether atom specified more than once")
    return set(resolved)


def resolve_atom_constraints(ref_mol, annotation):
    """Translate atom names, integers or index_N identifiers to 0-based indices."""
    if not annotation or not annotation.get("atoms"):
        return {}
    _validate_annotation(annotation)
    names = _reference_atom_names(ref_mol)
    resolved = {}
    for key, options in annotation["atoms"].items():
        if type(key) is int or key.startswith("index_"):
            suffix = str(key) if type(key) is int else key[len("index_"):]
            if not suffix.isdecimal() or int(suffix) <= 0:
                raise ValueError("invalid atom index identifier: %s" % key)
            idx = int(suffix) - 1
            if idx >= ref_mol.GetNumAtoms():
                raise ValueError("atom index out of range: %s" % key)
            if ref_mol.GetAtomWithIdx(idx).GetAtomicNum() == 1:
                raise ValueError("annotation may only target heavy atoms: %s" % key)
        else:
            matches = names.get(key, [])
            if not matches:
                raise ValueError("reference atom name not found: %s" % key)
            if len(matches) != 1:
                raise ValueError("reference heavy atom name is ambiguous: %s; use index_N" % key)
            idx = matches[0]
        if idx in resolved:
            raise ValueError("same reference atom specified more than once: %s" % key)
        resolved[idx] = dict(options)
    return resolved


def external_heavy_atom_count(mol, ligand_atom_idx, core_indices):
    """Count distinct non-match heavy atoms reached from one atom without crossing match."""
    core = set(core_indices)
    visited = set()
    stack = [neighbor.GetIdx() for neighbor in mol.GetAtomWithIdx(ligand_atom_idx).GetNeighbors()
             if neighbor.GetIdx() not in core and neighbor.GetAtomicNum() > 1]
    while stack:
        idx = stack.pop()
        if idx in visited or idx in core:
            continue
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetAtomicNum() == 1:
            continue
        visited.add(idx)
        stack.extend(n.GetIdx() for n in atom.GetNeighbors()
                     if n.GetIdx() not in visited and n.GetIdx() not in core
                     and n.GetAtomicNum() > 1)
    return len(visited)


def _passes_rules(mol, atom_idx, core_indices, rules):
    if "allowed_elements" in rules:
        if mol.GetAtomWithIdx(atom_idx).GetSymbol() not in rules["allowed_elements"]:
            return False
    if "min_external_heavy_atoms" in rules or "max_external_heavy_atoms" in rules:
        count = external_heavy_atom_count(mol, atom_idx, core_indices)
        if count < rules.get("min_external_heavy_atoms", 0):
            return False
        if count > rules.get("max_external_heavy_atoms", float("inf")):
            return False
    if "allowed_external_elements" in rules:
        allowed = set(rules["allowed_external_elements"])
        core = set(core_indices)
        for neighbor in mol.GetAtomWithIdx(atom_idx).GetNeighbors():
            if neighbor.GetAtomicNum() > 1 and neighbor.GetIdx() not in core:
                if neighbor.GetSymbol() not in allowed:
                    return False
    return True


def filter_core_mappings(mol, mappings, constraints):
    """Discard only those individual SMARTS mappings violating a reference-atom rule.

    Reindexing CORE numbers is handled by the docking engine after this filter.
    """
    if not constraints:
        return list(mappings)
    accepted = []
    for ligand_indices, reference_indices in mappings:
        correspondence = dict(zip(reference_indices, ligand_indices))
        if any(ref_idx not in correspondence or
               not _passes_rules(mol, correspondence[ref_idx], ligand_indices, rules)
               for ref_idx, rules in constraints.items()):
            continue
        accepted.append((ligand_indices, reference_indices))
    return accepted
