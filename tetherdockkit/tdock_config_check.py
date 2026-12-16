"""Startup checks for tether docking configuration and directly specified inputs."""
import math
import os
import shutil
from pathlib import Path


def check_file(value, name):
    if not Path(value).is_file() or not os.access(value, os.R_OK):
        raise ValueError(f"{name}: file not found or unreadable: {value}")


def check_executable(value, name):
    if shutil.which(value) is None:
        raise ValueError(f"{name}: executable not found or not executable: {value}")


def check_tdock_values(config):
    method = str(config["refinement"]["method"]).lower()
    if method not in {"none", "smina"}:
        raise ValueError("refinement.method must be 'none' or 'smina'")
    config["refinement"]["method"] = method

    descriptor = str(config["conformation"]["descriptor"]).lower()
    if descriptor not in {"plane", "torsion"}:
        raise ValueError("conformation.descriptor must be 'plane' or 'torsion'")
    config["conformation"]["descriptor"] = descriptor

    selection = str(config["conformation"]["selection"]).lower()
    if selection not in {"diversity", "uff"}:
        raise ValueError("conformation.selection must be 'diversity' or 'uff'")
    config["conformation"]["selection"] = selection

    runs = config["rdock"].get("runs_by_conformer", {})
    if not runs:
        raise ValueError("rdock.runs_by_conformer must not be empty")

    normalized = {}
    for key, value in runs.items():
        key_i = int(key)
        value_i = int(value)
        if key_i < 1 or value_i < 1:
            raise ValueError("rdock.runs_by_conformer keys/values must be >= 1")
        normalized[key_i] = value_i
    config["rdock"]["runs_by_conformer"] = dict(sorted(normalized.items()))

    if int(config["conformation"]["max_states"]) < 1:
        raise ValueError("conformation.max_states must be >= 1")
    if int(config["conformation"]["num_samples"]) < 1:
        raise ValueError("conformation.num_samples must be >= 1")

    timeout = config["conformation"]["conf_generation_timeout"]
    if type(timeout) is not int or timeout < 0:
        raise ValueError("conformation.conf_generation_timeout must be a nonnegative integer")

    weight = config["rdock"]["noe_weight"]
    if type(weight) not in (int, float) or not math.isfinite(weight) or weight <= 0:
        raise ValueError("rdock.noe_weight must be positive and finite")
    if type(config["rdock"]["noe_quadratic"]) is not bool:
        raise ValueError("rdock.noe_quadratic must be boolean")
    return config


def check_tdock_config(config):
    rdock = config['rdock']
    check_executable(rdock['run'], 'rdock.run')
    for key in ('prm', 'receptor_prm'):
        check_file(rdock[key], 'rdock.' + key)
    if config['refinement']['method'] == 'smina':
        check_executable(config['refinement']['smina_run'], 'refinement.smina_run')
        check_file(config['refinement']['smina_config_file'], 'refinement.smina_config_file')
        check_executable(config['ligand']['prepare_run'], 'ligand.prepare_run')


def check_docking_options(structure_write, core_rmsd_cutoff):
    cutoff = float(core_rmsd_cutoff)
    if not math.isfinite(cutoff) or cutoff < 0:
        raise ValueError('core_rmsd_cutoff must be finite and >= 0')
    if structure_write not in {'none', 'best', 'best_per_ezrs_core', 'all'}:
        raise ValueError('structure_write must be none / best / best_per_ezrs_core / all')
    return cutoff


def check_reference_core(m_ref_dock, core_smarts=None, core_annotation=None):
    from rdkit import Chem
    from .tdock_annotation import (load_core_annotation, resolve_core_smarts,
        resolve_atom_constraints, resolve_tether_atoms, _validate_annotation)
    annotation = (load_core_annotation(core_annotation) if isinstance(core_annotation, (str, os.PathLike))
                  else core_annotation)
    if annotation is not None:
        _validate_annotation(annotation)
    core_smarts = resolve_core_smarts(core_smarts, annotation)
    core_query = Chem.MolFromSmarts(core_smarts) if core_smarts is not None else None
    if core_smarts is not None and core_query is None:
        raise ValueError(f"invalid core SMARTS: {core_smarts!r}")
    coordinates = annotation.get("tether_coordinates") if annotation else None
    distance = annotation.get("distance_restraints") if annotation else None
    if distance is not None:
        from .tdock_distance import validate_distance_restraints
        if core_query is None or not core_query.GetNumAtoms():
            raise ValueError("distance_restraints requires core SMARTS")
        validate_distance_restraints(distance, core_query.GetNumAtoms())
    if distance is not None and m_ref_dock is None and coordinates is None:
        if annotation.get("tether_atoms") is not None:
            raise ValueError("tether_atoms requires position tethering")
        if any(type(k) is not int for k in annotation.get("atoms", {})):
            raise ValueError("distance-only annotation requires integer SMARTS indices")
        return None, core_query, resolve_atom_constraints(core_query, annotation), None
    if coordinates is not None:
        if m_ref_dock is not None:
            raise ValueError("reference PDB and tether_coordinates cannot both be specified")
        if core_query is None or not core_query.GetNumAtoms():
            raise ValueError("tether_coordinates requires nonempty core SMARTS")
        size = core_query.GetNumAtoms()
        if any(idx > size for idx in coordinates):
            raise ValueError("tether_coordinates SMARTS atom index out of range")
        ref = Chem.RWMol()
        for _ in range(size):
            ref.AddAtom(Chem.Atom(0))
        ref = ref.GetMol()
        conf = Chem.Conformer(size)
        for idx, xyz in coordinates.items():
            conf.SetAtomPosition(idx - 1, tuple(float(v) for v in xyz))
        ref.AddConformer(conf)
        constraints = resolve_atom_constraints(ref, annotation)
        return ref, core_query, constraints, {idx - 1 for idx in coordinates}
    if m_ref_dock is None:
        raise ValueError("reference PDB or tether_coordinates is required")
    # Recover perceivable PDB stereo without overwriting existing tags.
    m_ref_dock = Chem.Mol(m_ref_dock)
    if m_ref_dock.GetNumConformers() and m_ref_dock.GetConformer().Is3D():
        Chem.AssignStereochemistryFrom3D(m_ref_dock, replaceExistingTags=False)
    core_constraints = resolve_atom_constraints(m_ref_dock, annotation)
    tether_ref_atoms = resolve_tether_atoms(m_ref_dock, annotation)
    # Validate the reference query once; ligand non-matches remain ordinary failures.
    if core_query is not None:
        ref_matches = m_ref_dock.GetSubstructMatches(core_query, uniquify=False, useChirality=True)
        if not ref_matches:
            raise ValueError("core SMARTS does not match reference core PDB")
        if core_constraints and any(
            not set(core_constraints).issubset(set(ref_match))
            for ref_match in ref_matches
        ):
            raise ValueError(
                "annotated reference atom is not covered by every core SMARTS reference match"
            )

        if tether_ref_atoms is not None and any(
            not tether_ref_atoms.issubset(ref_match) for ref_match in ref_matches
        ):
            raise ValueError("tether atom is not covered by every core SMARTS reference match")

    return m_ref_dock, core_query, core_constraints, tether_ref_atoms
