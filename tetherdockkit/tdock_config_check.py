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
        resolve_atom_constraints, resolve_tether_atoms)
    # PDB import may leave double-bond stereo unspecified even with 3D
    # coordinates. Recover perceivable stereo without overwriting existing tags.
    m_ref_dock = Chem.Mol(m_ref_dock)
    if m_ref_dock.GetNumConformers() and m_ref_dock.GetConformer().Is3D():
        Chem.AssignStereochemistryFrom3D(m_ref_dock, replaceExistingTags=False)

    annotation = (load_core_annotation(core_annotation) if isinstance(core_annotation, (str, os.PathLike))
                  else core_annotation)
    core_smarts = resolve_core_smarts(core_smarts, annotation)
    core_constraints = resolve_atom_constraints(m_ref_dock, annotation)
    tether_ref_atoms = resolve_tether_atoms(m_ref_dock, annotation)
    core_query = Chem.MolFromSmarts(core_smarts) if core_smarts is not None else None
    if core_smarts is not None and core_query is None:
        raise ValueError(f"invalid core SMARTS: {core_smarts!r}")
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
