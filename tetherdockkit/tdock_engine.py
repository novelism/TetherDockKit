"""Core tethered-docking workflow for TetherDockKit."""

from .tdock_config_check import check_docking_options, check_reference_core, check_tdock_config
import copy
import os
import subprocess
from pathlib import Path
from numbers import Integral

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from .tdock_annotation import filter_core_mappings, resolve_restraints
from .tdock_distance import (receptor_atoms, prepare_restraints, create_noe_files,
                             check_noe_registration, evaluate_distances)
from .tdock_conf import generate_ring_conf_states, _validate_seed
from .tdock_config import (
    DEFAULT_CONFIG,
    rdock_runs_for_conformer_count,
    resolve_tether_config,
)
from .tdock_ezrs import analyze_product_stereo, enumerate_ezrs
from .tdock_io import (
    _pdb_atom_coords_from_mol,
    _write_pdbqt_with_coords,
    pdbqt_to_pdb_ref,
    prepare_atom_names,
    restore_rdock_pose,
    template_atom_indices,
    write_pose_pdb,
    write_pose_sdf,
    mol_to_rdock_sdf_text,
)


TDOCK_VERSION = "2.1-refactor"


def embed_product_mol(mol, random_seed=None, conf_generation_timeout=10):
    """Create one initial 3D structure when CONF enumeration is disabled."""
    m_h = Chem.AddHs(Chem.Mol(mol))
    seed = _validate_seed(random_seed)

    params = AllChem.ETKDGv3()
    params.randomSeed = -1 if seed is None else seed
    params.timeout = conf_generation_timeout
    status = AllChem.EmbedMolecule(m_h, params)
    if status != 0 or not m_h.GetNumConformers():
        return None, seed
    return m_h, seed


def find_core_mappings(mol, m_ref_core, core_query=None, max_matches=10000,
                       use_chirality=False, direct_position=False, query_order=False):
    """Return unique (ligand_atom_tuple, reference_atom_tuple) mappings.

    Match tuples stay in SMARTS query order; final atom-to-atom pairs are
    deduplicated without merging chemically symmetric but index-distinct maps.
    """
    if core_query is None:
        return [(tuple(match), tuple(range(m_ref_core.GetNumAtoms())))
                for match in mol.GetSubstructMatches(m_ref_core, useChirality=use_chirality)]

    ref_matches = ([tuple(range(core_query.GetNumAtoms()))] if direct_position else
                   m_ref_core.GetSubstructMatches(
                       core_query, uniquify=False, maxMatches=max_matches + 1,
                       useChirality=use_chirality))
    mol_matches = mol.GetSubstructMatches(
        core_query, uniquify=False, maxMatches=max_matches + 1,
        useChirality=use_chirality)
    if len(ref_matches) > max_matches or len(mol_matches) > max_matches:
        raise ValueError("core SMARTS match limit exceeded (%d)" % max_matches)
    if not ref_matches:
        raise ValueError("core SMARTS does not match reference core PDB")

    mappings = []
    seen = set()
    for ref_match in ref_matches:
        for mol_match in mol_matches:
            key = tuple(zip(mol_match, ref_match)) if query_order else tuple(sorted(zip(mol_match, ref_match)))
            if key in seen:
                continue
            seen.add(key)
            # Keep one stable ordering by reference index for consistent output.
            by_ref = key if query_order else sorted(key, key=lambda pair: pair[1])
            mappings.append((tuple(p[0] for p in by_ref),
                             tuple(p[1] for p in by_ref)))
    return mappings


def find_core_matches(mol, m_ref_core):
    """Legacy exact matching API."""
    return list(mol.GetSubstructMatches(m_ref_core))


def align_core_candidate(m_h, m_ref_core, match, ref_match=None):
    """Align one conformer using a previously identified atom mapping."""
    if ref_match is None:
        ref_match = tuple(range(len(match)))
    atommap = [(x, y) for x, y in zip(match, ref_match)]
    m_aligned = copy.copy(m_h)
    Chem.rdMolAlign.AlignMol(m_aligned, m_ref_core, atomMap=atommap)
    tethered_atoms = ",".join(str(x + 1) for x in match)
    if m_aligned.HasProp("TETHERED ATOMS"):
        m_aligned.ClearProp("TETHERED ATOMS")
    m_aligned.SetProp("TETHERED ATOMS", tethered_atoms, computed=False)
    return m_aligned


def generate_core_aligned_candidates(m_h, m_ref_core):
    """Legacy convenience API; core identity remains 1-based."""
    return [
        (core_idx, match, align_core_candidate(m_h, m_ref_core, match))
        for core_idx, match in enumerate(find_core_matches(m_h, m_ref_core), start=1)
    ]


def calc_tethered_core_rmsd(prb, ref, match, prb_cid=0, ref_cid=0, ref_match=None):
    """Core RMSD using the fixed atom mapping used for tethering."""
    coor_p = prb.GetConformer(prb_cid).GetPositions()
    coor_r = ref.GetConformer(ref_cid).GetPositions()
    match_p = np.array(match)
    match_r = np.arange(len(match_p)) if ref_match is None else np.array(ref_match)
    tmp = coor_p[match_p] - coor_r[match_r]
    return np.sqrt(np.power(tmp, 2).sum(axis=1).mean())


def _make_result(dock_score=999.9, rmsd_core=99.9, error_code=None,
    smiles=None, mol=None, mol_id=None, ezrs_idx=1, conf_idx=1, core_idx=1,
    pose_idx=None, random_seed=None, rdock_score=None, rdock_score_source=None,
    score_source=None, smina_score_after=None, smina_pose_rmsd=None, rmsd_core_before=None,
    rmsd_core_after=None, rmsd_cutoff_passed=None, refinement_method=None,
    rdock_runs=None, error_detail=None):
    result = {
        "dock_score": float(dock_score),
        "rmsd_core": None if rmsd_core is None else float(rmsd_core),
        "error_code": error_code,
        "smiles": smiles,
        "mol": mol,
        "mol_id": mol_id,
        "ezrs_idx": int(ezrs_idx),
        "conf_idx": int(conf_idx),
        "core_idx": int(core_idx),
        "pose_idx": pose_idx,
        "random_seed": random_seed,
        "rdock_score": rdock_score,
        "rdock_score_source": rdock_score_source,
        "score_source": score_source,
        "smina_score_after": smina_score_after,
        "smina_pose_rmsd": smina_pose_rmsd,
        "rmsd_core_before": rmsd_core_before,
        "rmsd_core_after": rmsd_core_after,
        "rmsd_cutoff_passed": rmsd_cutoff_passed,
        "refinement_method": refinement_method,
        "rdock_runs": rdock_runs,
    }
    if error_detail is not None:
        result["error_detail"] = error_detail
    return result


def _command_error_detail(error):
    return {"command": error.cmd, "returncode": error.returncode,
            "output": error.output}


def _get_rdock_score(mol):
    """Return (score, source), preferring rDock SCORE.INTER."""
    if mol is None:
        return None, None
    for key in ("SCORE.INTER", "SCORE"):
        if mol.HasProp(key):
            try:
                return float(mol.GetProp(key)), "rDock %s" % key
            except Exception:
                pass
    return None, None


def _mapped_smiles(mol):
    """Atom-order-preserving mapped SMILES using 1-based RDKit atom indices."""
    mapped = Chem.Mol(mol)
    for atom in mapped.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    return Chem.MolToSmiles(mapped, canonical=False, isomericSmiles=True)


def _fixed_3d_conf_states(mol):
    """Use existing 3D conformers as fixed starting states, adding missing H."""
    if mol.GetNumConformers() < 1:
        raise ValueError("fixed_3d input has no conformer")
    for conf in mol.GetConformers():
        if not conf.Is3D():
            raise ValueError("fixed_3d input contains a non-3D conformer")

    # Preserve all existing atom coordinates/order. RDKit adds only missing H
    # and their coordinates; chemistry/protonation quality remains the user's
    # responsibility for file-derived 3D structures.
    m_h = Chem.AddHs(Chem.Mol(mol), addCoords=True)
    states = []
    for conf in m_h.GetConformers():
        state = Chem.Mol(m_h)
        state.RemoveAllConformers()
        state.AddConformer(Chem.Conformer(conf), assignId=True)
        state.SetProp("CONF_STATE", str(len(states) + 1), computed=False)
        state.SetProp("CONF_SOURCE", "input_3d", computed=False)
        states.append(state)
    return states


def _parse_smina_affinity(output_text):
    for line in output_text.splitlines():
        if line.startswith("Affinity"):
            try:
                return float(line.strip().split()[1])
            except Exception:
                return None
    return None


def _parse_smina_rmsd(output_text):
    for line in output_text.splitlines():
        stripped = line.strip()
        if stripped.startswith("RMSD"):
            parts = stripped.replace(":", " ").split()
            for token in parts[1:]:
                try:
                    return float(token)
                except Exception:
                    continue
    return None


def _prepare_stereoisomer_template(m_h, ezrs_idx, tmp_id, tmp_dir,
    prepare_ligand_run, tmp_files=None):
    tag = "%s_%d" % (tmp_id, ezrs_idx)
    ref_pdb_file = os.path.join(tmp_dir, "template_%s.pdb" % tag)
    template_pdbqt_file = os.path.join(tmp_dir, "template_%s.pdbqt" % tag)

    if tmp_files is not None:
        tmp_files.extend([ref_pdb_file, template_pdbqt_file])
    Chem.MolToPDBFile(m_h, ref_pdb_file, flavor=4)

    Path(template_pdbqt_file).unlink(missing_ok=True)
    output = subprocess.check_output(
        [prepare_ligand_run, "-l", ref_pdb_file, "-o", template_pdbqt_file,
         "-U", "nphs_lps"],
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )

    try:
        with open(template_pdbqt_file) as fp:
            template_lines = fp.readlines()
    except OSError as error:
        raise ValueError(f"{error}; prepare_ligand output: {output}") from error

    return template_atom_indices(m_h, template_lines), template_lines, [ref_pdb_file, template_pdbqt_file]


def _smina_boron_template(mol, atom_indices, template_lines):
    """Use carbon atom types for ligand boron in smina only, after mapping."""
    boron_names = {name for name, idx in atom_indices.items()
                   if mol.GetAtomWithIdx(idx).GetAtomicNum() == 5}
    if not boron_names:
        return template_lines, False

    lines = []
    for line in template_lines:
        if line[:6] in {"ATOM  ", "HETATM"} and line[12:16].strip() in boron_names:
            atom_type = line[77:79].strip()
            if not atom_type:
                raise ValueError("missing PDBQT atom type for boron")
            start = line.index(atom_type, 77, 79)
            line = line[:start] + "C".ljust(len(atom_type)) + line[start + len(atom_type):]
        lines.append(line)
    return lines, True


def _set_cutoff_flag(result, cutoff):
    if result is None or result.get("error_code") is not None:
        if result is not None:
            result["rmsd_cutoff_passed"] = None
        return result
    result["rmsd_cutoff_passed"] = (None if result["rmsd_core"] is None else
        True if cutoff is None else result["rmsd_core"] <= cutoff)
    result["cutoff_passed"] = all(v is True for v in (result["rmsd_cutoff_passed"], result.get("distance_cutoff_passed")) if v is not None)
    return result


def _set_distance_result(result, restraints):
    distances = evaluate_distances(result["mol"], restraints)
    result["restraint_distances"] = distances
    checks = [d <= r["cutoff"] for d, r in zip(distances, restraints) if r["cutoff"] is not None]
    result["distance_cutoff_passed"] = all(checks) if checks else None


def _result_sort_key(result):
    if result.get("error_code") is not None:
        return (2, float("inf"))
    passed = result.get("cutoff_passed") is True
    return (0 if passed else 1, result["dock_score"])


def _sort_pose_results(results, cutoff, reindex=False):
    for result in results:
        _set_cutoff_flag(result, cutoff)
    sorted_results = sorted(results, key=_result_sort_key)
    if reindex:
        for pose_idx, result in enumerate(sorted_results, start=1):
            result["pose_idx"] = pose_idx
    return sorted_results


def _select_best_result(results, cutoff):
    successful = [
        r for r in results
        if r.get("error_code") is None and r.get("mol") is not None
    ]
    if not successful:
        return None
    for result in successful:
        _set_cutoff_flag(result, cutoff)
    return min(successful, key=_result_sort_key)


def _run_one_aligned_candidate(m_aligned, m_ref_dock, match, smiles, mol_id,
    ezrs_idx, conf_idx, core_idx, random_seed_used, tmp_id, tmp_dir, config,
    rdock_runs, core_rmsd_cutoff, ref_model=None, template_pdbqt_lines=None,
    keep_tmp=False, ref_match=None, restraints=None, receptor_prm=None,
    smina_boron_proxy=False):
    refinement_method = config["refinement"]["method"]
    cutoff = float(core_rmsd_cutoff)

    tag = "%s_%d_%d_%d" % (tmp_id, ezrs_idx, core_idx, conf_idx)
    test_sd_file = os.path.join(tmp_dir, "test_mol_%s.sdf" % tag)
    prefix_rdock = os.path.join(tmp_dir, "rdock_%s" % tag)
    rdock_sd_file = os.path.join(tmp_dir, "rdock_%s.sd" % tag)
    tmp_pdbqt_file = os.path.join(tmp_dir, "tmp_%s.pdbqt" % tag)
    tmp_out_pdbqt_file = os.path.join(tmp_dir, "tmp_out_%s.pdbqt" % tag)
    tmp_out_pdb_file = os.path.join(tmp_dir, "tmp_out_%s.pdb" % tag)

    tmp_files = [test_sd_file, rdock_sd_file]
    if refinement_method == "smina":
        tmp_files.extend([tmp_pdbqt_file, tmp_out_pdbqt_file, tmp_out_pdb_file])

    stage = "rDock input preparation"
    rdock_output = None
    try:
        with open(test_sd_file, "w") as fp:
            fp.write(mol_to_rdock_sdf_text(m_aligned))

        stage = "rDock command"
        Path(rdock_sd_file).unlink(missing_ok=True)
        rdock_output = subprocess.check_output(
            [
                config["rdock"]["run"],
                "-r", receptor_prm or config["rdock"]["receptor_prm"],
                "-p", config["rdock"]["prm"],
                "-i", test_sd_file,
                "-o", prefix_rdock,
                "-n", str(rdock_runs),
            ] + (["-s", str(random_seed_used)] if random_seed_used is not None else []),
            stderr=subprocess.STDOUT,
            universal_newlines=True,
        )

        if restraints:
            stage = "NOE registration"
            check_noe_registration(rdock_output, restraints)
        stage = "rDock output parse"
        if not Path(rdock_sd_file).is_file():
            raise ValueError("rDock did not create an output SD file")
        suppl = Chem.SDMolSupplier(rdock_sd_file, removeHs=False)
        pose_results = []

        for pose_idx, m_d in enumerate(suppl, start=1):
            if m_d is None:
                pose_results.append(_make_result(
                    error_code="rDock output parse error",
                    error_detail={"output": rdock_output},
                    smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
                    conf_idx=conf_idx, core_idx=core_idx, pose_idx=pose_idx,
                    random_seed=random_seed_used,
                    refinement_method=refinement_method, rdock_runs=rdock_runs,
                ))
                continue

            rdock_score, rdock_score_source = _get_rdock_score(m_d)
            pose_stage = "rDock pose processing"
            results_smina = None
            try:
                m_d_h = restore_rdock_pose(m_aligned, m_d, ref_model)
                rmsd_core_before = None if m_ref_dock is None else calc_tethered_core_rmsd(
                    m_d_h, m_ref_dock, match, prb_cid=0, ref_cid=0, ref_match=ref_match
                )

                if refinement_method == "none":
                    if rdock_score is None:
                        raise ValueError("rDock score not found in output SDF")
                    result = _make_result(
                        dock_score=rdock_score,
                        rmsd_core=rmsd_core_before,
                        error_code=None,
                        smiles=smiles,
                        mol=m_d_h,
                        mol_id=mol_id,
                        ezrs_idx=ezrs_idx,
                        conf_idx=conf_idx,
                        core_idx=core_idx,
                        pose_idx=pose_idx,
                        random_seed=random_seed_used,
                        rdock_score=rdock_score,
                        rdock_score_source=rdock_score_source,
                        score_source=rdock_score_source,
                        rmsd_core_before=rmsd_core_before,
                        rmsd_core_after=None,
                        refinement_method=refinement_method,
                        rdock_runs=rdock_runs,
                    )
                    if restraints:
                        pose_stage = "distance evaluation"
                        _set_distance_result(result, restraints)
                    _set_cutoff_flag(result, cutoff)
                    pose_results.append(result)
                    continue

                pose_stage = "smina ligand preparation"
                coord_dict = _pdb_atom_coords_from_mol(m_d_h)
                _write_pdbqt_with_coords(
                    template_pdbqt_lines, coord_dict, tmp_pdbqt_file
                )
                pose_stage = "smina command"
                Path(tmp_out_pdbqt_file).unlink(missing_ok=True)
                Path(tmp_out_pdb_file).unlink(missing_ok=True)
                results_smina = subprocess.check_output(
                    [
                        config["refinement"]["smina_run"],
                        "--config", config["refinement"]["smina_config_file"],
                        "--ligand", tmp_pdbqt_file,
                        "--out", tmp_out_pdbqt_file,
                        "--minimize",
                    ] + (["--seed", str(random_seed_used)] if random_seed_used is not None else []),
                    stderr=subprocess.STDOUT,
                    universal_newlines=True,
                )

                pose_stage = "smina output parse"
                if not Path(tmp_out_pdbqt_file).is_file():
                    raise ValueError("smina did not create an output PDBQT file")
                smina_score_after = _parse_smina_affinity(results_smina)
                smina_pose_rmsd = _parse_smina_rmsd(results_smina)
                if smina_score_after is None:
                    raise ValueError("smina affinity parse error")

                pose_stage = "smina pose conversion"
                m_dock_h = pdbqt_to_pdb_ref(
                    input_pdbqt_file=tmp_out_pdbqt_file,
                    tmp_pdb_file=tmp_out_pdb_file,
                    reference=m_d_h,
                    template_indices=ref_model,
                )
                if m_dock_h is None:
                    raise ValueError("docking pose conversion error")

                rmsd_core = None if m_ref_dock is None else calc_tethered_core_rmsd(
                    m_dock_h, m_ref_dock, match, prb_cid=0, ref_cid=0, ref_match=ref_match
                )
                result = _make_result(
                    dock_score=smina_score_after,
                    rmsd_core=rmsd_core,
                    error_code=None,
                    smiles=smiles,
                    mol=m_dock_h,
                    mol_id=mol_id,
                    ezrs_idx=ezrs_idx,
                    conf_idx=conf_idx,
                    core_idx=core_idx,
                    pose_idx=pose_idx,
                    random_seed=random_seed_used,
                    rdock_score=rdock_score,
                    rdock_score_source=rdock_score_source,
                    score_source="smina affinity (B->C)" if smina_boron_proxy else "smina affinity",
                    smina_score_after=smina_score_after,
                    smina_pose_rmsd=smina_pose_rmsd,
                    rmsd_core_before=rmsd_core_before,
                    rmsd_core_after=rmsd_core,
                    refinement_method=refinement_method,
                    rdock_runs=rdock_runs,
                )
                if restraints:
                    pose_stage = "distance evaluation"
                    _set_distance_result(result, restraints)
                _set_cutoff_flag(result, cutoff)
                pose_results.append(result)

            except subprocess.CalledProcessError as error:
                pose_results.append(_make_result(
                    error_code="smina command error: %s" % error.returncode,
                    error_detail=_command_error_detail(error),
                    smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
                    conf_idx=conf_idx, core_idx=core_idx, pose_idx=pose_idx,
                    random_seed=random_seed_used, rdock_score=rdock_score,
                    rdock_score_source=rdock_score_source,
                    refinement_method=refinement_method, rdock_runs=rdock_runs,
                ))
            except Exception as error:
                pose_results.append(_make_result(
                    error_code="%s error: %s" % (pose_stage, error),
                    error_detail={"output": results_smina} if results_smina is not None else None,
                    smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
                    conf_idx=conf_idx, core_idx=core_idx, pose_idx=pose_idx,
                    random_seed=random_seed_used, rdock_score=rdock_score,
                    rdock_score_source=rdock_score_source,
                    refinement_method=refinement_method, rdock_runs=rdock_runs,
                ))

        if not pose_results:
            pose_results = [_make_result(
                error_code="No rDock poses",
                error_detail={"output": rdock_output},
                smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
                conf_idx=conf_idx, core_idx=core_idx,
                random_seed=random_seed_used, refinement_method=refinement_method,
                rdock_runs=rdock_runs,
            )]

        return _sort_pose_results(pose_results, cutoff=cutoff, reindex=False)

    except subprocess.CalledProcessError as error:
        return [_make_result(
            error_code="rDock command error: %s" % error.returncode,
            error_detail=_command_error_detail(error),
            smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
            conf_idx=conf_idx, core_idx=core_idx,
            random_seed=random_seed_used, refinement_method=refinement_method,
            rdock_runs=rdock_runs,
        )]
    except Exception as error:
        return [_make_result(
            error_code="%s error: %s" % (stage, error),
            error_detail={"output": rdock_output} if rdock_output is not None else None,
            smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
            conf_idx=conf_idx, core_idx=core_idx,
            random_seed=random_seed_used, refinement_method=refinement_method,
            rdock_runs=rdock_runs,
        )]
    finally:
        if not keep_tmp:
            for file_path in tmp_files:
                try:
                    if os.path.exists(file_path):
                        os.remove(file_path)
                except Exception:
                    pass


def _dock_one_ezrs(m, m_ref_dock, mol_id, ezrs_idx, smiles, tmp_id, tmp_dir,
    config, keep_tmp, random_seed_used, core_rmsd_cutoff, fixed_3d=False,
    core_query=None, core_constraints=None, core_eligible_atoms=None,
    tether_ref_atoms=None, direct_position=False, distance_restraints=None, receptor=None):
    cutoff = float(core_rmsd_cutoff)
    conf_cfg = config["conformation"]
    refinement_method = config["refinement"]["method"]

    # Match the same H-normalized graph used by CONF, before expensive 3D work.
    # Fixed 3D and disabled ring enumeration preserve existing atom ordering.
    try:
        match_mol = Chem.Mol(m)
        if not fixed_3d and conf_cfg["enabled"]:
            match_mol = Chem.RemoveHs(match_mol)
            Chem.AssignStereochemistry(match_mol, cleanIt=True, force=True)
        match_mol = Chem.AddHs(match_mol)
        match_list = find_core_mappings(
            match_mol, m_ref_dock, core_query, use_chirality=True,
            direct_position=direct_position, query_order=bool(distance_restraints))
        match_list = filter_core_mappings(match_mol, match_list, core_constraints)
        if core_eligible_atoms is not None:
            eligible = {
                atom.GetIdx() for atom in match_mol.GetAtoms()
                if atom.HasProp("_tdock_input_idx")
                and atom.GetIntProp("_tdock_input_idx") in core_eligible_atoms
            }
            match_list = [(match, ref_match) for match, ref_match in match_list
                          if eligible.issuperset(match)]
        match_error = None if match_list else ("No match to core SMARTS" if core_query is not None else "No match to ref")
    except Exception as error:
        match_error = "Core matching error: %s" % error

    if match_error is not None:
        failed = _make_result(
            error_code=match_error, smiles=smiles, mol_id=mol_id,
            ezrs_idx=ezrs_idx, conf_idx=1, core_idx=1,
            random_seed=random_seed_used, refinement_method=refinement_method,
        )
        _set_cutoff_flag(failed, cutoff)
        return {
            "ezrs_idx": ezrs_idx, "mol_id": mol_id, "smiles": smiles,
            "mapped_smiles": _mapped_smiles(m), "pose_results": [failed],
            "core_matches": [], "conf_states": [], "conf_details": None,
            "rdock_runs": None,
        }

    try:
        if fixed_3d:
            conf_states = _fixed_3d_conf_states(m)
            conf_details = {
                "input_fixed_3d": True,
                "target_rings": [],
                "reps": list(range(len(conf_states))),
                "skipped_ring_enumeration": True,
            }
        elif conf_cfg["enabled"]:
            conf_states, conf_details = generate_ring_conf_states(
                m,
                num_confs=int(conf_cfg["num_samples"]),
                uff_iters=int(conf_cfg["uff_iters"]),
                seed=random_seed_used,
                descriptor=conf_cfg["descriptor"],
                plane_cutoff=float(conf_cfg["plane_cutoff"]),
                torsion_cutoff=float(conf_cfg["torsion_cutoff"]),
                max_states=int(conf_cfg["max_states"]),
                selection=conf_cfg["selection"],
                stereo_qc=bool(conf_cfg["stereo_qc"]),
                use_symmetry=bool(conf_cfg["symmetry"]),
                return_details=True,
                conf_generation_timeout=conf_cfg["conf_generation_timeout"],
            )
        else:
            m_h, _ = embed_product_mol(
                m, random_seed=random_seed_used,
                conf_generation_timeout=conf_cfg["conf_generation_timeout"])
            if m_h is None:
                raise RuntimeError("3D embedding failed")
            m_h.SetProp("CONF_STATE", "1")
            conf_states = [m_h]
            conf_details = None
    except Exception as error:
        failed = _make_result(
            error_code="CONF generation error: %s" % error,
            smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
            conf_idx=1, core_idx=1, random_seed=random_seed_used,
            refinement_method=refinement_method,
        )
        _set_cutoff_flag(failed, cutoff)
        return {
            "ezrs_idx": ezrs_idx,
            "mol_id": mol_id,
            "smiles": smiles,
            "mapped_smiles": _mapped_smiles(m),
            "pose_results": [failed],
            "core_matches": [],
            "conf_states": [],
            "conf_details": None,
            "rdock_runs": None,
        }

    if not conf_states:
        failed = _make_result(
            error_code="No CONF states generated",
            smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
            conf_idx=1, core_idx=1, random_seed=random_seed_used,
            refinement_method=refinement_method,
        )
        _set_cutoff_flag(failed, cutoff)
        return {
            "ezrs_idx": ezrs_idx,
            "mol_id": mol_id,
            "smiles": smiles,
            "mapped_smiles": _mapped_smiles(m),
            "pose_results": [failed],
            "core_matches": [],
            "conf_states": [],
            "conf_details": None,
            "rdock_runs": None,
        }

    rdock_runs = rdock_runs_for_conformer_count(config, len(conf_states))
    all_pose_results = []
    core_matches = [
        {"core_idx": core_idx, "atoms": [
            (match_mol.GetAtomWithIdx(atom_idx).GetIntProp("_tdock_input_idx")
             if core_eligible_atoms is not None else atom_idx) + 1
            for atom_idx in match],
         "ref_atoms": [atom_idx + 1 for atom_idx in ref_match]}
        for core_idx, (match, ref_match) in enumerate(match_list, start=1)
    ]
    template_tmp_files = []
    ref_model = None
    template_pdbqt_lines = None
    smina_boron_proxy = False
    stage = "ligand preparation"
    core_idx = conf_idx = 1

    try:
        for state in conf_states:
            prepare_atom_names(state)
        if refinement_method == "smina":
            ref_model, template_pdbqt_lines, template_tmp_files = (
                _prepare_stereoisomer_template(
                    m_h=conf_states[0], ezrs_idx=ezrs_idx, tmp_id=tmp_id,
                    tmp_dir=tmp_dir,
                    prepare_ligand_run=config["ligand"]["prepare_run"],
                    tmp_files=template_tmp_files,
                )
            )
            template_pdbqt_lines, smina_boron_proxy = _smina_boron_template(
                conf_states[0], ref_model, template_pdbqt_lines
            )

        for core_idx, (match, ref_match) in enumerate(match_list, start=1):
            core_tmp_files = []
            conf_idx = 1
            stage = "core alignment"
            try:
                restraints = None
                receptor_prm = None
                if distance_restraints:
                    stage = "NOE preparation"
                    restraints = prepare_restraints(distance_restraints, receptor, conf_states[0], match)
                    receptor_prm = create_noe_files(config, tmp_dir, "%s_%d_%d" % (tmp_id, ezrs_idx, core_idx),
                                                    restraints, m_ref_dock is None, core_tmp_files)
                stage = "core alignment"
                if tether_ref_atoms is not None:
                    pairs = [(lig_idx, ref_idx) for lig_idx, ref_idx in zip(match, ref_match)
                             if ref_idx in tether_ref_atoms]
                    match, ref_match = map(tuple, zip(*pairs))
                    core_matches[core_idx - 1]["tether_atoms"] = [
                        (conf_states[0].GetAtomWithIdx(idx).GetIntProp("_tdock_input_idx")
                         if core_eligible_atoms is not None else idx) + 1 for idx in match]
                    core_matches[core_idx - 1]["tether_ref_atoms"] = [idx + 1 for idx in ref_match]
                for conf_idx, m_h in enumerate(conf_states, start=1):
                    if m_ref_dock is None:
                        m_aligned = Chem.Mol(m_h)
                        if m_aligned.HasProp("TETHERED ATOMS"):
                            m_aligned.ClearProp("TETHERED ATOMS")
                    else:
                        m_aligned = align_core_candidate(m_h, m_ref_dock, match, ref_match)
                    all_pose_results.extend(_run_one_aligned_candidate(
                        m_aligned=m_aligned,
                        m_ref_dock=m_ref_dock,
                        match=match,
                        ref_match=ref_match,
                        smiles=smiles,
                        mol_id=mol_id,
                        ezrs_idx=ezrs_idx,
                        core_idx=core_idx,
                        conf_idx=conf_idx,
                        random_seed_used=random_seed_used,
                        tmp_id=tmp_id,
                        tmp_dir=tmp_dir,
                        config=config,
                        rdock_runs=rdock_runs,
                        core_rmsd_cutoff=cutoff,
                        ref_model=ref_model,
                        template_pdbqt_lines=template_pdbqt_lines,
                        keep_tmp=keep_tmp, restraints=restraints, receptor_prm=receptor_prm,
                        smina_boron_proxy=smina_boron_proxy,
                    ))
            except Exception as error:
                all_pose_results.append(_make_result(
                    error_code="%s error: %s" % (stage, error),
                    smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
                    conf_idx=conf_idx, core_idx=core_idx, random_seed=random_seed_used,
                    refinement_method=refinement_method, rdock_runs=rdock_runs,
                ))
            finally:
                if not keep_tmp:
                    for file_path in core_tmp_files:
                        try:
                            os.unlink(file_path)
                        except FileNotFoundError:
                            pass

    except subprocess.CalledProcessError as error:
        all_pose_results.append(_make_result(
            error_code="prepare_ligand command error: %s" % error.returncode,
            error_detail=_command_error_detail(error),
            smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
            conf_idx=1, core_idx=1, random_seed=random_seed_used,
            refinement_method=refinement_method, rdock_runs=rdock_runs,
        ))
    except Exception as error:
        all_pose_results.append(_make_result(
            error_code="%s error: %s" % (stage, error),
            smiles=smiles, mol_id=mol_id, ezrs_idx=ezrs_idx,
            conf_idx=conf_idx, core_idx=core_idx, random_seed=random_seed_used,
            refinement_method=refinement_method, rdock_runs=rdock_runs,
        ))
    finally:
        if not keep_tmp:
            for file_path in template_tmp_files:
                try:
                    if os.path.exists(file_path):
                        os.remove(file_path)
                except Exception:
                    pass

    conf_summary = []
    for conf_idx, state in enumerate(conf_states, start=1):
        row = {"conf_idx": conf_idx}
        for prop, key in (
            ("CONF_ID", "source_conf_id"),
            ("BASIN_ID", "basin_id"),
            ("UFF_ENERGY", "uff_energy"),
        ):
            if state.HasProp(prop):
                value = state.GetProp(prop)
                if prop == "UFF_ENERGY":
                    try:
                        value = float(value)
                    except ValueError:
                        pass
                row[key] = value
        conf_summary.append(row)

    details = {
        "target_ring_count": len(conf_details["target_rings"]) if conf_details else 0,
        "detected_basins": len(conf_details["reps"]) if conf_details else len(conf_states),
        "selected_states": len(conf_states),
        "input_fixed_3d": bool(fixed_3d),
        "skipped_ring_enumeration": (
            conf_details.get("skipped_ring_enumeration")
            if conf_details else not conf_cfg["enabled"]
        ),
    }

    return {
        "ezrs_idx": ezrs_idx,
        "mol_id": mol_id,
        "smiles": smiles,
        "mapped_smiles": _mapped_smiles(m),
        "pose_results": all_pose_results,
        "core_matches": core_matches,
        "conf_states": conf_summary,
        "conf_details": details,
        "rdock_runs": rdock_runs,
    }


def _public_result(result):
    if result is None:
        return None
    return {key: value for key, value in result.items() if key != "mol"}


def _group_results(results, key_fields):
    groups = {}
    for result in results:
        key = tuple(result.get(field) for field in key_fields)
        groups.setdefault(key, []).append(result)
    return groups


def _best_by_groups(results, key_fields, cutoff):
    selected = []
    for key in sorted(_group_results(results, key_fields)):
        rows = _group_results(results, key_fields)[key]
        best = _select_best_result(rows, cutoff=cutoff)
        if best is not None:
            selected.append(best)
    return selected


def select_score_results(bundle, mode):
    """Select metadata rows to display/log without changing API results."""
    if mode not in {"none", "best", "best_per_ezrs_core", "all"}:
        raise ValueError(
            "score_print must be none / best / best_per_ezrs_core / all"
        )
    if mode == "none":
        return []
    if mode == "best":
        return [bundle["best_global"]] if bundle.get("best_global") else []
    if mode == "best_per_ezrs_core":
        return sorted(bundle.get("best_per_ezrs_core", []), key=lambda row: row["rank"])
    return list(bundle.get("all_results", []))


def _write_structure_files(internal_bundle, out_dir, mol_id, mode, method):
    if mode not in {"none", "best", "best_per_ezrs_core", "all"}:
        raise ValueError(
            "structure_write must be none / best / best_per_ezrs_core / all"
        )
    if mode == "none":
        return []

    ext = "sdf" if method == "none" else "pdb"
    writer = write_pose_sdf if method == "none" else write_pose_pdb
    writes = []

    if mode == "best":
        best = internal_bundle.get("best_global_internal")
        if best is None or best.get("mol") is None:
            return []
        filename = "%s_EZRS%d_CORE%d.%s" % (
            mol_id, best["ezrs_idx"], best["core_idx"], ext
        )
        path = os.path.join(out_dir, filename)
        if method == "none":
            written = writer([best], path)
        else:
            written = writer([best], path, multi_model=False)
        if written:
            writes.append({"path": written, "models": 1})
        return writes

    if mode == "best_per_ezrs_core":
        rows = internal_bundle.get("best_per_ezrs_core_internal", [])
        grouped = _group_results(rows, ("ezrs_idx", "core_idx"))
    else:
        rows = [
            row for row in internal_bundle.get("all_results_internal", [])
            if row.get("error_code") is None and row.get("mol") is not None
        ]
        grouped = _group_results(rows, ("ezrs_idx", "core_idx"))

    for (ezrs_idx, core_idx), group_rows in sorted(grouped.items()):
        group_rows = sorted(group_rows, key=_result_sort_key)
        filename = "%s_EZRS%d_CORE%d.%s" % (mol_id, ezrs_idx, core_idx, ext)
        path = os.path.join(out_dir, filename)
        if method == "none":
            written = writer(group_rows, path)
        else:
            written = writer(group_rows, path, multi_model=(len(group_rows) > 1))
        if written:
            writes.append({"path": written, "models": len(group_rows)})
    return writes


def tether_dock(m, m_ref_dock, mol_id, config=None, tmp_dir="tmp",
    out_dir="dock", keep_tmp=False, structure_write="best",
    core_rmsd_cutoff=1.0, random_seed=None, analysis=False, fixed_3d=False,
    tmp_id=None, core_smarts=None, core_annotation=None, core_eligible_atoms=None):
    """Run the full tether-docking workflow and return global best metadata.

    This public API performs optional EZRS enumeration, stereo-aware CORE
    matching, CONF enumeration, adaptive repeated rDock docking, optional smina
    refinement, RMSD filtering/ranking, and requested final structure writing.
    With fixed_3d=True, existing 3D conformers are used directly and EZRS/CONF
    generation is skipped.

    core_eligible_atoms: optional iterable of 0-based indices in the input Mol.
    Every matched ligand core atom must belong to this set. None is unrestricted.
    core_annotation may specify tether_atoms (reference PDB heavy atom names)
    to use only those matched pairs for alignment, rDock tethering and RMSD.
    Pass m_ref_dock=None with core_annotation.tether_coordinates for direct
    position tethering; integer keys refer to 1-based SMARTS atom order.

    core_annotation.restraint_mode optionally selects position/distance/combined.
    By default distance_restraints selects distance-only; otherwise use position.

    The returned global-best score and indices are independent of score-print/structure-write mode.
    """
    if core_eligible_atoms is not None:
        core_eligible_atoms = tuple(core_eligible_atoms)
        if any(not isinstance(idx, Integral) or isinstance(idx, bool)
               or not 0 <= idx < m.GetNumAtoms() for idx in core_eligible_atoms):
            raise ValueError("core_eligible_atoms must contain valid 0-based input atom indices")
        core_eligible_atoms = set(core_eligible_atoms)
        m = Chem.Mol(m)
        for atom in m.GetAtoms():
            atom.SetIntProp("_tdock_input_idx", atom.GetIdx())

    if config is None:
        config = resolve_tether_config(DEFAULT_CONFIG, base_dir=".")
    else:
        config = copy.deepcopy(config)
        # A loaded config is already resolved. A raw dictionary is normalized
        # against the current working directory for programmatic use.
        if "_config_dir" not in config:
            config = resolve_tether_config(config, base_dir=".")

    if "_config_dir" not in config:
        check_tdock_config(config)
    if tmp_id is None:
        tmp_id = mol_id
    tmp_id = str(tmp_id)

    os.makedirs(tmp_dir, exist_ok=True)
    if structure_write != "none":
        os.makedirs(out_dir, exist_ok=True)

    random_seed_used = _validate_seed(random_seed)

    m_ref_dock, core_annotation, _ = resolve_restraints(m_ref_dock, core_annotation)
    distance_restraints = (core_annotation or {}).get("distance_restraints")
    direct_position = m_ref_dock is None
    m_ref_dock, core_query, core_constraints, tether_ref_atoms = check_reference_core(
        m_ref_dock, core_smarts, core_annotation)
    receptor = receptor_atoms(config["rdock"]["receptor_prm"]) if distance_restraints else None
    core_rmsd_cutoff = check_docking_options(
        structure_write, 1.0 if m_ref_dock is None else core_rmsd_cutoff)

    stereo_analysis = analyze_product_stereo(m)
    if fixed_3d:
        variants = [{
            "mol_id": mol_id,
            "ezrs_idx": 1,
            "smiles": Chem.MolToSmiles(
                Chem.RemoveHs(Chem.Mol(m)), canonical=False, isomericSmiles=True
            ),
            "mol": Chem.Mol(m),
        }]
    elif config["ezrs"]["enabled"]:
        variants = enumerate_ezrs(m, mol_id=mol_id)
    else:
        variants = [{
            "mol_id": mol_id,
            "ezrs_idx": 1,
            "smiles": Chem.MolToSmiles(
                m, canonical=False, isomericSmiles=True
            ),
            "mol": Chem.Mol(m),
        }]

    ezrs_results = []
    all_results_internal = []
    for variant in variants:
        result = _dock_one_ezrs(
            m=variant["mol"],
            m_ref_dock=m_ref_dock,
            mol_id=variant["mol_id"],
            ezrs_idx=variant["ezrs_idx"],
            smiles=variant["smiles"],
            tmp_id=tmp_id,
            tmp_dir=tmp_dir,
            config=config,
            keep_tmp=keep_tmp,
            random_seed_used=random_seed_used,
            core_rmsd_cutoff=core_rmsd_cutoff,
            fixed_3d=fixed_3d,
            core_query=core_query,
            core_constraints=core_constraints,
            core_eligible_atoms=core_eligible_atoms,
            tether_ref_atoms=tether_ref_atoms,
            direct_position=direct_position, distance_restraints=distance_restraints, receptor=receptor,
        )
        ezrs_results.append(result)
        all_results_internal.extend(result["pose_results"])

    if m_ref_dock is None:
        for result in all_results_internal:
            result["rmsd_core"] = None
    cutoff = core_rmsd_cutoff
    all_results_internal = _sort_pose_results(
        all_results_internal, cutoff=cutoff, reindex=False
    )
    for rank, result in enumerate(all_results_internal, start=1):
        result["rank"] = rank if result.get("error_code") is None else None
    best_global_internal = _select_best_result(
        all_results_internal, cutoff=cutoff
    )
    best_per_ezrs_core_internal = _best_by_groups(
        all_results_internal, ("ezrs_idx", "core_idx"), cutoff=cutoff
    )
    best_per_ezrs_internal = _best_by_groups(
        all_results_internal, ("ezrs_idx",), cutoff=cutoff
    )

    internal_bundle = {
        "all_results_internal": all_results_internal,
        "best_global_internal": best_global_internal,
        "best_per_ezrs_core_internal": best_per_ezrs_core_internal,
    }
    structure_writes = _write_structure_files(
        internal_bundle,
        out_dir=out_dir,
        mol_id=mol_id,
        mode=structure_write,
        method=config["refinement"]["method"],
    )

    best_global = _public_result(best_global_internal)
    bundle = {
        "version": TDOCK_VERSION,
        "core_index_basis": "SMARTS" if direct_position else "reference",
        "best_score": (
            best_global.get("dock_score") if best_global is not None else None
        ),
        "best_ezrs": (
            best_global.get("ezrs_idx") if best_global is not None else None
        ),
        "best_core": (
            best_global.get("core_idx") if best_global is not None else None
        ),
        "best_conf": (
            best_global.get("conf_idx") if best_global is not None else None
        ),
        "best_pose": (
            best_global.get("pose_idx") if best_global is not None else None
        ),
        "best_global": best_global,
        "best_smiles": best_global.get("smiles") if best_global is not None else None,
        "tmp_id": tmp_id,
        "best_per_ezrs": [_public_result(r) for r in best_per_ezrs_internal],
        "best_per_ezrs_core": [
            _public_result(r) for r in best_per_ezrs_core_internal
        ],
        "all_results": [_public_result(r) for r in all_results_internal],
        "stereo_analysis": stereo_analysis,
        "structure_writes": structure_writes,
        "structure_files": [item["path"] for item in structure_writes],
        "refinement_method": config["refinement"]["method"],
        "fixed_3d": bool(fixed_3d),
        "core_rmsd_cutoff": None if m_ref_dock is None else core_rmsd_cutoff,
        "distance_restraints": distance_restraints,
        "random_seed": random_seed_used,
    }

    if analysis:
        bundle["ezrs_results"] = [
            {
                key: value
                for key, value in result.items()
                if key != "pose_results"
            }
            for result in ezrs_results
        ]

    return bundle
