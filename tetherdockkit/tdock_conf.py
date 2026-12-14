#!/usr/bin/env python3
"""Ring-conformation state generation for TetherDockKit tether docking.

This file has two roles:

1. Importable module for tether_dock.py
   - generate_ring_conf_states(mol, ...)
   - returns only the selected CONF molecules in selection order.

2. Standalone debug CLI
   - generate: save the sampled conformers to SDF
   - analyze : inspect clustering/selection from a saved SDF
   - run     : generate + analyze in one command

Policy
------
- Target rings are SymmSSSR rings with size >= 6.
- A target ring must contain >= 2 ring atoms that are both:
    * non-aromatic
    * not involved in any double bond, including exocyclic double bonds
- Whole-molecule graph automorphisms are used to collapse symmetry-equivalent
  ring atom mappings (stereochemistry-preserving; ON by default).
- Default descriptor: signed distance to the ring best-fit plane.
- Optional descriptor: ordered cyclic ring torsions.
- Clustering distance between conformers:
      D_cluster(i,j) = max_r d_r(i,j)
  using raw ring-wise distances and complete-linkage clustering.
- Default cutoffs:
      plane   0.15 A RMS
      torsion 15 deg RMS
- Basin representative: lowest-UFF-energy conformer in that basin.
- If basin count <= max_states, keep all representatives (energy order).
- If basin count > max_states:
    * CONF 1 = global lowest-UFF basin representative
    * remaining states = farthest-point diversity selection
    * diversity normalizes each ring by its mean pairwise distance among
      basin representatives, then uses max across rings.
- Optional selection='uff' keeps the lowest-UFF basin representatives only.
- Stereo QC is implemented but OFF by default.
- If no target ring exists, ring-CONF enumeration is skipped and one 3D
  conformer is returned.
"""

import argparse
import csv
import math
import time
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform


# -----------------------------------------------------------------------------
# Ring detection / filtering
# -----------------------------------------------------------------------------


def atom_has_double_bond(atom):
    """Return True if atom participates in any double bond."""
    return any(bond.GetBondType() == Chem.BondType.DOUBLE for bond in atom.GetBonds())


def ring_flexible_atom_indices(mol, ring):
    """Ring atoms satisfying the current flexible-atom criterion."""
    result = []
    for atom_idx in ring:
        atom = mol.GetAtomWithIdx(atom_idx)
        if atom.GetIsAromatic():
            continue
        if atom_has_double_bond(atom):
            continue
        result.append(atom_idx)
    return tuple(result)


def find_target_rings(mol, min_ring_size=6, min_flexible_atoms=2):
    """Return target SymmSSSR rings and their qualifying flexible atoms."""
    targets = []
    for ring_id, ring in enumerate(Chem.GetSymmSSSR(mol), start=1):
        atom_ids = tuple(int(i) for i in ring)
        if len(atom_ids) < min_ring_size:
            continue

        flexible_atoms = ring_flexible_atom_indices(mol, atom_ids)
        if len(flexible_atoms) < min_flexible_atoms:
            continue

        targets.append({
            "ring_id": ring_id,
            "atoms": atom_ids,
            "flexible_atoms": flexible_atoms,
        })
    return targets


# -----------------------------------------------------------------------------
# Whole-molecule symmetry / ring index permutations
# -----------------------------------------------------------------------------


def whole_molecule_automorphisms(mol, max_matches=4096):
    """Return stereochemistry-preserving whole-molecule atom automorphisms.

    The molecule is compared with itself using RDKit substructure matching.
    Hydrogens are removed first so permutations of equivalent explicit H atoms do
    not create a combinatorial explosion. Heavy-atom indices are preserved for
    molecules produced by this module (AddHs appends hydrogens).
    """
    m = Chem.RemoveHs(Chem.Mol(mol))
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)

    matches = m.GetSubstructMatches(
        m,
        uniquify=False,
        useChirality=True,
        maxMatches=int(max_matches),
    )

    identity = tuple(range(m.GetNumAtoms()))
    ordered = [identity]
    seen = {identity}
    for match in matches:
        mapping = tuple(int(i) for i in match)
        if mapping not in seen:
            seen.add(mapping)
            ordered.append(mapping)
    return ordered


def target_ring_symmetry_sequences(mol, target_rings, use_symmetry=True,
                                   max_matches=4096):
    """Allowed atom-order mappings for each target ring.

    Only whole-molecule automorphisms that map a target ring atom set back onto
    itself are retained. Ring-to-ring exchange is intentionally not handled.
    The first sequence is always the original SymmSSSR atom order.
    """
    if not use_symmetry:
        return [[tuple(ring["atoms"])] for ring in target_rings]

    automorphisms = whole_molecule_automorphisms(mol, max_matches=max_matches)
    result = []
    for ring in target_rings:
        original = tuple(ring["atoms"])
        ring_set = set(original)
        sequences = [original]
        seen = {original}
        for mapping in automorphisms:
            if max(original, default=-1) >= len(mapping):
                continue
            mapped = tuple(mapping[idx] for idx in original)
            if set(mapped) != ring_set:
                continue
            if mapped not in seen:
                seen.add(mapped)
                sequences.append(mapped)
        result.append(sequences)
    return result


# -----------------------------------------------------------------------------
# Optional stereochemistry QC
# -----------------------------------------------------------------------------


def _reference_stereo_signature(mol):
    """Specified atom/bond stereo in the input molecular graph."""
    m = Chem.RemoveHs(Chem.Mol(mol))
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)

    atom_sig = {}
    for atom in m.GetAtoms():
        if atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        atom_sig[atom.GetIdx()] = (
            str(atom.GetChiralTag()),
            atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None,
        )

    bond_sig = {}
    for bond in m.GetBonds():
        stereo = bond.GetStereo()
        if stereo == Chem.BondStereo.STEREONONE:
            continue
        bond_sig[bond.GetIdx()] = str(stereo)

    return atom_sig, bond_sig


def stereo_qc_passes(mol, reference_signature):
    """Check specified R/S and E/Z against stereo assigned from 3D geometry."""
    m = Chem.RemoveHs(Chem.Mol(mol))
    if m.GetNumConformers() == 0:
        return False

    Chem.AssignStereochemistryFrom3D(m, confId=0, replaceExistingTags=True)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)

    ref_atoms, ref_bonds = reference_signature

    for atom_idx, expected in ref_atoms.items():
        atom = m.GetAtomWithIdx(atom_idx)
        observed = (
            str(atom.GetChiralTag()),
            atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None,
        )
        if observed != expected:
            return False

    for bond_idx, expected in ref_bonds.items():
        if str(m.GetBondWithIdx(bond_idx).GetStereo()) != expected:
            return False

    return True


# -----------------------------------------------------------------------------
# Conformer generation
# -----------------------------------------------------------------------------


def _validate_seed(seed):
    if seed is None:
        return None
    if not isinstance(seed, int) or isinstance(seed, bool) or not 0 <= seed < 2**31:
        raise ValueError("seed must be null or an integer in [0, 2**31)")
    return seed


def uff_energy(mol, conf_id=0, max_iters=300):
    """Return UFF energy after optional minimization."""
    ff = AllChem.UFFGetMoleculeForceField(mol, confId=conf_id)
    if ff is None:
        raise RuntimeError("UFF force field could not be constructed")
    if max_iters > 0:
        ff.Minimize(maxIts=max_iters)
    return float(ff.CalcEnergy())


def _copy_one_conformer(mol, conf_id, props=None):
    out = Chem.Mol(mol)
    conf = Chem.Conformer(mol.GetConformer(conf_id))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    if props:
        for key, value in props.items():
            out.SetProp(str(key), str(value))
    return out


def _embed_single_if_needed(mol, seed, conf_generation_timeout=10):
    """Return one H-added 3D molecule, preserving an existing conformer if present."""
    if mol.GetNumConformers() > 0:
        return Chem.AddHs(Chem.Mol(mol), addCoords=True)

    m_h = Chem.AddHs(Chem.Mol(mol))
    params = AllChem.ETKDGv3()
    seed = _validate_seed(seed)
    params.randomSeed = -1 if seed is None else seed
    params.timeout = conf_generation_timeout
    status = AllChem.EmbedMolecule(m_h, params)
    if status != 0 or not m_h.GetNumConformers():
        raise RuntimeError("3D embedding failed")
    return m_h


def sample_conformers(mol, num_confs=30, seed=1234, uff_iters=300,
                      stereo_qc=False, conf_generation_timeout=10):
    """ETKDG-sample and UFF-relax conformers from one fixed stereoisomer.

    Returns (mols, metadata), where each molecule contains one conformer and
    mols are sorted by UFF energy.
    """
    seed = _validate_seed(seed)

    base = Chem.RemoveHs(Chem.Mol(mol))
    Chem.AssignStereochemistry(base, cleanIt=True, force=True)
    reference_stereo = _reference_stereo_signature(base) if stereo_qc else None
    m_h = Chem.AddHs(base)

    params = AllChem.ETKDGv3()
    params.randomSeed = -1 if seed is None else seed
    params.useRandomCoords = True
    params.pruneRmsThresh = -1.0
    params.timeout = conf_generation_timeout

    total_start = time.perf_counter()
    embed_start = time.perf_counter()
    conf_ids = list(AllChem.EmbedMultipleConfs(m_h, numConfs=num_confs, params=params))
    embed_seconds = time.perf_counter() - embed_start
    valid_ids = {conf.GetId() for conf in m_h.GetConformers()}
    conf_ids = [idx for idx in conf_ids if idx >= 0 and idx in valid_ids]
    if not conf_ids:
        raise RuntimeError("No conformers were generated")

    uff_start = time.perf_counter()
    accepted = []
    rejected_stereo = 0
    for conf_id in conf_ids:
        energy = uff_energy(m_h, conf_id=conf_id, max_iters=uff_iters)
        one = _copy_one_conformer(m_h, conf_id)
        if stereo_qc and not stereo_qc_passes(one, reference_stereo):
            rejected_stereo += 1
            continue
        accepted.append((energy, one))
    uff_seconds = time.perf_counter() - uff_start

    if not accepted:
        raise RuntimeError("No conformers remained after conformer generation/QC")

    accepted.sort(key=lambda item: item[0])
    mols = []
    for rank, (energy, one) in enumerate(accepted, start=1):
        one.SetProp("CONF_ID", str(rank))
        one.SetProp("UFF_ENERGY", f"{energy:.8f}")
        one.SetProp("UFF_MAX_ITERS", str(uff_iters))
        mols.append(one)

    metadata = {
        "requested_confs": int(num_confs),
        "generated_confs": len(conf_ids),
        "accepted_confs": len(mols),
        "stereo_rejected": rejected_stereo,
        "uff_iters": int(uff_iters),
        "embed_seconds": embed_seconds,
        "uff_seconds": uff_seconds,
        "total_seconds": time.perf_counter() - total_start,
    }
    return mols, metadata


def generate_conformers(smiles, output_sdf, num_confs=30, seed=1234,
                        uff_iters=300, stereo_qc=False, conf_generation_timeout=10):
    """Standalone helper: generate conformers from SMILES and save SDF."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")

    mols, metadata = sample_conformers(
        mol,
        num_confs=num_confs,
        seed=seed,
        uff_iters=uff_iters,
        stereo_qc=stereo_qc,
        conf_generation_timeout=conf_generation_timeout,
    )

    writer = Chem.SDWriter(str(output_sdf))
    for one in mols:
        one.SetProp("SOURCE_SMILES", smiles)
        writer.write(one)
    writer.close()
    return metadata


# -----------------------------------------------------------------------------
# Ring descriptors
# -----------------------------------------------------------------------------


def oriented_area_vector(coords):
    center = coords.mean(axis=0)
    rel = coords - center
    area = np.zeros(3, dtype=float)
    for i in range(len(rel)):
        area += np.cross(rel[i], rel[(i + 1) % len(rel)])
    return area


def signed_plane_distances(coords):
    """Signed distances from a ring's best-fit plane."""
    center = coords.mean(axis=0)
    rel = coords - center
    _, _, vh = np.linalg.svd(rel, full_matrices=False)
    normal = vh[-1]

    area = oriented_area_vector(coords)
    if np.dot(normal, area) < 0.0:
        normal = -normal

    return rel @ normal


def ring_plane_descriptor(mol, ring):
    conf = mol.GetConformer()
    coords = np.array([
        [
            conf.GetAtomPosition(i).x,
            conf.GetAtomPosition(i).y,
            conf.GetAtomPosition(i).z,
        ]
        for i in ring
    ], dtype=float)
    return signed_plane_distances(coords)


def ring_torsion_descriptor(mol, ring):
    conf = mol.GetConformer()
    n = len(ring)
    values = []
    for i in range(n):
        a = ring[i % n]
        b = ring[(i + 1) % n]
        c = ring[(i + 2) % n]
        d = ring[(i + 3) % n]
        values.append(rdMolTransforms.GetDihedralDeg(conf, a, b, c, d))
    return np.asarray(values, dtype=float)


def plane_distance(desc_a, desc_b):
    delta = np.asarray(desc_a) - np.asarray(desc_b)
    return float(np.sqrt(np.mean(delta * delta)))


def wrapped_angle_delta(angle_a, angle_b):
    return (angle_a - angle_b + 180.0) % 360.0 - 180.0


def torsion_distance(desc_a, desc_b):
    delta = wrapped_angle_delta(np.asarray(desc_a), np.asarray(desc_b))
    return float(np.sqrt(np.mean(delta * delta)))


def descriptor_functions(descriptor):
    if descriptor == "plane":
        return ring_plane_descriptor, plane_distance
    if descriptor == "torsion":
        return ring_torsion_descriptor, torsion_distance
    raise ValueError(f"Unknown descriptor: {descriptor}")


# -----------------------------------------------------------------------------
# Distances / clustering / selection
# -----------------------------------------------------------------------------


def build_ring_descriptor_variants(mols, ring_sequences, descriptor):
    """Descriptor variants for every conformer/ring symmetry mapping.

    Returns descriptors[conformer][ring][symmetry_variant].  Recomputing the
    descriptor from each mapped ring sequence correctly handles reversal of the
    signed plane normal and cyclic torsion ordering.
    """
    descriptor_fn, _ = descriptor_functions(descriptor)
    return [
        [
            [descriptor_fn(mol, sequence) for sequence in sequences]
            for sequences in ring_sequences
        ]
        for mol in mols
    ]


def pairwise_ring_distance_matrices(descriptors, descriptor):
    """Return symmetry-minimized NxN distance matrix for every target ring."""
    _, ring_distance_fn = descriptor_functions(descriptor)
    n = len(descriptors)
    n_rings = len(descriptors[0]) if descriptors else 0
    matrices = [np.zeros((n, n), dtype=float) for _ in range(n_rings)]

    for i in range(n):
        for j in range(i + 1, n):
            for r in range(n_rings):
                best = math.inf
                # Usually only a few variants (cycle rotations/reflections that
                # survive the whole-molecule graph and stereochemistry).
                for desc_i in descriptors[i][r]:
                    for desc_j in descriptors[j][r]:
                        dist = ring_distance_fn(desc_i, desc_j)
                        if dist < best:
                            best = dist
                matrices[r][i, j] = best
                matrices[r][j, i] = best
    return matrices


def max_ring_distance_matrix(ring_matrices):
    """Raw molecule-level distance for clustering: max across target rings."""
    if not ring_matrices:
        raise ValueError("No ring distance matrices")
    return np.maximum.reduce(ring_matrices)


def cutoff_cluster(distance_matrix, cutoff):
    """Complete-linkage clustering using a raw molecule-level cutoff."""
    n = len(distance_matrix)
    if n == 1:
        return np.ones(1, dtype=int)
    condensed = squareform(distance_matrix, checks=False)
    tree = linkage(condensed, method="complete")
    labels = fcluster(tree, t=cutoff, criterion="distance")
    return labels.astype(int)


def cluster_members(labels):
    members = {}
    for idx, label in enumerate(labels):
        members.setdefault(int(label), []).append(idx)
    return members


def _energy_key(energy):
    return (math.isnan(energy), energy if not math.isnan(energy) else math.inf)


def cluster_representatives(labels, energies):
    """Lowest-UFF-energy conformer index for every basin."""
    reps = {}
    for label, members in cluster_members(labels).items():
        reps[label] = min(members, key=lambda idx: _energy_key(energies[idx]))
    return reps


def renumber_clusters_by_representative_energy(labels, reps, energies):
    ordered = sorted(reps, key=lambda label: _energy_key(energies[reps[label]]))
    mapping = {old: new for new, old in enumerate(ordered, start=1)}
    new_labels = np.asarray([mapping[int(x)] for x in labels], dtype=int)
    new_reps = {mapping[old]: idx for old, idx in reps.items()}
    return new_labels, new_reps


def diversity_distance_matrix(ring_matrices, representative_indices):
    """Normalized multi-ring distance among basin representatives.

    Each target ring is normalized by its mean pairwise distance among basin
    representatives. The molecule-level diversity distance is max across rings.
    """
    reps = list(representative_indices)
    n = len(reps)
    if n == 0:
        return np.zeros((0, 0), dtype=float), []
    if n == 1:
        return np.zeros((1, 1), dtype=float), [1.0] * len(ring_matrices)

    normalized = []
    scales = []
    for matrix in ring_matrices:
        values = [matrix[reps[i], reps[j]] for i in range(n) for j in range(i + 1, n)]
        scale = float(np.mean(values)) if values else 0.0
        if not np.isfinite(scale) or scale <= 1.0e-12:
            scale = 1.0
        scales.append(scale)
        normalized.append(matrix[np.ix_(reps, reps)] / scale)

    div_matrix = np.maximum.reduce(normalized) if normalized else np.zeros((n, n))
    return div_matrix, scales


def select_representatives(reps, energies, ring_matrices,
                           max_states=5, method="diversity"):
    """Select basin representatives in final CONF order."""
    candidates = list(reps.values())
    candidates.sort(key=lambda idx: _energy_key(energies[idx]))

    if len(candidates) <= max_states:
        return candidates, None, None

    if method == "uff":
        return candidates[:max_states], None, None

    if method != "diversity":
        raise ValueError(f"Unknown selection method: {method}")

    # Diversity matrix is indexed by candidate position, not conformer index.
    div_matrix, scales = diversity_distance_matrix(ring_matrices, candidates)
    candidate_pos = {idx: pos for pos, idx in enumerate(candidates)}

    selected = [candidates[0]]  # lowest UFF anchor
    remaining = set(candidates[1:])

    while remaining and len(selected) < max_states:
        def diversity_key(idx):
            i = candidate_pos[idx]
            nearest_selected = min(
                div_matrix[i, candidate_pos[s]] for s in selected
            )
            # Exact tie only: lower UFF energy wins.
            return (nearest_selected, -energies[idx])

        chosen = max(remaining, key=diversity_key)
        selected.append(chosen)
        remaining.remove(chosen)

    return selected, div_matrix, scales


# -----------------------------------------------------------------------------
# Core module API
# -----------------------------------------------------------------------------


def generate_ring_conf_states(
    mol,
    num_confs=30,
    uff_iters=300,
    seed=1234,
    descriptor="plane",
    plane_cutoff=0.15,
    torsion_cutoff=15.0,
    max_states=5,
    selection="diversity",
    min_ring_size=6,
    min_flexible_atoms=2,
    stereo_qc=False,
    use_symmetry=True,
    return_details=False,
    conf_generation_timeout=10,
):
    """Generate selected ring-CONF states from one fixed stereoisomer.

    Parameters
    ----------
    mol : RDKit Mol
        One EZRS-resolved molecule. It may or may not already contain 3D coords.

    Returns
    -------
    list[Mol]
        Selected H-added 3D molecules in final CONF order.

    If return_details=True, returns (selected_mols, details).
    """
    if max_states < 1:
        raise ValueError("max_states must be >= 1")

    base = Chem.RemoveHs(Chem.Mol(mol))
    Chem.AssignStereochemistry(base, cleanIt=True, force=True)
    target_rings = find_target_rings(
        base,
        min_ring_size=min_ring_size,
        min_flexible_atoms=min_flexible_atoms,
    )

    # No ring-CONF problem: preserve/use a single normal 3D embedding.
    if not target_rings:
        one = _embed_single_if_needed(base, seed, conf_generation_timeout)
        one.SetProp("CONF_ID", "1")
        one.SetProp("CONF_STATE", "1")
        details = {
            "target_rings": [],
            "records": [{"conf_id": "1", "energy": math.nan, "basin": 1}],
            "labels": np.asarray([1], dtype=int),
            "reps": {1: 0},
            "selected": [0],
            "descriptor": descriptor,
            "cutoff": plane_cutoff if descriptor == "plane" else torsion_cutoff,
            "selection": selection,
            "max_states": max_states,
            "skipped_ring_enumeration": True,
            "sampling": None,
            "ring_matrices": [],
            "cluster_distance_matrix": None,
            "diversity_distance_matrix": None,
            "diversity_scales": None,
            "use_symmetry": bool(use_symmetry),
            "ring_symmetry_sequences": [],
        }
        return ([one], details) if return_details else [one]

    mols, sampling = sample_conformers(
        base,
        num_confs=num_confs,
        seed=seed,
        uff_iters=uff_iters,
        stereo_qc=stereo_qc,
        conf_generation_timeout=conf_generation_timeout,
    )

    records = []
    for i, one in enumerate(mols, start=1):
        conf_id = one.GetProp("CONF_ID") if one.HasProp("CONF_ID") else str(i)
        energy = float(one.GetProp("UFF_ENERGY")) if one.HasProp("UFF_ENERGY") else math.nan
        records.append({"conf_id": conf_id, "energy": energy})

    ring_sequences = target_ring_symmetry_sequences(
        base, target_rings, use_symmetry=use_symmetry
    )
    descriptors = build_ring_descriptor_variants(mols, ring_sequences, descriptor)
    ring_matrices = pairwise_ring_distance_matrices(descriptors, descriptor)
    cluster_matrix = max_ring_distance_matrix(ring_matrices)

    cutoff = plane_cutoff if descriptor == "plane" else torsion_cutoff
    labels = cutoff_cluster(cluster_matrix, cutoff)
    energies = [record["energy"] for record in records]
    reps = cluster_representatives(labels, energies)
    labels, reps = renumber_clusters_by_representative_energy(labels, reps, energies)

    for idx, label in enumerate(labels):
        records[idx]["basin"] = int(label)

    selected, div_matrix, div_scales = select_representatives(
        reps,
        energies,
        ring_matrices,
        max_states=max_states,
        method=selection,
    )

    selected_mols = []
    for state_id, idx in enumerate(selected, start=1):
        one = Chem.Mol(mols[idx])
        one.SetProp("CONF_STATE", str(state_id))
        one.SetProp("BASIN_ID", str(records[idx]["basin"]))
        one.SetProp("DESCRIPTOR", descriptor)
        one.SetProp("SELECTION_METHOD", selection)
        selected_mols.append(one)

    details = {
        "target_rings": target_rings,
        "records": records,
        "labels": labels,
        "reps": reps,
        "selected": selected,
        "descriptor": descriptor,
        "cutoff": cutoff,
        "selection": selection,
        "max_states": max_states,
        "skipped_ring_enumeration": False,
        "sampling": sampling,
        "ring_matrices": ring_matrices,
        "cluster_distance_matrix": cluster_matrix,
        "diversity_distance_matrix": div_matrix,
        "diversity_scales": div_scales,
        "use_symmetry": bool(use_symmetry),
        "ring_symmetry_sequences": ring_sequences,
        "mols": mols,
    }
    return (selected_mols, details) if return_details else selected_mols


# -----------------------------------------------------------------------------
# Debug file I/O
# -----------------------------------------------------------------------------


def load_saved_conformers(input_sdf):
    supplier = Chem.SDMolSupplier(str(input_sdf), removeHs=False)
    mols = [mol for mol in supplier if mol is not None]
    if not mols:
        raise RuntimeError(f"No readable molecules in {input_sdf}")
    return mols


def analyze_conformer_mols(
    mols,
    descriptor="plane",
    plane_cutoff=0.15,
    torsion_cutoff=15.0,
    max_states=5,
    selection="diversity",
    min_ring_size=6,
    min_flexible_atoms=2,
    use_symmetry=True,
):
    """Analyze already generated single-conformer molecules."""
    if not mols:
        raise ValueError("No conformers supplied")

    base = Chem.RemoveHs(Chem.Mol(mols[0]))
    Chem.AssignStereochemistry(base, cleanIt=True, force=True)
    target_rings = find_target_rings(
        base,
        min_ring_size=min_ring_size,
        min_flexible_atoms=min_flexible_atoms,
    )

    records = []
    for i, one in enumerate(mols, start=1):
        conf_id = one.GetProp("CONF_ID") if one.HasProp("CONF_ID") else str(i)
        energy = float(one.GetProp("UFF_ENERGY")) if one.HasProp("UFF_ENERGY") else math.nan
        records.append({"conf_id": conf_id, "energy": energy})

    if not target_rings:
        # Debug analysis of a pre-generated file: keep one state only.
        idx = min(range(len(mols)), key=lambda i: _energy_key(records[i]["energy"]))
        records[idx]["basin"] = 1
        return {
            "mols": mols,
            "records": records,
            "target_rings": [],
            "descriptor": descriptor,
            "cutoff": plane_cutoff if descriptor == "plane" else torsion_cutoff,
            "labels": np.asarray([1 if i == idx else 0 for i in range(len(mols))]),
            "reps": {1: idx},
            "selected": [idx],
            "selection": selection,
            "max_states": max_states,
            "ring_matrices": [],
            "cluster_distance_matrix": None,
            "diversity_distance_matrix": None,
            "diversity_scales": None,
            "use_symmetry": bool(use_symmetry),
            "ring_symmetry_sequences": [],
            "skipped_ring_enumeration": True,
        }

    ring_sequences = target_ring_symmetry_sequences(
        base, target_rings, use_symmetry=use_symmetry
    )
    descriptors = build_ring_descriptor_variants(mols, ring_sequences, descriptor)
    ring_matrices = pairwise_ring_distance_matrices(descriptors, descriptor)
    cluster_matrix = max_ring_distance_matrix(ring_matrices)
    cutoff = plane_cutoff if descriptor == "plane" else torsion_cutoff
    labels = cutoff_cluster(cluster_matrix, cutoff)

    energies = [record["energy"] for record in records]
    reps = cluster_representatives(labels, energies)
    labels, reps = renumber_clusters_by_representative_energy(labels, reps, energies)
    for idx, label in enumerate(labels):
        records[idx]["basin"] = int(label)

    selected, div_matrix, div_scales = select_representatives(
        reps, energies, ring_matrices, max_states=max_states, method=selection
    )

    return {
        "mols": mols,
        "records": records,
        "target_rings": target_rings,
        "descriptor": descriptor,
        "cutoff": cutoff,
        "labels": labels,
        "reps": reps,
        "selected": selected,
        "selection": selection,
        "max_states": max_states,
        "ring_matrices": ring_matrices,
        "cluster_distance_matrix": cluster_matrix,
        "diversity_distance_matrix": div_matrix,
        "diversity_scales": div_scales,
        "use_symmetry": bool(use_symmetry),
        "ring_symmetry_sequences": ring_sequences,
        "skipped_ring_enumeration": False,
    }


def write_distance_csv(path, records, matrix, column_name):
    if matrix is None:
        return
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["conf_i", "conf_j", column_name])
        for i in range(len(records)):
            for j in range(i + 1, len(records)):
                writer.writerow([
                    records[i]["conf_id"],
                    records[j]["conf_id"],
                    f"{matrix[i, j]:.8f}",
                ])


def write_scan_csv(path, distance_matrix, cutoffs):
    if distance_matrix is None:
        return
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["cutoff", "n_clusters"])
        for cutoff in cutoffs:
            labels = cutoff_cluster(distance_matrix, cutoff)
            writer.writerow([f"{cutoff:.6f}", len(set(labels))])


def write_ring_csv(path, target_rings):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "target_ring", "symmsssr_ring", "ring_size",
            "ring_atoms_1based", "flexible_atoms_1based",
        ])
        for target_id, ring in enumerate(target_rings, start=1):
            writer.writerow([
                target_id,
                ring["ring_id"],
                len(ring["atoms"]),
                ",".join(str(i + 1) for i in ring["atoms"]),
                ",".join(str(i + 1) for i in ring["flexible_atoms"]),
            ])


def _pdb_atom_and_conect_lines(mol):
    block = Chem.MolToPDBBlock(mol, flavor=4)
    atom_lines = []
    conect_lines = []
    for line in block.splitlines():
        if line.startswith("CONECT"):
            conect_lines.append(line)
        elif line.startswith("END") or line.startswith("MODEL") or line.startswith("ENDMDL"):
            continue
        else:
            atom_lines.append(line)
    return atom_lines, conect_lines


def write_multimodel_pdb(path, indices, records, mols, label):
    """Debug output: energy-sorted multi-MODEL PDB."""
    indices = sorted(indices, key=lambda idx: _energy_key(records[idx]["energy"]))
    if not indices:
        return

    first_conect = None
    with open(path, "w") as f:
        for model_id, idx in enumerate(indices, start=1):
            record = records[idx]
            atom_lines, conect_lines = _pdb_atom_and_conect_lines(mols[idx])
            if first_conect is None:
                first_conect = conect_lines
            f.write(
                f"REMARK {label} {model_id} CONF_ID {record['conf_id']} "
                f"BASIN {record.get('basin', 0)} UFF_ENERGY {record['energy']:.8f}\n"
            )
            f.write(f"MODEL     {model_id:4d}\n")
            for line in atom_lines:
                f.write(line + "\n")
            f.write("ENDMDL\n")

        for line in first_conect or []:
            f.write(line + "\n")
        f.write("END\n")


def write_selected_states(output_prefix, result):
    descriptor = result["descriptor"]
    selection = result["selection"]
    selected = result["selected"]
    records = result["records"]
    mols = result["mols"]

    outdir = Path(f"{output_prefix}_{descriptor}_selected")
    outdir.mkdir(parents=True, exist_ok=True)
    manifest = outdir / "selected_manifest.csv"

    with open(manifest, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "conf_state", "conf_id", "uff_energy", "basin",
            "selection_method", "sdf_file", "pdb_file",
        ])

        for state_id, idx in enumerate(selected, start=1):
            record = records[idx]
            one = Chem.Mol(mols[idx])
            one.SetProp("CONF_STATE", str(state_id))
            one.SetProp("CONF_ID", str(record["conf_id"]))
            one.SetProp("UFF_ENERGY", f"{record['energy']:.8f}")
            one.SetProp("BASIN_ID", str(record.get("basin", 1)))
            one.SetProp("DESCRIPTOR", descriptor)
            one.SetProp("SELECTION_METHOD", selection)

            sdf_path = outdir / f"conf_{state_id:02d}.sdf"
            sw = Chem.SDWriter(str(sdf_path))
            sw.write(one)
            sw.close()

            pdb_path = outdir / f"conf_{state_id:02d}.pdb"
            block = Chem.MolToPDBBlock(one, flavor=4)
            with open(pdb_path, "w") as pf:
                pf.write(
                    f"REMARK CONF_STATE {state_id} CONF_ID {record['conf_id']} "
                    f"BASIN {record.get('basin', 1)} UFF_ENERGY {record['energy']:.8f}\n"
                )
                pf.write(block)

            writer.writerow([
                state_id,
                record["conf_id"],
                f"{record['energy']:.8f}",
                record.get("basin", 1),
                selection,
                sdf_path.name,
                pdb_path.name,
            ])

    return outdir, manifest


def write_debug_outputs(result, output_prefix="ring_conf", write_all=False):
    """Write debug CSV/PDB files. Not used by tether_dock.py."""
    descriptor = result["descriptor"]
    ring_csv = Path(f"{output_prefix}_rings.csv")
    cluster_csv = Path(f"{output_prefix}_clusters.csv")
    distance_csv = Path(f"{output_prefix}_{descriptor}_distances.csv")
    scan_csv = Path(f"{output_prefix}_{descriptor}_cutoff_scan.csv")

    write_ring_csv(ring_csv, result["target_rings"])

    members = cluster_members(result["labels"]) if result["target_rings"] else {1: result["selected"]}
    with open(cluster_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "basin", "representative_conf_id", "representative_uff_energy",
            "cluster_size", "selected",
        ])
        selected_set = set(result["selected"])
        for basin in sorted(result["reps"]):
            idx = result["reps"][basin]
            writer.writerow([
                basin,
                result["records"][idx]["conf_id"],
                f"{result['records'][idx]['energy']:.8f}",
                len(members.get(basin, [idx])),
                "yes" if idx in selected_set else "no",
            ])

    unit = "A" if descriptor == "plane" else "deg"
    write_distance_csv(
        distance_csv,
        result["records"],
        result["cluster_distance_matrix"],
        f"molecule_{descriptor}_max_ring_rms_{unit}",
    )

    if descriptor == "plane":
        cutoffs = np.arange(0.025, 0.501, 0.025)
    else:
        cutoffs = np.arange(2.5, 60.1, 2.5)
    write_scan_csv(scan_csv, result["cluster_distance_matrix"], cutoffs)

    selected_dir, selected_manifest = write_selected_states(output_prefix, result)
    files = [ring_csv, cluster_csv, selected_manifest]
    if result["cluster_distance_matrix"] is not None:
        files.extend([distance_csv, scan_csv])

    if write_all:
        all_pdb = Path(f"{output_prefix}_{descriptor}_all_conformers.pdb")
        basin_pdb = Path(f"{output_prefix}_{descriptor}_basin_representatives.pdb")
        write_multimodel_pdb(
            all_pdb,
            range(len(result["records"])),
            result["records"],
            result["mols"],
            "CONFORMER",
        )
        write_multimodel_pdb(
            basin_pdb,
            list(result["reps"].values()),
            result["records"],
            result["mols"],
            "BASIN_REP",
        )
        files.extend([all_pdb, basin_pdb])

    return files, selected_dir


# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------


def build_parser():
    parser = argparse.ArgumentParser(
        description="Ring-CONF generation/selection for TetherDockKit tether docking"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_gen = sub.add_parser("generate", help="generate/relax conformers and save SDF")
    p_gen.add_argument("smiles")
    p_gen.add_argument("output_sdf")
    p_gen.add_argument("--num-confs", type=int, default=30)
    p_gen.add_argument("--conf-generation-timeout", type=int, default=10,
                       help="Total ETKDG seconds per call; 0 disables timeout")
    p_gen.add_argument("--uff-iters", type=int, default=300)
    p_gen.add_argument("--seed", type=int, default=1234)
    p_gen.add_argument("--stereo-qc", action="store_true", help="enable 3D stereo QC")

    p_ana = sub.add_parser("analyze", help="analyze a saved conformer SDF")
    p_ana.add_argument("input_sdf")
    _add_analysis_args(p_ana)

    p_run = sub.add_parser("run", help="generate and analyze directly from SMILES")
    p_run.add_argument("smiles")
    p_run.add_argument("--num-confs", type=int, default=30)
    p_run.add_argument("--conf-generation-timeout", type=int, default=10,
                       help="Total ETKDG seconds per call; 0 disables timeout")
    p_run.add_argument("--uff-iters", type=int, default=300)
    p_run.add_argument("--seed", type=int, default=1234)
    p_run.add_argument("--stereo-qc", action="store_true", help="enable 3D stereo QC")
    _add_analysis_args(p_run)

    return parser


def _add_analysis_args(parser):
    parser.add_argument("--output-prefix", default="ring_conf")
    parser.add_argument("--descriptor", choices=("plane", "torsion"), default="plane")
    parser.add_argument("--plane-cutoff", type=float, default=0.15)
    parser.add_argument("--torsion-cutoff", type=float, default=15.0)
    parser.add_argument("--max-states", type=int, default=5)
    parser.add_argument("--selection", choices=("diversity", "uff"), default="diversity")
    parser.add_argument("--min-ring-size", type=int, default=6)
    parser.add_argument("--min-flexible-atoms", type=int, default=2)
    parser.add_argument("--write-all", action="store_true")
    parser.add_argument(
        "--no-symmetry", action="store_true",
        help="disable whole-molecule symmetry reduction of ring atom mappings",
    )


def _print_analysis(result):
    if result["target_rings"]:
        print("Target rings:")
        for target_id, ring in enumerate(result["target_rings"], start=1):
            atoms = ",".join(str(i + 1) for i in ring["atoms"])
            flex = ",".join(str(i + 1) for i in ring["flexible_atoms"])
            print(f"  {target_id}: size={len(ring['atoms'])} atoms={atoms} flexible={flex}")
        if result.get("ring_symmetry_sequences"):
            counts = ", ".join(
                f"r{i+1}={len(seq)}"
                for i, seq in enumerate(result["ring_symmetry_sequences"])
            )
            mode = "on" if result.get("use_symmetry", True) else "off"
            print(f"Symmetry mappings : {counts} ({mode})")
    else:
        print("Target rings      : none (ring-CONF enumeration skipped)")

    print(f"Loaded conformers : {len(result['records'])}")
    print(f"Descriptor        : {result['descriptor']}")
    if result["descriptor"] == "plane":
        print(f"Clustering cutoff : {result['cutoff']:.3f} A RMS")
    else:
        print(f"Clustering cutoff : {result['cutoff']:.1f} deg RMS")
    print(f"Detected basins   : {len(result['reps'])}")

    print("Basin representatives (UFF energy order):")
    rep_items = sorted(
        result["reps"].items(),
        key=lambda item: _energy_key(result["records"][item[1]]["energy"]),
    )
    for basin, idx in rep_items:
        rec = result["records"][idx]
        print(f"  basin {basin}: conf{rec['conf_id']} E={rec['energy']:.4f}")

    if result.get("diversity_scales") is not None:
        scales = ", ".join(f"r{i+1}={x:.4f}" for i, x in enumerate(result["diversity_scales"]))
        print(f"Diversity scales  : {scales}")

    print(f"Selection         : {result['selection']}")
    print(f"Selected states   : {len(result['selected'])}/{result['max_states']}")
    print("Selected CONF states:")
    for state_id, idx in enumerate(result["selected"], start=1):
        rec = result["records"][idx]
        print(
            f"  {state_id}: conf{rec['conf_id']} "
            f"basin={rec.get('basin', 1)} E={rec['energy']:.4f}"
        )


def main():
    args = build_parser().parse_args()

    if args.command == "generate":
        timing = generate_conformers(
            args.smiles,
            Path(args.output_sdf),
            num_confs=args.num_confs,
            seed=args.seed,
            uff_iters=args.uff_iters,
            stereo_qc=args.stereo_qc,
            conf_generation_timeout=args.conf_generation_timeout,
        )
        print(f"Requested conformers: {timing['requested_confs']}")
        print(f"Generated conformers: {timing['generated_confs']}")
        print(f"Accepted conformers : {timing['accepted_confs']}")
        print(f"Stereo QC rejected  : {timing['stereo_rejected']}")
        print(f"UFF max iterations  : {timing['uff_iters']}")
        print(f"Embedding time      : {timing['embed_seconds']:.3f} s")
        print(f"UFF time            : {timing['uff_seconds']:.3f} s")
        print(f"Total time          : {timing['total_seconds']:.3f} s")
        print(f"Output SDF          : {args.output_sdf}")
        return

    if args.max_states < 1:
        raise ValueError("--max-states must be >= 1")

    if args.command == "analyze":
        mols = load_saved_conformers(Path(args.input_sdf))
        result = analyze_conformer_mols(
            mols,
            descriptor=args.descriptor,
            plane_cutoff=args.plane_cutoff,
            torsion_cutoff=args.torsion_cutoff,
            max_states=args.max_states,
            selection=args.selection,
            min_ring_size=args.min_ring_size,
            min_flexible_atoms=args.min_flexible_atoms,
            use_symmetry=not args.no_symmetry,
        )
    else:  # run
        mol = Chem.MolFromSmiles(args.smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES: {args.smiles}")
        _, result = generate_ring_conf_states(
            mol,
            num_confs=args.num_confs,
            uff_iters=args.uff_iters,
            seed=args.seed,
            descriptor=args.descriptor,
            plane_cutoff=args.plane_cutoff,
            torsion_cutoff=args.torsion_cutoff,
            max_states=args.max_states,
            selection=args.selection,
            min_ring_size=args.min_ring_size,
            min_flexible_atoms=args.min_flexible_atoms,
            stereo_qc=args.stereo_qc,
            conf_generation_timeout=args.conf_generation_timeout,
            use_symmetry=not args.no_symmetry,
            return_details=True,
        )
        if result.get("sampling"):
            s = result["sampling"]
            print(f"Requested conformers: {s['requested_confs']}")
            print(f"Generated conformers: {s['generated_confs']}")
            print(f"Accepted conformers : {s['accepted_confs']}")
            print(f"Stereo QC rejected  : {s['stereo_rejected']}")

    _print_analysis(result)
    files, selected_dir = write_debug_outputs(
        result,
        output_prefix=args.output_prefix,
        write_all=args.write_all,
    )
    print("Output files:")
    for path in files:
        print(f"  {path}")
    print(f"Selected structures: {selected_dir}/")


if __name__ == "__main__":
    main()
