import math
import os
from collections import defaultdict

from rdkit import Chem

def mol_to_rdock_sdf_text(mol):
    """Produce V2000 SD text with formal charges also in atom charge-code fields.

    RDKit emits charges in M  CHG; older rDock reads the atom block instead.
    Preserve M  CHG and explicitly mirror all representable formal charges.
    """
    charge_codes = {0: 0, 1: 3, 2: 2, 3: 1, -1: 5, -2: 6, -3: 7}
    text = Chem.SDWriter.GetText(mol, kekulize=True, force_v3000=False)
    lines = text.splitlines(keepends=True)
    if len(lines) < 5 or "V2000" not in lines[3]:
        raise ValueError("rDock requires a V2000 SDF atom block")
    atom_count = int(lines[3][0:3])
    if atom_count != mol.GetNumAtoms():
        raise ValueError("V2000 atom count differs from RDKit molecule")
    for atom in mol.GetAtoms():
        charge = atom.GetFormalCharge()
        if charge not in charge_codes:
            raise ValueError("Unrepresentable V2000 charge %d for atom %d" %
                             (charge, atom.GetIdx()))
        line_idx = 4 + atom.GetIdx()
        line = lines[line_idx]
        if len(line) < 42 or line[31:34].strip() != atom.GetSymbol():
            raise ValueError("V2000 atom block mismatch at atom %d" % atom.GetIdx())
        lines[line_idx] = line[:36] + "%3d" % charge_codes[charge] + line[39:]
    return "".join(lines)



def read_pdbqt_file(pdbqt_file):
    model_dict = {}
    model_num = 0
    with open(pdbqt_file) as fp:
        lines = fp.readlines()

    for line in lines:
        if line[0:6] == "MODEL ":
            model_num = int(line[6:].strip())
        if model_num not in model_dict:
            model_dict[model_num] = {"REMARK": [], "HETATM": {}}

        if line[0:6] == "REMARK":
            model_dict[model_num]["REMARK"].append(line)
        if line[0:6] in {"HETATM", "ATOM  "}:
            atom_name = line[12:16]
            pos = line[30:54]
            atom_name = atom_name.strip()
            if atom_name in model_dict[model_num]["HETATM"]:
                raise ValueError("duplicate PDBQT atom name: %r" % atom_name)
            model_dict[model_num]["HETATM"][atom_name] = pos

    return model_dict


def read_ref_pdb_ligand(pdb_file):
    with open(pdb_file) as fp:
        lines = fp.readlines()

    model_dict = {}
    atom_dict = {}
    conect_dict = {}
    model_id = 1

    for line in lines:
        if line[0:6] == "MODEL ":
            model_id = int(line[6:].strip())
            atom_dict = {}
            conect_dict = {}

        if line[0:6] == "HETATM":
            atom_num = int(line[6:11])
            atom_dict[atom_num] = line

        if line[0:6] == "CONECT":
            conect_list = []
            for i in range(8):
                ini = i * 5 + 6
                fin = (i + 1) * 5 + 6
                atom_num = line[ini:fin].strip()
                if atom_num:
                    conect_list.append(int(atom_num))
            if conect_list:
                conect_idx = conect_list[0]
                conect_dict.setdefault(conect_idx, [])
                conect_dict[conect_idx].extend(conect_list[1:])

        if line[0:6] == "ENDMDL":
            model_dict[model_id] = (atom_dict, conect_dict)

    if not model_dict:
        model_dict[1] = (atom_dict, conect_dict)
    return model_dict


def write_pdb_one_ref(model, ref_atom_dict, ref_conect_dict):
    total_line_out = ""

    for line in model["REMARK"]:
        total_line_out += line

    coor_dict = model["HETATM"]
    total_atom_list = []

    for atom_num in ref_atom_dict:
        atom_line = ref_atom_dict[atom_num]
        atom_name = atom_line[12:16].strip()
        if atom_name in coor_dict:
            total_atom_list.append(atom_num)
            total_line_out += "%s%s%s" % (
                atom_line[:30], coor_dict[atom_name], atom_line[54:]
            )

    for atom_num in ref_conect_dict:
        if atom_num not in total_atom_list:
            continue

        ans2 = [an for an in ref_conect_dict[atom_num]
                if an in total_atom_list]
        line_out = ""
        for i_con, connected_atom in enumerate(ans2):
            if i_con % 4 == 0:
                line_out += "CONECT%5d" % atom_num
            line_out += "%5d" % connected_atom
            if i_con % 4 == 3:
                line_out += "\n"

        if not line_out.strip():
            continue
        if line_out[-1] != "\n":
            line_out += "\n"
        total_line_out += line_out

    return total_line_out


def prepare_atom_names(mol):
    """Keep input heavy names; only rename H if names are not unique.

    RDKit supplies names for atoms without PDB residue information. Store them
    on the Mol so that the name is not inferred again after docking.
    """
    lines = [line for line in Chem.MolToPDBBlock(mol, flavor=4).splitlines()
             if line[:6] in {"ATOM  ", "HETATM"}]
    if len(lines) != mol.GetNumAtoms():
        raise ValueError("PDB atom count mismatch")
    names = [line[12:16].strip() for line in lines]
    heavy_names = [names[a.GetIdx()] for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    if not all(heavy_names) or len(set(heavy_names)) != len(heavy_names):
        raise ValueError("missing or duplicate heavy atom name in PDB")
    rename_h = not all(names) or len(set(names)) != len(names)
    used = set(heavy_names)
    h_number = 0
    for atom, line in zip(mol.GetAtoms(), lines):
        name = line[12:16]
        if rename_h and atom.GetAtomicNum() == 1:
            while True:
                h_number += 1
                new_name = "H%d" % h_number
                if new_name not in used:
                    break
            if len(new_name) > 4:
                raise ValueError("too many hydrogens for unique PDB names")
            used.add(new_name)
            name = new_name.ljust(4) if len(new_name) == 4 else (" " + new_name).ljust(4)
        info = atom.GetPDBResidueInfo()
        if info is None:
            atom.SetMonomerInfo(Chem.AtomPDBResidueInfo(
                name, atom.GetIdx() + 1, residueName=line[17:20],
                residueNumber=int(line[22:26]), chainId=line[21:22],
                isHeteroAtom=line[:6] == "HETATM"))
        elif info.GetName() != name:
            info.SetName(name)


def _atom_names(mol):
    names = [atom.GetPDBResidueInfo().GetName().strip() for atom in mol.GetAtoms()]
    if not all(names) or len(set(names)) != len(names):
        raise ValueError("missing or duplicate internal atom name")
    return names


def _heavy_atoms_and_hydrogens(mol):
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    heavy_index = {idx: i for i, idx in enumerate(heavy)}
    hydrogens = defaultdict(list)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 1:
            continue
        neighbors = atom.GetNeighbors()
        if len(neighbors) != 1 or neighbors[0].GetIdx() not in heavy_index:
            raise ValueError("hydrogen must have one heavy atom parent")
        key = (heavy_index[neighbors[0].GetIdx()], atom.GetIsotope())
        hydrogens[key].append(atom.GetIdx())
    return heavy, heavy_index, hydrogens


def _heavy_signature(mol):
    heavy, index, _ = _heavy_atoms_and_hydrogens(mol)
    atoms = [(a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge(),
              a.GetIsAromatic(), a.GetTotalNumHs(includeNeighbors=True))
             for a in (mol.GetAtomWithIdx(i) for i in heavy)]
    bonds = sorted((min(index[b.GetBeginAtomIdx()], index[b.GetEndAtomIdx()]),
                    max(index[b.GetBeginAtomIdx()], index[b.GetEndAtomIdx()]),
                    str(b.GetBondType())) for b in mol.GetBonds()
                   if b.GetBeginAtomIdx() in index and b.GetEndAtomIdx() in index)
    return atoms, bonds


def template_atom_indices(mol, template_lines):
    """Map PDBQT names once, and reject missing/duplicate heavy atoms."""
    names = _atom_names(mol)
    by_name = {name: i for i, name in enumerate(names)}
    mapping = {}
    for line in template_lines:
        if line[:6] not in {"ATOM  ", "HETATM"}:
            continue
        name = line[12:16].strip()
        if name in mapping or name not in by_name:
            raise ValueError("duplicate or unknown PDBQT template atom: %r" % name)
        mapping[name] = by_name[name]
    if not set(i for i, a in enumerate(mol.GetAtoms()) if a.GetAtomicNum() != 1).issubset(mapping.values()):
        raise ValueError("PDBQT template is missing heavy atoms")
    return mapping


def restore_rdock_pose(reference, pose, template_indices=None):
    """Keep original chemistry/order/names, transfer coordinates by heavy
    order and H parent. Retained H coordinates take precedence over added H
    when the PDBQT template retains only part of a parent's H group.
    """
    reference_signature = _heavy_signature(reference)
    if reference_signature != _heavy_signature(pose):
        raise ValueError("pose heavy atom order, chemistry or H count differs from input")
    pose_h = Chem.AddHs(pose, addCoords=True)
    if reference_signature != _heavy_signature(pose_h):
        raise ValueError("hydrogen addition changed input chemistry")
    ref_heavy, _, ref_h = _heavy_atoms_and_hydrogens(reference)
    pose_heavy, _, src_h = _heavy_atoms_and_hydrogens(pose_h)
    if {k: len(v) for k, v in ref_h.items()} != {k: len(v) for k, v in src_h.items()}:
        raise ValueError("hydrogen count or parent differs from input")
    # RDKit AddHs appends new atoms; retained source H precede newly added H.
    # Keep the original full atom ordering so CORE indices and shared CONECT
    # remain valid even when the input had interspersed hydrogens.
    preferred = set((template_indices or {}).values())
    pairs = list(zip(ref_heavy, pose_heavy))
    for key, ref_ids in ref_h.items():
        target = sorted(ref_ids, key=lambda i: (i not in preferred, i))
        pairs.extend(zip(target, src_h[key]))
    result = Chem.Mol(reference)
    conf = result.GetConformer()
    src = pose_h.GetConformer()
    for dst_idx, src_idx in pairs:
        pos = src.GetAtomPosition(src_idx)
        if not all(math.isfinite(v) for v in pos):
            raise ValueError("non-finite pose coordinate")
        conf.SetAtomPosition(dst_idx, pos)
    for name in pose.GetPropNames():
        result.SetProp(name, pose.GetProp(name))
    return result


def pdbqt_to_pdb_ref(input_pdbqt_file, tmp_pdb_file, reference, template_indices):
    """Restore a single smina pose on the original chemical graph.

    Remove only H absent from the PDBQT, then add those H with RDKit. Do
    not infer bond orders from the intermediate PDB or re-create retained H.
    """
    models = [model["HETATM"] for model in read_pdbqt_file(input_pdbqt_file).values()
              if model["HETATM"]]
    if len(models) != 1 or set(models[0]) != set(template_indices):
        raise ValueError("smina PDBQT atom names differ from template")
    positions = models[0]
    present = set(template_indices.values())
    subset = Chem.RWMol(reference)
    missing_h = defaultdict(int)
    for atom in reference.GetAtoms():
        idx = atom.GetIdx()
        if idx in present:
            continue
        if atom.GetAtomicNum() != 1 or atom.GetDegree() != 1:
            raise ValueError("smina output missing heavy atom or invalid H")
        if atom.GetIsotope():
            raise ValueError("cannot regenerate removed isotopic hydrogen")
        missing_h[atom.GetNeighbors()[0].GetIdx()] += 1
    for name, idx in template_indices.items():
        field = positions[name]
        xyz = [float(field[i:i+8]) for i in (0, 8, 16)]
        if not all(math.isfinite(v) for v in xyz):
            raise ValueError("non-finite smina coordinate")
        subset.GetConformer().SetAtomPosition(idx, xyz)
    for idx, count in missing_h.items():
        atom = subset.GetAtomWithIdx(idx)
        atom.SetNumExplicitHs(atom.GetNumExplicitHs() + count)
        atom.SetNoImplicit(True)
    for idx in sorted(set(range(reference.GetNumAtoms())) - present, reverse=True):
        subset.RemoveAtom(idx)
    partial = subset.GetMol()
    Chem.SanitizeMol(partial)
    Chem.MolToPDBFile(partial, tmp_pdb_file, flavor=4)
    return restore_rdock_pose(reference, partial, template_indices)


def _pdb_atom_coords_from_mol(mol):
    return {name: "%8.3f%8.3f%8.3f" % tuple(mol.GetConformer().GetAtomPosition(i))
            for i, name in enumerate(_atom_names(mol))}


def _write_pdbqt_with_coords(template_lines, coord_dict, output_pdbqt_file):
    used = set()
    out_lines = []
    for line in template_lines:
        if line[0:6] in {"HETATM", "ATOM  "}:
            atom_name = line[12:16].strip()
            if atom_name not in coord_dict:
                raise ValueError(
                    "PDBQT template atom %r not found in pose coordinates"
                    % atom_name
                )
            line = line[:30] + coord_dict[atom_name] + line[54:]
            used.add(atom_name)
        out_lines.append(line)

    if not used:
        raise ValueError("PDBQT template contains no atoms")

    with open(output_pdbqt_file, "w") as fp:
        fp.writelines(out_lines)


def _set_sdf_properties(mol, result):
    props = {
        "EZRS": result.get("ezrs_idx"),
        "CORE": result.get("core_idx"),
        "CONF": result.get("conf_idx"),
        "RANK": result.get("rank"),
        "SCORE": result.get("dock_score"),
        "SCORE_SOURCE": result.get("score_source"),
        "CORE_RMSD": result.get("rmsd_core"),
        "RMSD_CUTOFF_PASSED": result.get("rmsd_cutoff_passed"),
    }
    if result.get("restraint_distances") is not None:
        props.update({"DISTANCE_%d" % (i+1): d for i,d in enumerate(result["restraint_distances"])})
        props["DISTANCE_CUTOFF_PASSED"] = result.get("distance_cutoff_passed")
        props["CUTOFF_PASSED"] = result.get("cutoff_passed")
    for key, value in props.items():
        if value is not None:
            mol.SetProp(key, str(value), computed=False)


def write_pose_sdf(results, output_sdf_file):
    """Write selected final rDock poses with docking metadata."""
    pose_results = [
        r for r in results
        if r.get("error_code") is None and r.get("mol") is not None
    ]
    if not pose_results:
        return None

    os.makedirs(os.path.dirname(output_sdf_file) or ".", exist_ok=True)
    writer = Chem.SDWriter(output_sdf_file)
    try:
        for result in pose_results:
            mol = Chem.Mol(result["mol"])
            if mol.HasProp("POSE"):
                mol.ClearProp("POSE")
            _set_sdf_properties(mol, result)
            writer.write(mol)
    finally:
        writer.close()
    return output_sdf_file


def write_pose_pdb(results, output_pdb_file, multi_model=False):
    """Write final smina-minimized structures with compact metadata."""
    pose_results = [
        r for r in results
        if r.get("error_code") is None and r.get("mol") is not None
    ]
    if not pose_results:
        return None

    os.makedirs(os.path.dirname(output_pdb_file) or ".", exist_ok=True)

    first_conect = None
    pdb_models = []
    for result in pose_results:
        model_id = result["rank"]
        block = Chem.MolToPDBBlock(result["mol"], flavor=4)
        atom_lines = []
        conect_lines = []
        for line in block.splitlines(True):
            rec = line[0:6]
            if rec in {"ATOM  ", "HETATM"}:
                atom_lines.append(line)
            elif rec == "CONECT":
                conect_lines.append(line)
        if not atom_lines:
            raise ValueError("PDB output contains no ATOM/HETATM records")
        if first_conect is None:
            first_conect = conect_lines
        elif first_conect != conect_lines:
            raise ValueError("PDB models have inconsistent CONECT records")
        pdb_models.append((model_id, result, atom_lines))

    with open(output_pdb_file, "w") as fp:
        smiles = pose_results[0].get("smiles")
        if smiles:
            fp.write("REMARK SMILES %s\n" % smiles)
        for model_id, result, _ in pdb_models:
            fp.write(
                "REMARK MODEL %d EZRS %s CORE %s CONF %s "
                "SCORE %.3f SCORE_SOURCE %s%s%s\n"
                % (
                    model_id,
                    result.get("ezrs_idx", "-"),
                    result.get("core_idx", "-"),
                    result.get("conf_idx", "-"),
                    float(result.get("dock_score")),
                    result.get("score_source") or "-",
                    " CORE_RMSD %.3f" % result["rmsd_core"] if result.get("rmsd_core") is not None else "",
                    "".join(" DISTANCE_%d %.3f" % (i+1,d) for i,d in enumerate(result.get("restraint_distances") or [])) + (" STATUS " + ("PASS" if result.get("cutoff_passed") else "FAIL") if result.get("restraint_distances") is not None else ""),
                )
            )

        if not multi_model and len(pdb_models) == 1 and pdb_models[0][0] == 1:
            fp.writelines(pdb_models[0][2])
        else:
            for model_id, _, atom_lines in pdb_models:
                fp.write("MODEL     %4d\n" % model_id)
                fp.writelines(atom_lines)
                fp.write("ENDMDL\n")
        if first_conect:
            fp.writelines(first_conect)
        fp.write("END\n")
    return output_pdb_file
