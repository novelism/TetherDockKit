import os

from rdkit import Chem

def mol_to_rdock_sdf_text(mol):
    """Produce V2000 SD text with formal charges also in atom charge-code fields.

    RDKit emits charges in M  CHG; older rDock reads the atom block instead.
    Preserve M  CHG and explicitly mirror all representable formal charges.
    """
    charge_codes = {0: 0, 1: 3, 2: 2, 3: 1, -1: 5, -2: 6, -3: 7}
    text = Chem.SDWriter.GetText(mol, force_v3000=False)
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
        atom_name = atom_line[12:16]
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


def pdbqt_to_pdb_ref(input_pdbqt_file, tmp_pdb_file, ref_model):
    ref_atom_dict, ref_conect_dict = ref_model
    model_dict = read_pdbqt_file(input_pdbqt_file)
    model_list = model_dict.keys()
    num_model = len(model_list)

    with open(tmp_pdb_file, "w") as fp_out:
        for model_id in model_list:
            total_line_out = write_pdb_one_ref(
                model_dict[model_id], ref_atom_dict, ref_conect_dict
            )
            if num_model > 1:
                fp_out.write("MODEL %8d\n" % model_id)
            fp_out.write(total_line_out)
            if num_model > 1:
                fp_out.write("ENDMDL\n")
        fp_out.write("END\n")

    m = Chem.MolFromPDBFile(
        tmp_pdb_file, removeHs=True, proximityBonding=False
    )
    if m is None:
        return None
    return Chem.AddHs(m, addCoords=True)


def _pdb_atom_coords_from_mol(mol):
    coord_dict = {}
    pdb_block = Chem.MolToPDBBlock(mol, flavor=4)
    for line in pdb_block.splitlines(True):
        if line[0:6] in {"HETATM", "ATOM  "}:
            atom_name = line[12:16]
            if atom_name in coord_dict:
                raise ValueError("duplicate PDB atom name: %r" % atom_name)
            coord_dict[atom_name] = line[30:54]
    return coord_dict


def _write_pdbqt_with_coords(template_lines, coord_dict, output_pdbqt_file):
    used = set()
    out_lines = []
    for line in template_lines:
        if line[0:6] in {"HETATM", "ATOM  "}:
            atom_name = line[12:16]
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
        pdb_models.append((model_id, result, atom_lines))

    with open(output_pdb_file, "w") as fp:
        smiles = pose_results[0].get("smiles")
        if smiles:
            fp.write("REMARK SMILES %s\n" % smiles)
        for model_id, result, _ in pdb_models:
            fp.write(
                "REMARK MODEL %d EZRS %s CORE %s CONF %s "
                "SCORE %.3f SCORE_SOURCE %s CORE_RMSD %.3f\n"
                % (
                    model_id,
                    result.get("ezrs_idx", "-"),
                    result.get("core_idx", "-"),
                    result.get("conf_idx", "-"),
                    float(result.get("dock_score")),
                    result.get("score_source") or "-",
                    float(result.get("rmsd_core")),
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
