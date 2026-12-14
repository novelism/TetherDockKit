#!/usr/bin/env python3
from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)


def analyze_product_stereo(mol):
    """Count assigned/unassigned tetrahedral and double-bond stereo elements.

    This is diagnostic metadata only. Filtering/cutoffs belong to the upstream
    product-handling layer, not tether docking.
    """
    probe = Chem.Mol(mol)
    Chem.AssignStereochemistry(probe, cleanIt=True, force=True)
    infos = Chem.FindPotentialStereo(probe, cleanIt=True, flagPossible=True)

    out = {
        "rs_assigned": 0,
        "rs_unassigned": 0,
        "ez_assigned": 0,
        "ez_unassigned": 0,
    }
    for info in infos:
        stereo_type = str(info.type)
        specified = str(info.specified) == "Specified"

        if stereo_type == "Atom_Tetrahedral":
            out["rs_assigned" if specified else "rs_unassigned"] += 1
        elif stereo_type == "Bond_Double":
            out["ez_assigned" if specified else "ez_unassigned"] += 1
    return out


def _enumerate_unassigned_rs_one_pass(mol):
    """BB v2.13-style one-pass enumeration of tetrahedral R/S only."""
    import itertools

    infos = Chem.FindPotentialStereo(mol, cleanIt=True, flagPossible=True)
    centers = [
        int(info.centeredOn)
        for info in infos
        if str(info.type) == "Atom_Tetrahedral"
        and str(info.specified) in {"Unspecified", "Unknown"}
    ]

    if not centers:
        return [Chem.Mol(mol)]

    unique = {}
    for states in itertools.product((0, 1), repeat=len(centers)):
        isomer = Chem.Mol(mol)

        for atom in isomer.GetAtoms():
            if atom.HasProp("_CIPCode"):
                atom.ClearProp("_CIPCode")

        for atom_idx, state in zip(centers, states):
            tag = (
                Chem.ChiralType.CHI_TETRAHEDRAL_CW
                if state == 0
                else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
            )
            isomer.GetAtomWithIdx(atom_idx).SetChiralTag(tag)

        Chem.AssignStereochemistry(isomer, cleanIt=True, force=True)
        smiles = Chem.MolToSmiles(
            isomer, canonical=True, isomericSmiles=True
        )
        unique[smiles] = isomer

    return [unique[smi] for smi in sorted(unique)]


def _enumerate_unassigned_ez_only(mol):
    """Enumerate unspecified double-bond stereo while preserving atom stereo.

    RDKit's EnumerateStereoisomers can enumerate atom and bond stereo together.
    Here it is run after the BB-style one-pass R/S assignment, and results that
    alter atom chiral tags are discarded. This keeps the two logical steps
    separate while using RDKit's robust bond-stereo machinery.
    """
    base = Chem.Mol(mol)
    Chem.AssignStereochemistry(base, cleanIt=True, force=True)
    atom_signature = tuple(
        int(atom.GetChiralTag()) for atom in base.GetAtoms()
    )

    infos = Chem.FindPotentialStereo(base, cleanIt=True, flagPossible=True)
    has_unassigned_ez = any(
        str(info.type) == "Bond_Double"
        and str(info.specified) in {"Unspecified", "Unknown"}
        for info in infos
    )
    if not has_unassigned_ez:
        return [base]

    options = StereoEnumerationOptions(
        tryEmbedding=False,
        onlyUnassigned=True,
        maxIsomers=0,
        unique=True,
    )

    isomers = []
    for isomer in EnumerateStereoisomers(base, options=options):
        isomer = Chem.Mol(isomer)
        Chem.AssignStereochemistry(isomer, cleanIt=True, force=True)

        current_signature = tuple(
            int(atom.GetChiralTag()) for atom in isomer.GetAtoms()
        )
        if current_signature != atom_signature:
            continue

        # StereoEnumerationOptions(unique=True) already performs uniqueness
        # filtering. Do not canonicalize/rebuild the molecule here: preserving
        # the parent atom order is important for tether-core atom indices.
        isomers.append(isomer)

    if not isomers:
        raise ValueError(
            "E/Z enumeration produced no structures without changing "
            "tetrahedral atom stereochemistry"
        )

    return isomers


def enumerate_product_stereoisomers(mol):
    """Enumerate product stereochemistry in two logical steps.

    1. Unspecified tetrahedral R/S: BB v2.13-style one-pass enumeration.
    2. Unspecified E/Z: enumerate double-bond stereo for each R/S result.

    Assigned atom/bond stereochemistry is preserved. No tryEmbedding filter is
    used here. Product-level cutoffs belong upstream, so no internal isomer cap
    is applied.
    """
    base = Chem.Mol(mol)
    Chem.AssignStereochemistry(base, cleanIt=True, force=True)

    isomers = []
    for rs_isomer in _enumerate_unassigned_rs_one_pass(base):
        isomers.extend(_enumerate_unassigned_ez_only(rs_isomer))

    if not isomers:
        isomers = [base]

    # The user-visible SMILES intentionally preserves RDKit atom order.
    # Canonical isomeric SMILES is used only where an internal uniqueness key
    # is actually required (currently the direct R/S enumeration above).
    return [
        (
            idx,
            Chem.MolToSmiles(
                isomer, canonical=False, isomericSmiles=True
            ),
            isomer,
        )
        for idx, isomer in enumerate(isomers, start=1)
    ]


def enumerate_ezrs(mol, mol_id="molid"):
    """Enumerate unspecified product R/S and E/Z states.

    Returns a deterministic list of dictionaries. The molecule ID includes the
    EZRS enumeration index, e.g. ``M19843_EZRS1``. Assigned stereochemistry is
    preserved.
    """
    variants = []
    for ezrs_idx, smiles, stereo_mol in enumerate_product_stereoisomers(mol):
        variants.append({
            "mol_id": "%s_EZRS%d" % (mol_id, ezrs_idx),
            "ezrs_idx": ezrs_idx,
            "smiles": smiles,
            "mol": stereo_mol,
        })
    return variants


def _build_parser():
    import argparse
    parser = argparse.ArgumentParser(
        description="Inspect TetherDockKit EZRS stereochemistry enumeration."
    )
    parser.add_argument("smiles", help="Input SMILES")
    parser.add_argument("-m", "--mol-id", default="molid", help="Molecule ID")
    return parser


def main():
    parser = _build_parser()
    args = parser.parse_args()
    mol = Chem.MolFromSmiles(args.smiles)
    if mol is None:
        parser.error("invalid SMILES")

    analysis = analyze_product_stereo(mol)
    print("Stereo analysis")
    print("R/S assigned   : %d" % analysis["rs_assigned"])
    print("R/S unassigned : %d" % analysis["rs_unassigned"])
    print("E/Z assigned   : %d" % analysis["ez_assigned"])
    print("E/Z unassigned : %d" % analysis["ez_unassigned"])
    print()

    variants = enumerate_ezrs(mol, mol_id=args.mol_id)
    print("EZRS variants: %d" % len(variants))
    for variant in variants:
        print(
            "EZRS%d  %s  %s"
            % (variant["ezrs_idx"], variant["mol_id"], variant["smiles"])
        )


if __name__ == "__main__":
    main()
