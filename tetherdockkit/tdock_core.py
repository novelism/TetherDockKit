from rdkit import Chem
from rdkit.Chem import AllChem


def prep_ref_mol_simple(smi, m_ref, match_idx=None):
    """
    Generate a 3D conformer for a query molecule (SMILES) by embedding it
    onto a reference molecule using substructure matching.

    Parameters
    ----------
    smi : str
        SMILES string of the query molecule.
    m_ref : rdkit.Chem.Mol
        Reference molecule containing 3D coordinates (must have a conformer).
    match_idx : int or None, optional
        If multiple substructure matches are found, select which match to use.
        If None and multiple matches exist, the function returns False.

    Returns
    -------
    success : bool
        True if embedding succeeded, False otherwise.
    match_list : list of tuple
        All substructure match index tuples found in the reference molecule.
    mol_embedded : rdkit.Chem.Mol or None
        Hydrogen-added query molecule with embedded 3D conformer
        aligned to the reference coordinates. None if failed.
    """
    m = Chem.MolFromSmiles(smi)
    match_list = m_ref.GetSubstructMatches(m)
    num_match = len(match_list)
    if num_match == 1:
        match = match_list[0]
    elif num_match > 1:
        if match_idx is None:
            return False, match_list, None
        else:
            match = match_list[match_idx]
    else:
        return False, match_list, None

    m_h = Chem.AddHs(m)
    conf_ref = m_ref.GetConformer()
#    positions_ref = conf_ref.GetPositions()
    num_atoms = len(match)

    coordmap = dict()
    for i in range(num_atoms):
        idx_m = i
        idx_ref = match[i]
        coordmap[idx_m] = conf_ref.GetAtomPosition(idx_ref)
    cids = AllChem.EmbedMultipleConfs(m_h, numConfs=1, numThreads=1,
                                      clearConfs=False,
                                      useRandomCoords=True,
                                      coordMap=coordmap)

    return True, match_list, m_h


