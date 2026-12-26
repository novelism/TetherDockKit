"""NOE input generation and final distance evaluation for a fixed receptor MOL2."""
import math
import os
import re
import tempfile
from pathlib import Path
import numpy as np
from .tdock_io import mol_to_rdock_sdf_text

MODES = {'MIN', 'MAX', 'MEAN'}


def validate_distance_restraints(restraints, size=None):
    if not isinstance(restraints, list) or not restraints:
        raise ValueError('distance_restraints must be a nonempty list')
    for r in restraints:
        if isinstance(r, dict) and 'max_distance' in r:
            raise ValueError('max_distance was renamed to restraint_distance')
        if not isinstance(r, dict) or set(r) - {'ligand_atoms', 'receptor_atoms', 'ligand_mode', 'receptor_mode', 'restraint_distance', 'cutoff_distance'}:
            raise ValueError('invalid distance restraint keys')
        li, ra = r.get('ligand_atoms'), r.get('receptor_atoms')
        if not isinstance(li, list) or not li or any(type(i) is not int or i < 1 or (size is not None and i > size) for i in li) or len(set(li)) != len(li):
            raise ValueError('ligand_atoms must be unique 1-based SMARTS indices')
        if not isinstance(ra, list) or not ra or any(not isinstance(a, str) or not re.fullmatch(r'(?:[^\s,:\[\]()]+:)?[^\s,:\[\]()]+:[^\s,:\[\]()]+', a) for a in ra) or len(set(ra)) != len(ra):
            raise ValueError('receptor_atoms must be unique residue:atom or segment:residue:atom names')
        if any(r.get(k, 'MIN') not in MODES for k in ('ligand_mode', 'receptor_mode')):
            raise ValueError('distance mode must be MIN, MAX or MEAN')
        d = r.get('restraint_distance')
        if type(d) not in (int, float) or not math.isfinite(d) or d <= 0:
            raise ValueError('restraint_distance must be positive and finite')
        cutoff = r.get('cutoff_distance')
        if cutoff is not None and (type(cutoff) not in (int, float) or
                                   not math.isfinite(cutoff) or cutoff < d):
            raise ValueError('cutoff_distance must be finite and >= restraint_distance or null')
    return restraints


def group_distance(rc, lc, rm='MIN', lm='MIN', rw=None, lw=None):
    rc, lc = np.asarray(rc), np.asarray(lc)
    if rm == 'MEAN':
        rc = np.average(rc, axis=0, weights=rw)[None, :]
    if lm == 'MEAN':
        lc = np.average(lc, axis=0, weights=lw)[None, :]
    d = np.linalg.norm(rc[:, None, :] - lc[None, :, :], axis=2)
    d = d.max(axis=1) if lm == 'MAX' else d.min(axis=1)
    return float(d.max() if rm == 'MAX' else d.min())


def _group(names, mode):
    if len(names) == 1:
        return names[0]
    s = ','.join(names)
    return '[' + s + ']' if mode == 'MAX' else '(' + s + ')' if mode == 'MEAN' else s


def _resolve_file(name, subdir='data/receptors'):
    paths = [Path(name), Path(os.environ.get('RBT_HOME', str(Path.home()))) / name]
    if os.environ.get('RBT_ROOT'):
        paths.append(Path(os.environ['RBT_ROOT']) / subdir / name)
    for p in paths:
        if p.is_file():
            return p
    raise ValueError('rDock file not found: ' + name)


def receptor_atoms(prm):
    """Read coordinates and explicit atom names from receptor MOL2, not PDB."""
    text = Path(prm).read_text()
    files = re.findall(r'^\s*RECEPTOR_FILE\s+(\S+)', text, re.M)
    if len(files) != 1 or not files[0].lower().endswith('.mol2'):
        raise ValueError('distance restraint currently requires one MOL2 RECEPTOR_FILE')
    rows, chains, bonds = {}, {}, []
    section = ''
    for line in _resolve_file(files[0]).read_text().splitlines():
        if line.startswith('@<TRIPOS>'):
            section = line[9:]; continue
        t = line.split()
        if not t or line.lstrip().startswith('#'): continue
        if section == 'ATOM':
            idx, name, x, y, z, typ, sid, res = t[:8]
            m = re.search(r'\d', res)
            rn, ri = (res[:m.start()], res[m.start():]) if m and res[0] not in '*<' else (res, sid)
            if not rn or rn[0] in '*<': rn = 'UNK'
            rows[int(idx)] = (name, rn+'_'+ri, sid, np.array([float(x),float(y),float(z)]), typ)
        elif section == 'SUBSTRUCTURE':
            chains[t[0]] = t[5] if len(t)>5 and t[5]!='****' else 'UNK'
        elif section == 'BOND':
            bonds.append((int(t[1]),int(t[2])))
    if not rows: raise ValueError('empty receptor MOL2 atom block')
    # rDock folds nonpolar hydrogens into their heavy atom mass. Retain source
    # coordinates; exact dynamic receptor coordinates are not exported in ligand SDF.
    degree = dict.fromkeys(rows, 0)
    explicit_h = dict.fromkeys(rows, 0)
    for a, b in bonds:
        degree[a] += 1; degree[b] += 1
        if rows[a][4] == 'H': explicit_h[b] += 1
        if rows[b][4] == 'H': explicit_h[a] += 1
    result = []
    for i, (name, res, sid, xyz, typ) in rows.items():
        el = typ.split('.')[0]
        h = 0
        if el == 'C':
            expected = {'C.1': 2, 'C.2': 3, 'C.ar': 3}.get(typ, 4)
            h = max(0, expected - degree[i])
            if typ == 'C.ar': h = min(h, max(0, 1 - explicit_h[i]))
            h += explicit_h[i]
        result.append((chains.get(sid,'UNK')+':'+res+':'+name, xyz, el, h))
    return result


def element_table():
    p = _resolve_file('RbtElements.dat', 'data')
    return {t[2]:(float(t[6]), int(t[3])) for line in p.read_text().splitlines()
            if (t:=line.split()) and t[0]=='ELEMENT'}


def ligand_masses(mol, elements):
    # Match the formal bond orders and mass differences actually sent to rDock.
    lines = mol_to_rdock_sdf_text(mol).splitlines()
    n = mol.GetNumAtoms()
    orders = [0] * n
    for line in lines[4+n:4+n+int(lines[3][3:6])]:
        i, j, order = int(line[:3])-1, int(line[3:6])-1, int(line[6:9])
        ai, aj = mol.GetAtomWithIdx(i), mol.GetAtomWithIdx(j)
        if {ai.GetAtomicNum(), aj.GetAtomicNum()} == {1, 6}:
            continue  # rDock removes C-bound hydrogen before assigning valence
        orders[i] += order; orders[j] += order
    masses = []
    for i, atom in enumerate(mol.GetAtoms()):
        el = atom.GetSymbol()
        mass, minval = elements[el]
        massdiff = int(lines[4+i][34:36])
        h = max(0, minval - orders[i] + atom.GetFormalCharge()) if el in ('C','S') else 0
        masses.append(mass + h*elements['H'][0] if h else mass + massdiff)
    return masses


def prepare_restraints(restraints, receptor, mol, match):
    elements = element_table() if any(r.get(k)=='MEAN' for r in restraints for k in ('ligand_mode','receptor_mode')) else None
    lmasses = ligand_masses(mol, elements) if any(r.get('ligand_mode')=='MEAN' for r in restraints) else None
    result = []
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    heavy_order = {idx: i for i, idx in enumerate(heavy)}
    heavy_elements = tuple(mol.GetAtomWithIdx(i).GetAtomicNum() for i in heavy)
    for r in restraints:
        selected = []
        for name in r['receptor_atoms']:
            hits = [a for a in receptor if a[0]==name or a[0].endswith(':'+name)]
            if len(hits)!=1: raise ValueError('receptor atom missing or ambiguous: '+name)
            selected.append(hits[0])
        if len({a[0] for a in selected}) != len(selected): raise ValueError('duplicate resolved receptor atom')
        ids = [match[i-1] for i in r['ligand_atoms']]
        atoms = [mol.GetAtomWithIdx(i) for i in ids]
        if any(a.GetAtomicNum()<=1 for a in atoms): raise ValueError('distance restraint ligand atoms must be heavy atoms')
        names = ['H:MOL_1:'+a.GetSymbol()+str(a.GetIdx()+1) for a in atoms]
        rm,lm = r.get('receptor_mode','MIN'),r.get('ligand_mode','MIN')
        rw = [elements[a[2]][0]+a[3]*elements['H'][0] for a in selected] if rm=='MEAN' else None
        lw = [lmasses[i] for i in ids] if lm=='MEAN' else None
        result.append(dict(ids=ids, pose_ids=[heavy_order[i] for i in ids], heavy_elements=heavy_elements,
                           names=names, receptor_names=[a[0] for a in selected],
                           rc=[a[1] for a in selected], rw=rw,lw=lw,rm=rm,lm=lm,
                           limit=float(r['restraint_distance']), cutoff=r.get('cutoff_distance')))
    return result


def create_noe_files(config, tmp_dir, tag, restraints, distance_only, files):
    src = Path(config['rdock']['receptor_prm'])
    text = src.read_text()
    if re.search(r'^\s*SCORING_FUNCTION\s+RbtNmrSF\b',text,re.M) or re.search(r'^\s*SECTION\s+NMR\b',text,re.M):
        raise ValueError('original receptor PRM already contains NMR scoring')
    if distance_only:
        section = 'SECTION LIGAND\n    TRANS_MODE FREE\n    ROT_MODE FREE\n    DIHEDRAL_MODE FREE\nEND_SECTION'
        text,n = re.subn(r'^\s*SECTION\s+LIGAND\s*\n.*?^\s*END_SECTION[^\n]*',section,text,flags=re.M|re.S)
        if not n: text+='\n'+section+'\n'
        if n>1: raise ValueError('multiple LIGAND sections')
    noe = Path(tmp_dir)/('noe_'+tag+'.noe')
    # rbdock splits the full -r argument at its first period for the AS name.
    # Escape percent as well so distinct tags cannot collapse to the same name.
    prm_tag = tag.replace('%', '%25').replace('.', '%2E')
    prm = Path(tmp_dir)/('receptor_'+prm_tag+'.prm')
    original = src.with_suffix('.as')
    if not original.is_file():
        original = _resolve_file(src.stem+'.as', 'data/grids')
    original = original.resolve()
    noe_name = os.path.relpath(noe)
    if any(c.isspace() for c in noe_name):
        raise ValueError('NOE path cannot contain whitespace')
    prm_name = os.path.relpath(prm)
    if '.' in prm_name[:-4]:
        prm_name = str(prm.absolute())
    if '.' in prm_name[:-4]:
        # Dotted parent path: use a unique dot-free basename in the unchanged CWD.
        fd, name = tempfile.mkstemp(prefix='tdock_receptor_', suffix='.prm', dir='.')
        os.close(fd)
        prm = Path(name)
        files.append(str(prm))
        prm_name = prm.name
    cavity = prm.with_suffix('.as')
    for p in (noe, prm, cavity):
        if p.parent.resolve()/p.name in (src.resolve(), original):
            raise ValueError('generated file would overwrite original receptor input: '+str(p))
    for p in (noe, prm, cavity):
        # Unlink, never follow an old cavity symlink into the shared input.
        p.unlink(missing_ok=True)
        if str(p) not in files:
            files.append(str(p))
    noe.write_text(''.join(f"{_group(r['receptor_names'],r['rm'])} {_group(r['names'],r['lm'])} {r['limit']:.12g}\n" for r in restraints))
    prm.write_text(text.rstrip()+f"\n\nSECTION NMR\n    SCORING_FUNCTION RbtNmrSF\n    FILENAME {noe_name}\n    WEIGHT {config['rdock']['noe_weight']}\n    QUADRATIC {'TRUE' if config['rdock']['noe_quadratic'] else 'FALSE'}\n    TRACE 1\nEND_SECTION\n")
    cavity.symlink_to(original)
    return prm_name


def check_noe_registration(output, restraints):
    if 'unable to match NOE' in output or 'not added' in output or 'RBT_FILE_PARSE_ERROR' in output:
        raise ValueError('rDock failed to register NOE restraint')
    # Exact resolved atom lists must appear in trace, not just requested names.
    lines = [line for line in output.splitlines() if ': dist<' in line and ' - ' in line]
    if len(lines) != 2*len(restraints):
        raise ValueError('unexpected number of NOE trace lines')
    def parse_end(text):
        mode = 'MAX' if text.startswith('AND(') else 'MEAN' if text.startswith('MEAN(') else 'MIN'
        return mode, set(re.findall(r'[^\s():]+:[^\s():]+:[^\s():]+',text))
    for r,line in zip(restraints,lines[1::2]):
        if '<' in line.split(': dist<')[0]:
            raise ValueError('truncated NOE atom list')
        pair,limit = line.rsplit(': dist<',1)
        a,b = pair.split(' - ',1)
        for text,names,mode in ((a,r['receptor_names'],r['rm']),(b,r['names'],r['lm'])):
            actual_mode, actual_names = parse_end(text)
            if actual_names != set(names) or (len(names)>1 and actual_mode != mode):
                raise ValueError('NOE trace does not confirm exact atom mapping: '+line)
        if not math.isclose(float(limit),r['limit'],rel_tol=1e-5,abs_tol=1e-6):
            raise ValueError('NOE trace cutoff mismatch: '+line)


def evaluate_distances(mol, restraints):
    atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    elements = tuple(a.GetAtomicNum() for a in atoms)
    xyz = mol.GetConformer().GetPositions()[[a.GetIdx() for a in atoms]]
    if any(r['heavy_elements'] != elements for r in restraints):
        raise ValueError('docking output heavy atom order differs from input')
    return [group_distance(r['rc'],xyz[r['pose_ids']],r['rm'],r['lm'],r['rw'],r['lw']) for r in restraints]
