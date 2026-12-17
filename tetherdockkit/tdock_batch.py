"""Single-node batch docking. CSV handling belongs to the caller."""
import copy
from contextlib import redirect_stdout
from multiprocessing import Manager, Process, Queue
from multiprocessing.connection import wait
import os
from pathlib import Path
import pickle
import re
import shutil
import tempfile
import time
from types import SimpleNamespace

from rdkit import Chem

from .tdock_annotation import load_core_annotation, resolve_core_smarts
from .tdock_config import resolve_tether_config
from .tdock_config_check import check_docking_options, check_reference_core, check_tdock_config
from .tdock_conf import _validate_seed
from .tdock_engine import tether_dock, _make_result, TDOCK_VERSION
from .tdock_report import _print_run_settings, print_docking_result


SCORE_MODES = ('none', 'best', 'best_per_ezrs_core', 'all')


def resolve_num_workers(num_workers):
    if type(num_workers) is not int or num_workers < 0:
        raise ValueError('num_workers must be a nonnegative integer')
    if num_workers:
        return num_workers
    if hasattr(os, 'process_cpu_count'):
        count = os.process_cpu_count()
    elif hasattr(os, 'sched_getaffinity'):
        count = len(os.sched_getaffinity(0))
    else:
        count = os.cpu_count()
    return count or 1


def validate_mol_id(mol_id):
    # Keep the input identifier unchanged and safe as a filename component.
    if (not isinstance(mol_id, str) or not mol_id or mol_id[0] in '._'
            or mol_id[-1] in '._' or any(not (c.isalnum() or c in '-_.') for c in mol_id)):
        raise ValueError(f'Invalid Mol_ID for output filenames: {mol_id!r}')


def creator(q, molecules, num_workers):
    for mol_id, smiles in molecules.items():
        q.put((mol_id, smiles))
    for _ in range(num_workers):
        q.put(None)


def _invalid_smiles_result(mol_id, smiles, config, random_seed, cutoff):
    row = _make_result(error_code='Invalid SMILES', smiles=smiles, mol_id=mol_id,
                       random_seed=random_seed, refinement_method=config['refinement']['method'])
    row.pop('mol')
    row.update(ezrs_idx=None, core_idx=None, conf_idx=None, rank=None)
    return dict(version=TDOCK_VERSION, best_score=None, best_ezrs=None, best_core=None,
                best_conf=None, best_pose=None, best_global=None, best_smiles=None,
                tmp_id=mol_id, best_per_ezrs=[], best_per_ezrs_core=[], all_results=[row],
                stereo_analysis=None, structure_writes=[], structure_files=[],
                refinement_method=config['refinement']['method'], fixed_3d=False,
                core_rmsd_cutoff=cutoff, random_seed=random_seed, ezrs_results=[])


def _dock_molecule(mol_id, smiles, m_ref_dock, config, options):
    start = time.monotonic()
    mol = Chem.MolFromSmiles(smiles) if smiles.strip() else None
    if mol is None or not mol.GetNumAtoms():
        annotation = options.get('core_annotation') or {}
        distance_only = (m_ref_dock is None and annotation.get('distance_restraints')
                         and not annotation.get('tether_coordinates'))
        bundle = _invalid_smiles_result(mol_id, smiles, config, options['random_seed'],
                                        None if distance_only else options['core_rmsd_cutoff'])
        bundle['distance_restraints'] = annotation.get('distance_restraints')
        if bundle['core_rmsd_cutoff'] is None:
            bundle['all_results'][0]['rmsd_core'] = None
    else:
        bundle = tether_dock(m=mol, m_ref_dock=m_ref_dock, mol_id=mol_id, config=config,
                            tmp_dir=options['tmp_dir'], out_dir=options['structure_dir'],
                            keep_tmp=options['keep_tmp'], structure_write=options['structure_write'],
                            core_rmsd_cutoff=options['core_rmsd_cutoff'],
                            random_seed=options['random_seed'], analysis=True,
                            core_smarts=options['core_smarts'], core_annotation=options['core_annotation'],
                            core_eligible_atoms=options['core_eligible_atoms'])
    bundle['elapsed_seconds'] = time.monotonic() - start
    if options['score_write'] != 'none':
        with open(Path(options['score_dir']) / f'{mol_id}.txt', 'w', encoding='utf-8') as fp:
            with redirect_stdout(fp):
                print_molecule_report(mol_id, bundle, config, options, options['score_write'])
    return bundle


def print_molecule_report(mol_id, bundle, config, options, score_mode):
    entry = dict(mol_id=mol_id, input_format='SMILES', coordinates='none', fixed_3d=False)
    args = SimpleNamespace(config=config.get('_config_file', '<dictionary>'),
                           core_rmsd_cutoff=bundle.get('core_rmsd_cutoff'), score_print=score_mode,
                           structure_write=options['structure_write'], keep_tmp=options['keep_tmp'])
    _print_run_settings(entry, args, config, bundle.get("distance_restraints"))
    print_docking_result(bundle, score_mode, options['mapped_smiles'], bundle['elapsed_seconds'])


def _cache_path(out_dir, mol_id):
    return Path(out_dir) / '.cache' / f'{mol_id}.pkl'


def clear_batch_cache(out_dir, molecules):
    """Remove only completed input IDs, after the caller has saved its results."""
    cache_dir = Path(out_dir) / '.cache'
    for mol_id in molecules:
        validate_mol_id(mol_id)
        path = _cache_path(out_dir, mol_id)
        path.unlink(missing_ok=True)
        path.with_suffix('.pkl.tmp').unlink(missing_ok=True)
    if cache_dir.is_dir() and not any(cache_dir.iterdir()):
        cache_dir.rmdir()


def _outputs_complete(mol_id, bundle, options):
    """Check the recorded output paths against the requested structure mode."""
    mode = options['structure_write']
    rows = bundle['all_results']
    if mode == 'none':
        selected = []
    elif mode == 'best':
        selected = [bundle['best_global']] if bundle['best_global'] is not None else []
    elif mode == 'best_per_ezrs_core':
        selected = bundle['best_per_ezrs_core']
    else:
        selected = [row for row in rows if row['error_code'] is None]
    ext = 'sdf' if bundle['refinement_method'] == 'none' else 'pdb'
    expected = {}
    for row in selected:
        name = f"{mol_id}_EZRS{row['ezrs_idx']}_CORE{row['core_idx']}.{ext}"
        path = str(Path(options['structure_dir']) / name)
        expected[path] = expected.get(path, 0) + 1
    writes = bundle['structure_writes']
    if len(writes) != len(expected) or {item['path']: item['models'] for item in writes} != expected:
        return False
    if set(bundle['structure_files']) != set(expected):
        return False
    paths = [Path(path) for path in expected]
    if options['score_write'] != 'none':
        paths.append(Path(options['score_dir']) / f'{mol_id}.txt')
    return all(path.is_file() and path.stat().st_size > 0 for path in paths)


def _read_cache(path, mol_id, options):
    try:
        with path.open('rb') as fp:
            bundle = pickle.load(fp)
            if fp.read(1):
                return None
        if (bundle['version'] == TDOCK_VERSION and bundle['tmp_id'] == mol_id
                and isinstance(bundle['all_results'], list)
                and isinstance(bundle['elapsed_seconds'], (int, float))
                and all(key in bundle for key in ('best_smiles', 'best_score', 'best_ezrs',
                        'best_core', 'best_conf', 'best_pose', 'best_per_ezrs',
                        'best_per_ezrs_core', 'stereo_analysis', 'ezrs_results'))
                and _outputs_complete(mol_id, bundle, options)):
            return bundle
    except (OSError, EOFError, pickle.PickleError, AttributeError, ImportError,
            IndexError, KeyError, TypeError, ValueError):
        pass
    return None


def _process_molecule(mol_id, smiles, m_ref_dock, config, options):
    path = _cache_path(options['out_dir'], mol_id)
    if options['skip_existing'] and path.is_file():
        bundle = _read_cache(path, mol_id, options)
        if bundle is not None:
            return bundle

    # Invalidate the old completion marker before touching any output.
    path.unlink(missing_ok=True)
    tmp_path = path.with_suffix('.pkl.tmp')
    tmp_path.unlink(missing_ok=True)
    if options['existing_structures']:
        # Match the complete ID, not a prefix of another molecule ID.
        pattern = re.compile(re.escape(mol_id) + r'_EZRS[0-9]+_CORE[0-9]+\.(pdb|sdf)')
        for output in Path(options['structure_dir']).glob(f'{mol_id}_EZRS*'):
            if pattern.fullmatch(output.name):
                output.unlink()
    (Path(options['score_dir']) / f'{mol_id}.txt').unlink(missing_ok=True)
    bundle = _dock_molecule(mol_id, smiles, m_ref_dock, config, options)
    if not _outputs_complete(mol_id, bundle, options):
        raise RuntimeError(f'Incomplete docking output: {mol_id}')
    # Structure and score writers have returned; publish the completion marker last.
    with tmp_path.open('wb') as fp:
        pickle.dump(bundle, fp, protocol=pickle.HIGHEST_PROTOCOL)
        fp.flush()
        os.fsync(fp.fileno())
    os.replace(tmp_path, path)
    return bundle


def worker(q, m_ref_dock, config, options, return_dict):
    while True:
        job = q.get()
        if job is None:
            return
        mol_id, smiles = job
        return_dict[mol_id] = _process_molecule(mol_id, smiles, m_ref_dock, config, options)


class BatchDocking:
    """Reuse common docking settings; create worker processes per run.

    Input: ordered dict {Mol_ID: SMILES}. Result: dict {Mol_ID: tether_dock bundle}
    in input order, with elapsed_seconds. Completed molecule bundles support restart.
    Caller owns CSV I/O; use keep_cache=True until caller output is complete.
    """
    def __init__(self, m_ref_dock, config=None, num_workers=1, *, core_smarts=None,
                 core_annotation=None, core_eligible_atoms=None, core_rmsd_cutoff=1.0,
                 random_seed=None):
        self.num_workers = resolve_num_workers(num_workers)
        if config is None or '_config_dir' not in config:
            config = resolve_tether_config(config, base_dir='.')
        self.config = copy.deepcopy(config)
        check_tdock_config(self.config)
        self.core_annotation = (load_core_annotation(core_annotation)
                                if isinstance(core_annotation, (str, os.PathLike)) else core_annotation)
        self.core_smarts = resolve_core_smarts(core_smarts, self.core_annotation)
        checked_ref = check_reference_core(m_ref_dock, self.core_smarts, self.core_annotation)[0]
        self.m_ref_dock = checked_ref if m_ref_dock is not None else None
        self.core_eligible_atoms = None if core_eligible_atoms is None else tuple(core_eligible_atoms)
        self.core_rmsd_cutoff = check_docking_options('none', 1.0 if checked_ref is None else core_rmsd_cutoff)
        self.random_seed = _validate_seed(random_seed)

    def run(self, molecules, *, out_dir='dock', tmp_dir='tmp', keep_tmp=False,
            structure_write='all', score_write='all', mapped_smiles=False,
            skip_existing=True, keep_cache=False):
        if not isinstance(molecules, dict) or not molecules:
            raise ValueError('molecules must be a nonempty dict of Mol_ID: SMILES')
        for mol_id, smiles in molecules.items():
            validate_mol_id(mol_id)
            if not isinstance(smiles, str):
                raise ValueError(f'SMILES must be a string: {mol_id}')
        check_docking_options(structure_write, self.core_rmsd_cutoff)
        if score_write not in SCORE_MODES:
            raise ValueError(f'Invalid score_write: {score_write}')
        out_dir = Path(out_dir).resolve()
        structure_dir, score_dir = out_dir / 'structures', out_dir / 'scores'
        if type(skip_existing) is not bool or type(keep_cache) is not bool:
            raise ValueError('skip_existing and keep_cache must be boolean')
        existing_structures = structure_dir.is_dir() and any(structure_dir.iterdir())
        for mode, directory in ((structure_write, structure_dir), (score_write, score_dir)):
            if mode != 'none':
                directory.mkdir(parents=True, exist_ok=True)
        (out_dir / '.cache').mkdir(parents=True, exist_ok=True)
        tmp_dir = Path(tmp_dir).resolve()
        tmp_dir.mkdir(parents=True, exist_ok=True)
        batch_tmp = tempfile.mkdtemp(prefix='tdock_batch_', dir=tmp_dir)
        options = dict(tmp_dir=batch_tmp, out_dir=str(out_dir), skip_existing=skip_existing,
                       existing_structures=existing_structures,
                       structure_dir=str(structure_dir), score_dir=str(score_dir),
                       keep_tmp=keep_tmp, structure_write=structure_write, score_write=score_write,
                       mapped_smiles=mapped_smiles, core_rmsd_cutoff=self.core_rmsd_cutoff,
                       random_seed=self.random_seed, core_smarts=self.core_smarts,
                       core_annotation=self.core_annotation, core_eligible_atoms=self.core_eligible_atoms)
        try:
            num_workers = min(self.num_workers, len(molecules))
            if num_workers == 1:
                results = {mol_id: _process_molecule(mol_id, smiles, self.m_ref_dock, self.config, options)
                           for mol_id, smiles in molecules.items()}
            else:
                results = self._run_parallel(molecules, options, num_workers)
        finally:
            if not keep_tmp:
                shutil.rmtree(batch_tmp)
        if not keep_cache:
            clear_batch_cache(out_dir, molecules)
        return results

    def _run_parallel(self, molecules, options, num_workers):
        q = Queue(maxsize=2 * num_workers)
        manager = Manager()
        procs = []
        try:
            return_dict = manager.dict()
            proc_master = Process(target=creator, name='Docking creator',
                                  args=(q, molecules, num_workers))
            proc_master.start()
            procs.append(proc_master)
            for i in range(num_workers):
                proc = Process(target=worker, name=f'Docking worker {i + 1}',
                               args=(q, self.m_ref_dock, self.config, options, return_dict))
                proc.start()
                procs.append(proc)
            pending = {proc.sentinel: proc for proc in procs}
            while pending:
                for sentinel in wait(list(pending)):
                    proc = pending.pop(sentinel)
                    proc.join()
                    if proc.exitcode != 0:
                        raise RuntimeError(f'{proc.name} (PID {proc.pid}) exited with code {proc.exitcode}')
            if set(return_dict.keys()) != molecules.keys():
                raise RuntimeError('Batch docking results do not match input molecule IDs')
            return {mol_id: return_dict[mol_id] for mol_id in molecules}
        finally:
            for proc in procs:
                if proc.is_alive():
                    proc.terminate()
            for proc in procs:
                proc.join()
            q.close()
            q.join_thread()
            manager.shutdown()
