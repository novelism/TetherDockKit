#!/usr/bin/env python3
"""Run one CSV batch of tethered docking jobs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import sys
import time

from rdkit import Chem, rdBase

_SOURCE_ROOT = Path(__file__).resolve().parents[1]
if (_SOURCE_ROOT / 'tetherdockkit').is_dir():
    sys.path.insert(0, str(_SOURCE_ROOT))

from tetherdockkit import __version__, load_tether_config
from tetherdockkit.tdock_annotation import load_core_annotation
from tetherdockkit.tdock_batch import BatchDocking, SCORE_MODES, validate_mol_id, print_molecule_report


MOL_FIELDS = ['Mol_ID', 'SMILES', 'Best_SMILES', 'Dock_Score', 'Score_Source', 'Core_RMSD',
              'Cutoff', 'EZRS', 'CORE', 'CONF', 'POSE', 'Rank', 'Error', 'Elapsed_s', 'Distances']
POSE_FIELDS = ['Mol_ID', 'EZRS_SMILES', 'EZRS', 'CORE', 'CONF', 'POSE', 'Rank', 'Dock_Score',
               'Score_Source', 'Core_RMSD', 'Cutoff', 'rDock_Score', 'rDock_Score_Source',
               'smina_Score', 'smina_Pose_RMSD', 'Core_RMSD_Before', 'Core_RMSD_After',
               'rDock_Runs', 'Random_Seed', 'Error', 'Distances']


def read_molecules(path):
    molecules = {}
    with open(path, newline='', encoding='utf-8-sig') as fp:
        reader = csv.DictReader(fp)
        if not reader.fieldnames or not {'Mol_ID', 'SMILES'}.issubset(reader.fieldnames):
            raise ValueError('CSV must contain Mol_ID and SMILES columns')
        if len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError('CSV contains duplicate column names')
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f'Malformed CSV record at line {reader.line_num}')
            mol_id = row['Mol_ID']
            validate_mol_id(mol_id)
            if mol_id in molecules:
                raise ValueError(f'Duplicate Mol_ID at line {reader.line_num}: {mol_id}')
            molecules[mol_id] = row['SMILES']
    if not molecules:
        raise ValueError('CSV contains no molecules')
    return molecules


def cutoff_text(row):
    passed = row.get('cutoff_passed')
    return 'PASS' if passed is True else 'FAIL' if passed is False else ''


def pose_record(mol_id, row):
    error = row.get('error_code')
    return [mol_id, row.get('smiles'), row.get('ezrs_idx'), row.get('core_idx'), row.get('conf_idx'),
            row.get('pose_idx'), row.get('rank'), None if error else row.get('dock_score'),
            row.get('score_source'), None if error else row.get('rmsd_core'), cutoff_text(row),
            row.get('rdock_score'), row.get('rdock_score_source'), row.get('smina_score_after'),
            row.get('smina_pose_rmsd'), row.get('rmsd_core_before'), row.get('rmsd_core_after'),
            row.get('rdock_runs'), row.get('random_seed'), error, json.dumps(row['restraint_distances']) if row.get('restraint_distances') is not None else None]


def write_results(out_dir, molecules, results):
    with (out_dir / 'results_mols.csv').open('x', newline='', encoding='utf-8') as mol_fp, \
         (out_dir / 'results_poses.csv').open('x', newline='', encoding='utf-8') as pose_fp:
        mol_writer, pose_writer = csv.writer(mol_fp), csv.writer(pose_fp)
        mol_writer.writerow(MOL_FIELDS)
        pose_writer.writerow(POSE_FIELDS)
        for mol_id, smiles in molecules.items():
            bundle = results[mol_id]
            best = bundle.get('best_global') or {}
            rows = bundle['all_results']
            errors = '; '.join(dict.fromkeys(row['error_code'] for row in rows if row.get('error_code')))
            if not best and not errors:
                errors = 'No docking result'
            mol_writer.writerow([mol_id, smiles, bundle.get('best_smiles'), best.get('dock_score'),
                                 best.get('score_source'), best.get('rmsd_core'), cutoff_text(best),
                                 best.get('ezrs_idx'), best.get('core_idx'), best.get('conf_idx'),
                                 best.get('pose_idx'), best.get('rank'), errors,
                                 round(bundle['elapsed_seconds'], 3), json.dumps(best['restraint_distances']) if best.get('restraint_distances') is not None else None])
            for row in rows:
                pose_writer.writerow(pose_record(mol_id, row))


def file_hash(path):
    with open(path, 'rb') as fp:
        return hashlib.file_digest(fp, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description='TetherDockKit single-node batch docking (CSV input).')
    parser.add_argument('molecules_csv', help='CSV with unique Mol_ID and SMILES columns')
    parser.add_argument('ref_pdb_file', nargs='?', help='Reference tether-core PDB file; omit for direct coordinates or distance-only restraints')
    parser.add_argument('--core-annotation', default=None,
                        help='Optional YAML with core_smarts, atom constraints, tether_atoms or tether_coordinates')
    parser.add_argument('--core-eligible-atoms', default=None,
                        help='Comma-separated 1-based input atom indices, applied to every molecule')
    parser.add_argument('--core-smarts', default=None,
                        help='Optional second-stage SMARTS for reference/ligand core matching')
    parser.add_argument('--mapped-smiles', action='store_true', help='Show 1-based atom-mapped SMILES')
    parser.add_argument('--config', default='tether_dock.yaml')
    parser.add_argument('-o', '--out-dir', default='dock')
    parser.add_argument('--tmp-dir', default='tmp')
    parser.add_argument('--keep-tmp', action='store_true')
    parser.add_argument('--score-print', choices=SCORE_MODES, default='none',
                        help='Console per-molecule report after batch (default: none)')
    parser.add_argument('--structure-write', choices=SCORE_MODES, default='all')
    parser.add_argument('--score-write', choices=SCORE_MODES, default='all',
                        help='Per-molecule text report (default: all)')
    parser.add_argument('--core-rmsd-cutoff', type=float, default=None)
    parser.add_argument('--random-seed', type=int, default=None)
    parser.add_argument('--num-workers', type=int, default=1,
                        help='Docking workers: 1 serial (default), 0 auto, N parallel')
    args = parser.parse_args()

    try:
        molecules = read_molecules(args.molecules_csv)
        config = load_tether_config(args.config)
        annotation = load_core_annotation(args.core_annotation) if args.core_annotation else None
        distance_only = bool(annotation and annotation.get("distance_restraints") and not args.ref_pdb_file and not annotation.get("tether_coordinates"))
        if distance_only and args.core_rmsd_cutoff is not None:
            print("WARNING: --core-rmsd-cutoff ignored in distance-only mode", file=sys.stderr)
        if distance_only or args.core_rmsd_cutoff is None: args.core_rmsd_cutoff = 1.0
        ref = None
        if args.ref_pdb_file is not None:
            if annotation and annotation.get("tether_coordinates") is not None:
                raise ValueError("reference PDB and tether_coordinates cannot both be specified")
            ref = Chem.MolFromPDBFile(args.ref_pdb_file, removeHs=True, proximityBonding=False)
            if ref is None:
                raise ValueError(f'Failed to read reference PDB: {args.ref_pdb_file}')
        eligible_atoms = None if args.core_eligible_atoms is None else [
            int(value) - 1 for value in args.core_eligible_atoms.split(',')]
        if eligible_atoms is not None and any(idx < 0 for idx in eligible_atoms):
            raise ValueError('--core-eligible-atoms uses positive 1-based indices')
        docking = BatchDocking(ref, config, args.num_workers, core_smarts=args.core_smarts,
                               core_annotation=annotation, core_eligible_atoms=eligible_atoms,
                               core_rmsd_cutoff=args.core_rmsd_cutoff, random_seed=args.random_seed)
        out_dir = Path(args.out_dir).resolve()
        if out_dir.exists() and any(out_dir.iterdir()):
            raise ValueError(f'Output directory is not empty: {out_dir}')
        out_dir.mkdir(parents=True, exist_ok=True)
    except (ValueError, OSError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2

    start = time.monotonic()
    with (out_dir / 'run.log').open('x', encoding='utf-8') as log:
        def record(message):
            print(message, file=log, flush=True)

        try:
            record(f'TetherDockKit {__version__}; Python {platform.python_version()}; RDKit {rdBase.rdkitVersion}')
            record(f'Start: {time.strftime("%Y-%m-%d %H:%M:%S %z")}')
            record(f'Arguments: {json.dumps(vars(args), ensure_ascii=False)}')
            record(f'Effective config: {json.dumps(config, ensure_ascii=False)}')
            if annotation and annotation.get('distance_restraints'):
                record(f'Distance restraints: {json.dumps(annotation["distance_restraints"], ensure_ascii=False)}')
            paths = [args.molecules_csv, args.ref_pdb_file, args.config, args.core_annotation,
                     config['rdock']['prm'], config['rdock']['receptor_prm'], config['rdock']['run']]
            if config['refinement']['method'] == 'smina':
                paths += [config['refinement']['smina_config_file'], config['refinement']['smina_run'],
                          config['ligand']['prepare_run']]
            for path in paths:
                if path and Path(path).is_file():
                    record(f'SHA256 {file_hash(path)} {Path(path).resolve()}')
            count = min(docking.num_workers, len(molecules))
            message = f'[BATCH] Molecules: {len(molecules)}; workers: {count}'
            print(message, flush=True)
            record(message)
            results = docking.run(molecules, out_dir=out_dir, tmp_dir=args.tmp_dir,
                                  keep_tmp=args.keep_tmp, structure_write=args.structure_write,
                                  score_write=args.score_write, mapped_smiles=args.mapped_smiles)
            write_results(out_dir, molecules, results)
            report_options = dict(core_rmsd_cutoff=args.core_rmsd_cutoff,
                                  structure_write=args.structure_write, keep_tmp=args.keep_tmp,
                                  mapped_smiles=args.mapped_smiles)
            for mol_id, bundle in results.items():
                if args.score_print != 'none':
                    print_molecule_report(mol_id, bundle, config, report_options, args.score_print)
                for error in dict.fromkeys(row['error_code'] for row in bundle['all_results'] if row.get('error_code')):
                    record(f'{mol_id}: {error}')
            successful = sum(bundle.get('best_global') is not None for bundle in results.values())
            passed = sum((bundle.get('best_global') or {}).get('cutoff_passed') is True
                         for bundle in results.values())
            message = (f'[BATCH] Completed {len(results)} molecules; successful {successful}; '
                       f'cutoff-passed {passed}; elapsed {time.monotonic() - start:.2f} s')
            record(message)
            record('Status: COMPLETE')
            print(message, flush=True)
        except BaseException as exc:
            record(f'Status: FAILED: {type(exc).__name__}: {exc}')
            raise
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
