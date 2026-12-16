#!/usr/bin/env python3
"""Standalone development/validation runner for TetherDockKit tether docking."""

import argparse
from collections import Counter
from pathlib import Path
import sys
import time

from rdkit import Chem

# Allow ``python bin/run_tdock.py`` from an unpacked TetherDockKit source tree.
_SOURCE_ROOT = Path(__file__).resolve().parents[1]
if (_SOURCE_ROOT / "tetherdockkit").is_dir():
    sys.path.insert(0, str(_SOURCE_ROOT))

from tetherdockkit.tdock_annotation import load_core_annotation, resolve_core_smarts  # noqa: E402
from tetherdockkit import (  # noqa: E402
    load_tether_config,
    tether_dock,
)


from tetherdockkit.tdock_report import _print_run_settings, print_docking_result


_SUPPORTED_FILE_SUFFIXES = {".mol", ".sdf", ".sd", ".pdb"}


def _safe_id(text):
    if text is None:
        return None
    text = str(text).strip()
    if not text:
        return None
    out = []
    for char in text:
        if char.isalnum() or char in {"-", "_", "."}:
            out.append(char)
        else:
            out.append("_")
    cleaned = "".join(out).strip("_.")
    return cleaned or None


def _mol_title(mol):
    if mol is not None and mol.HasProp("_Name"):
        return _safe_id(mol.GetProp("_Name"))
    return None


def _is_3d(mol):
    return (
        mol is not None
        and mol.GetNumConformers() > 0
        and all(conf.Is3D() for conf in mol.GetConformers())
    )


def _unique_ids(raw_ids):
    """Disambiguate duplicate/nonexistent IDs without changing unique names."""
    counts = Counter(raw_ids)
    seen = Counter()
    out = []
    for raw in raw_ids:
        seen[raw] += 1
        if counts[raw] == 1:
            out.append(raw)
        else:
            out.append(f"{raw}_{seen[raw]:04d}")
    return out


def _load_inputs(value, input_type, mol_id_override=None):
    """Return independent run_tdock inputs.

    SDF/SD records are independent inputs; no attempt is made to determine
    whether they are different molecules or conformers of the same molecule.
    PDB is restricted to one molecular graph and one MODEL. Multi-MODEL PDB
    input is rejected; use SDF/SD for multiple 3D structures.
    """
    path = Path(value)

    if input_type == "smiles":
        is_file = False
    elif input_type == "file":
        if not path.is_file():
            raise FileNotFoundError(f"ligand input file not found: {value}")
        is_file = True
    else:
        if path.is_file():
            is_file = True
        elif path.suffix.lower() in _SUPPORTED_FILE_SUFFIXES:
            # A supported ligand-file suffix is taken as explicit file intent,
            # even when the path does not exist.  This prevents e.g. a missing
            # ``ligand.pdb`` from being handed to the SMILES parser.
            raise FileNotFoundError(f"ligand input file not found: {value}")
        else:
            is_file = False

    if not is_file:
        mol = Chem.MolFromSmiles(value)
        if mol is None:
            raise ValueError(
                "input is neither an existing supported file nor a valid SMILES"
            )
        return [{
            "mol": mol,
            "mol_id": _safe_id(mol_id_override) or "molid",
            "input_format": "SMILES",
            "coordinates": "none",
            "fixed_3d": False,
            "source": value,
        }]

    suffix = path.suffix.lower()
    if suffix not in _SUPPORTED_FILE_SUFFIXES:
        raise ValueError(
            "unsupported ligand file format %r; supported: .mol .sdf .sd .pdb"
            % suffix
        )

    stem = _safe_id(path.stem) or "molid"
    override = _safe_id(mol_id_override)

    if suffix == ".mol":
        mol = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=True)
        if mol is None:
            raise ValueError(f"failed to read MOL file: {path}")
        fixed_3d = _is_3d(mol)
        return [{
            "mol": mol,
            "mol_id": override or _mol_title(mol) or stem,
            "input_format": "MOL",
            "coordinates": "3D" if fixed_3d else "2D",
            "fixed_3d": fixed_3d,
            "source": str(path),
        }]

    if suffix in {".sdf", ".sd"}:
        supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
        mols = []
        skipped = []
        for idx, mol in enumerate(supplier, start=1):
            if mol is None:
                skipped.append(idx)
                continue
            mols.append((idx, mol))
        if not mols:
            raise ValueError(f"SDF/SD contains no readable records: {path}")

        if override:
            raw_ids = [
                override if len(mols) == 1 else f"{override}_{idx:04d}"
                for idx, _ in mols
            ]
        else:
            raw_ids = [
                _mol_title(mol) or f"{stem}_{idx:04d}"
                for idx, mol in mols
            ]
        ids = _unique_ids(raw_ids)

        entries = []
        for (idx, mol), this_id in zip(mols, ids):
            fixed_3d = _is_3d(mol)
            entries.append({
                "mol": mol,
                "mol_id": this_id,
                "input_format": "SDF" if suffix == ".sdf" else "SD",
                "coordinates": "3D" if fixed_3d else "2D",
                "fixed_3d": fixed_3d,
                "source": str(path),
                "record_index": idx,
            })
        if skipped:
            print(
                "WARNING: skipped unreadable SDF/SD record(s): %s"
                % ",".join(str(i) for i in skipped),
                file=sys.stderr,
            )
        return entries

    # PDB: single molecular graph and single MODEL only. RDKit currently reads
    # multi-MODEL coordinates as conformers but can lose CONECT bond-order
    # information in that path, so multi-MODEL PDB input is intentionally
    # rejected. Use SDF/SD for multiple 3D structures.
    model_count = 0
    with path.open("r", encoding="utf-8", errors="replace") as fp:
        for line in fp:
            if line.startswith("MODEL"):
                model_count += 1
    if model_count > 1:
        raise ValueError(
            "multi-MODEL PDB ligand input is not supported; "
            "use SDF/SD for multiple 3D structures"
        )

    mol = Chem.MolFromPDBFile(str(path), removeHs=False, sanitize=True)
    if mol is None:
        raise ValueError(f"failed to read PDB file: {path}")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError(
            "PDB ligand input must contain a single molecular graph; "
            "multi-molecule PDB is not supported"
        )
    if not _is_3d(mol):
        raise ValueError("PDB ligand input must contain 3D coordinates")
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=False)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return [{
        "mol": mol,
        "mol_id": override or stem,
        "input_format": "PDB",
        "coordinates": "3D",
        "fixed_3d": True,
        "source": str(path),
    }]


from tetherdockkit.tdock_config_check import check_reference_core, check_docking_options

def main():
    parser = argparse.ArgumentParser(
        description="Standalone TetherDockKit tethered-docking runner."
    )
    parser.add_argument(
        "ligand",
        help="Ligand SMILES or .mol/.sdf/.sd/.pdb file",
    )
    parser.add_argument("ref_pdb_file", nargs="?", help="Reference tether-core PDB file; omit for direct coordinates or distance-only restraints")
    parser.add_argument("--core-annotation", default=None,
        help="Optional YAML with core_smarts, atom constraints, tether_atoms or tether_coordinates")
    parser.add_argument("--core-eligible-atoms", default=None,
        help="Comma-separated 1-based atom indices in the input molecule (parsed atom order, "
             "not canonical SMILES). All matched core atoms must belong to this set. "
             "Default: all atoms are eligible.")
    parser.add_argument("--core-smarts", default=None,
        help="Optional second-stage SMARTS for reference/ligand core matching")
    parser.add_argument(
        "-m", "--mol-id", default=None,
        help="Molecule ID override (SMILES default: molid; PDB default: file stem)",
    )
    parser.add_argument(
        "--input-type", choices=["auto", "smiles", "file"], default="auto",
        help="Input interpretation override (default: existing file else SMILES)",
    )
    parser.add_argument(
        "--mapped-smiles", action="store_true",
        help="Show 1-based atom-mapped SMILES for core-index debugging",
    )
    parser.add_argument(
        "--config", default="tether_dock.yaml",
        help="Tether-docking method YAML (default: tether_dock.yaml)",
    )
    parser.add_argument("-o", "--out-dir", default="dock")
    parser.add_argument("--tmp-dir", default="tmp")
    parser.add_argument("--keep-tmp", action="store_true")
    parser.add_argument(
        "--score-print",
        choices=["none", "best", "best_per_ezrs_core", "all"],
        default="all",
        help="Console score detail (standalone default: all)",
    )
    parser.add_argument(
        "--structure-write",
        choices=["none", "best", "best_per_ezrs_core", "all"],
        default="all",
        help="Saved final structures (standalone default: all)",
    )
    parser.add_argument(
        "--core-rmsd-cutoff", type=float, default=None,
        help="Maximum tether-core RMSD in Angstrom (default: 1.0)",
    )
    parser.add_argument(
        "--random-seed", type=int, default=None,
        help="Optional reproducible random seed",
    )
    args = parser.parse_args()

    # Expected CLI/config/input errors should be reported concisely without a
    # Python traceback.  Unexpected errors during docking are intentionally not
    # caught here so that programming/runtime failures remain debuggable.
    try:
        annotation = load_core_annotation(args.core_annotation) if args.core_annotation else None
        distance_only = bool(annotation and annotation.get("distance_restraints") and not args.ref_pdb_file and not annotation.get("tether_coordinates"))
        if distance_only and args.core_rmsd_cutoff is not None:
            print("WARNING: --core-rmsd-cutoff ignored in distance-only mode", file=sys.stderr)
        if distance_only or args.core_rmsd_cutoff is None: args.core_rmsd_cutoff = 1.0
        resolved_smarts = resolve_core_smarts(args.core_smarts, annotation)
        config = load_tether_config(args.config)
        entries = _load_inputs(args.ligand, args.input_type, args.mol_id)

        eligible_atoms = None
        if args.core_eligible_atoms is not None:
            eligible_atoms = [int(value) - 1 for value in args.core_eligible_atoms.split(",")]
            for entry in entries:
                if any(not 0 <= idx < entry["mol"].GetNumAtoms() for idx in eligible_atoms):
                    raise ValueError("--core-eligible-atoms: 1-based atom index out of range "
                                     "for input %s" % entry["mol_id"])

        m_ref = None
        if args.ref_pdb_file is not None:
            if annotation and annotation.get("tether_coordinates") is not None:
                raise ValueError("reference PDB and tether_coordinates cannot both be specified")
            ref_path = Path(args.ref_pdb_file)
            if not ref_path.is_file():
                raise FileNotFoundError(
                    f"reference tether-core PDB file not found: {args.ref_pdb_file}"
                )
            m_ref = Chem.MolFromPDBFile(
                str(ref_path), removeHs=True, proximityBonding=False
            )
            if m_ref is None:
                raise ValueError(
                    f"failed to read reference tether-core PDB file: {args.ref_pdb_file}"
                )
        check_docking_options(args.structure_write, args.core_rmsd_cutoff)
        check_reference_core(m_ref, resolved_smarts, annotation)
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    print("[CONFIG CHECK] TDock OK", flush=True)
    overall_start = time.time()
    for entry_idx, entry in enumerate(entries, start=1):
        if len(entries) > 1:
            print("=" * 72)
            print("Input record %d / %d" % (entry_idx, len(entries)))
            print("=" * 72)

        start = time.time()
        saved_cutoff = args.core_rmsd_cutoff
        if distance_only: args.core_rmsd_cutoff = None
        _print_run_settings(entry, args, config, (annotation or {}).get("distance_restraints"))
        args.core_rmsd_cutoff = saved_cutoff

        bundle = tether_dock(
            m=entry["mol"],
            m_ref_dock=m_ref,
            mol_id=entry["mol_id"],
            config=config,
            tmp_dir=args.tmp_dir,
            out_dir=args.out_dir,
            keep_tmp=args.keep_tmp,
            structure_write=args.structure_write,
            core_rmsd_cutoff=args.core_rmsd_cutoff,
            random_seed=args.random_seed,
            analysis=True,
            fixed_3d=entry["fixed_3d"],
            core_smarts=resolved_smarts,
            core_annotation=annotation,
            core_eligible_atoms=eligible_atoms,
        )

        print_docking_result(bundle, args.score_print, args.mapped_smiles, time.time() - start)
        if entry_idx != len(entries):
            print()

    if len(entries) > 1:
        print()
        print("Processed inputs  : %d" % len(entries))
        print("Total elapsed time: %.2f s" % (time.time() - overall_start))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
