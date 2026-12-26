"""Shared single-molecule console and batch text reporting."""
from .tdock_engine import select_score_results


def _fmt_float(value, digits=3):
    if value is None:
        return "-"
    try:
        return f"{float(value):.{digits}f}"
    except (TypeError, ValueError):
        return str(value)


def _print_table(rows):
    rows = [row for row in rows if row is not None]
    if not rows:
        print("No result")
        return

    show_rmsd = any(row.get("rmsd_core") is not None for row in rows)
    n_dist = max((len(row.get("restraint_distances") or []) for row in rows), default=0)
    headers = ["RANK", "EZRS", "CORE", "CONF", "score"] + (["core_rmsd"] if show_rmsd else []) + ["distance_%d" % (i+1) for i in range(n_dist)] + ["cutoff"]
    table = []
    for row in rows:
        passed = row.get("cutoff_passed")
        cutoff = "PASS" if passed is True else "FAIL" if passed is False else "-"
        table.append([
            str(row.get("rank") or "-"),
            str(row.get("ezrs_idx", "-")),
            str(row.get("core_idx", "-")),
            str(row.get("conf_idx", "-")),
            _fmt_float(row.get("dock_score")),
        ] + ([_fmt_float(row.get("rmsd_core"))] if show_rmsd else []) +
            [_fmt_float(v) for v in (row.get("restraint_distances") or [])] +
            ["-"] * (n_dist - len(row.get("restraint_distances") or [])) + [cutoff])

    widths = [len(x) for x in headers]
    for row in table:
        widths = [max(w, len(v)) for w, v in zip(widths, row)]

    fmt = "  ".join(f"{{:<{w}}}" for w in widths)
    print(fmt.format(*headers))
    print(fmt.format(*["-" * w for w in widths]))
    for row in table:
        print(fmt.format(*row))


def _score_source_text(rows):
    sources = []
    for row in rows:
        source = row.get("score_source")
        if source and source not in sources:
            sources.append(source)
    if not sources:
        return "unknown"
    return " / ".join(sources)


def _print_run_settings(entry, args, config, distance_restraints=None):
    conf = config["conformation"]
    rdock = config["rdock"]
    refinement = config["refinement"]
    fixed_3d = entry["fixed_3d"]

    print("Tether docking")
    print("Input ID         : %s" % entry["mol_id"])
    print("Input format     : %s" % entry["input_format"])
    print("Input coordinates: %s" % entry["coordinates"])
    if entry["input_format"] == "PDB":
        print("Input conformers : %d" % entry["mol"].GetNumConformers())
    print("Config           : %s" % config.get("_config_file", args.config))

    if fixed_3d:
        print("EZRS enumeration : skipped (fixed 3D input)")
        print("CONF enumeration : skipped (fixed 3D input)")
    else:
        print("EZRS enumeration : %s" % ("on" if config["ezrs"]["enabled"] else "off"))
        print("CONF enumeration : %s" % ("on" if conf["enabled"] else "off"))
        print("CONF timeout     : %s" % (
            "%s s per stereoisomer" % conf["conf_generation_timeout"]
            if conf["conf_generation_timeout"] else "off"
        ))
        if conf["enabled"]:
            print("CONF sampling    : %s conformers, UFF %s" % (
                conf["num_samples"], conf["uff_iters"]
            ))
            print("CONF descriptor  : %s" % conf["descriptor"])
            print("CONF symmetry    : %s" % ("on" if conf["symmetry"] else "off"))
            print("CONF selection   : %s, max %s" % (
                conf["selection"], conf["max_states"]
            ))

    mapping = ", ".join(
        "%s:%s" % item for item in rdock["runs_by_conformer"].items()
    )
    print("rDock runs map   : %s" % mapping)
    print("rDock prm        : %s" % rdock["prm"])
    print("Receptor prm     : %s" % rdock["receptor_prm"])
    print("Refinement       : %s" % refinement["method"])
    if refinement["method"] == "smina":
        print("smina run        : %s" % refinement["smina_run"])
        print("smina config     : %s" % refinement["smina_config_file"])
    cutoff = args.core_rmsd_cutoff
    print("RMSD cutoff      : %s" % ("not applied" if cutoff is None else "%s Angstrom" % cutoff))
    if distance_restraints:
        print("Distance restraints:")
        for i, r in enumerate(distance_restraints, 1):
            print("  %d: receptor %s %s; SMARTS %s %s; restraint %g Angstrom; cutoff %s" % (
                i, r.get("receptor_mode", "MIN"), ",".join(r["receptor_atoms"]),
                r.get("ligand_mode", "MIN"), ",".join(map(str, r["ligand_atoms"])),
                r["restraint_distance"],
                "not applied" if r.get("cutoff_distance") is None else "%g Angstrom" % r["cutoff_distance"]))
        print("NOE weight       : %s" % rdock["noe_weight"])
        print("NOE quadratic    : %s" % ("on" if rdock["noe_quadratic"] else "off"))
    print("Score print       : %s" % args.score_print)
    print("Structure write : %s" % args.structure_write)
    print("keep_tmp         : %s" % ("on" if args.keep_tmp else "off"))
    if fixed_3d:
        print("Hydrogen handling: preserve input atoms; add missing H with RDKit coordinates")
    print()


def _print_analysis(bundle, mapped_smiles=False):
    ezrs_results = bundle.get("ezrs_results", [])
    if not ezrs_results:
        return

    print("EZRS states / core matches")
    if bundle.get("core_index_basis") == "SMARTS":
        print("Reference index basis: SMARTS atom order (1-based)")
    for result in ezrs_results:
        print("EZRS %s: %s" % (result.get("ezrs_idx", "-"), result.get("smiles", "-")))
        if mapped_smiles:
            print("  Mapped SMILES: %s" % result.get("mapped_smiles", "-"))
        matches = result.get("core_matches", [])
        if not matches:
            print("  No core match")
        for match in matches:
            atoms = ",".join(str(x) for x in match["atoms"])
            print("  CORE%d atoms (1-based): %s" % (match["core_idx"], atoms))
            if "tether_atoms" in match:
                tether = ",".join(str(x) for x in match["tether_atoms"])
                print("    Tether atoms (1-based): %s" % tether)
                if bundle.get("core_index_basis") == "SMARTS":
                    print("    Tether SMARTS indices: %s" % ",".join(str(x) for x in match["tether_ref_atoms"]))
    print()

    print("CONF states")
    for result in ezrs_results:
        details = result.get("conf_details") or {}
        if details.get("input_fixed_3d"):
            print(
                "EZRS %s: input_3d=%s conformers rDock_runs/CONF=%s"
                % (
                    result.get("ezrs_idx", "-"),
                    details.get("selected_states", len(result.get("conf_states", []))),
                    result.get("rdock_runs", "-"),
                )
            )
            for state in result.get("conf_states", []):
                print("  CONF%s source=input_3d" % state.get("conf_idx", "-"))
            continue

        print(
            "EZRS %s: target_rings=%s basins=%s selected=%s rDock_runs/CONF=%s"
            % (
                result.get("ezrs_idx", "-"),
                details.get("target_ring_count", "-"),
                details.get("detected_basins", "-"),
                details.get("selected_states", len(result.get("conf_states", []))),
                result.get("rdock_runs", "-"),
            )
        )
        for state in result.get("conf_states", []):
            text = "  CONF%s basin=%s" % (
                state.get("conf_idx", "-"), state.get("basin_id", "-")
            )
            if state.get("uff_energy") is not None:
                text += " UFF_E=%s" % _fmt_float(state.get("uff_energy"), 4)
            print(text)
    print()


def _print_summary(bundle, elapsed):
    rows = bundle["all_results"]
    successful = [row for row in rows if row.get("error_code") is None]
    cutoff_passed = [
        row for row in successful if row.get("cutoff_passed") is True
    ]

    best = bundle.get("best_global") or {}
    score_source = best.get("score_source")

    print("Summary")
    print("Successful poses : %d / %d" % (len(successful), len(rows)))
    print("Cutoff-passed    : %d / %d" % (len(cutoff_passed), len(successful)))
    if score_source:
        print("Best score       : %s (%s)" % (
            _fmt_float(bundle.get("best_score")), score_source
        ))
    else:
        print("Best score       : %s" % _fmt_float(bundle.get("best_score")))
    print("Best EZRS        : %s" % (bundle.get("best_ezrs") or "-"))
    print("Best CORE        : %s" % (bundle.get("best_core") or "-"))
    print("Best CONF        : %s" % (bundle.get("best_conf") or "-"))
    print("Elapsed time     : %.2f s" % elapsed)

    seen = set()
    for row in rows:
        error = row.get("error_code")
        if error is None or error in seen:
            continue
        seen.add(error)
        print(f"Failure          : {error} (EZRS={row['ezrs_idx']} CORE={row['core_idx']} CONF={row['conf_idx']} POSE={row['pose_idx']})")
        if row.get("error_detail"):
            print(row["error_detail"])

    writes = bundle.get("structure_writes", [])
    if writes:
        print()
        print("Structure files")
        for item in writes:
            count = int(item.get("models", 0))
            if str(item["path"]).lower().endswith(".pdb"):
                unit = "model" if count == 1 else "models"
            else:
                unit = "record" if count == 1 else "records"
            print("%s  (%d %s)" % (item["path"], count, unit))


def print_docking_result(bundle, score_mode, mapped_smiles, elapsed):
    _print_analysis(bundle, mapped_smiles=mapped_smiles)
    score_rows = select_score_results(bundle, score_mode)
    if score_mode != "none":
        if score_mode == "best":
            label = "Best"
        elif score_mode == "best_per_ezrs_core":
            label = "Best per EZRS x CORE"
        else:
            label = "All poses"
        print("%s (score: %s)" % (label, _score_source_text(score_rows)))
        _print_table(score_rows)
        print()

    _print_summary(bundle, elapsed)
