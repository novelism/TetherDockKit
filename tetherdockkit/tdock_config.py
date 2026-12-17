"""Configuration loading and path resolution for TetherDockKit tether docking."""

from copy import deepcopy
from pathlib import Path
import shutil
from .tdock_config_check import check_tdock_values, check_tdock_config

try:
    import yaml
except ImportError as exc:  # pragma: no cover - depends on runtime environment
    raise ImportError("PyYAML is required to read tether_dock.yaml") from exc


DEFAULT_CONFIG = {
    "ezrs": {
        "enabled": True,
    },
    "conformation": {
        "enabled": True,
        "num_samples": 30,
        "conf_generation_timeout": 10,
        "max_states": 5,
        "uff_iters": 300,
        "descriptor": "plane",
        "plane_cutoff": 0.15,
        "torsion_cutoff": 15.0,
        "symmetry": True,
        "selection": "diversity",
        "stereo_qc": False,
    },
    "rdock": {
        "run": "rbdock",
        "prm": "dock_tether.prm",
        "receptor_prm": "receptor.prm",
        "noe_weight": 5.0,
        "noe_quadratic": True,
        "runs_by_conformer": {
            1: 20,
            2: 10,
            3: 7,
            4: 5,
            5: 4,
        },
    },
    "refinement": {
        "method": "smina",
        "smina_run": "smina.static",
        "smina_config_file": "config.txt",
    },
    "ligand": {
        "prepare_run": "prepare_ligand4",
    },
}


def _deep_merge(base, update, path=""):
    out = deepcopy(base)
    for key, value in (update or {}).items():
        key_path = f"{path}.{key}" if path else str(key)
        if key not in base and path != "rdock.runs_by_conformer":
            raise ValueError(f"Unknown configuration key: {key_path}")
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _deep_merge(out[key], value, key_path)
        else:
            out[key] = value
    return out


def _resolve_file(value, base_dir):
    path = Path(str(value)).expanduser()
    if not path.is_absolute():
        path = base_dir / path
    return str(path.resolve())


def _resolve_executable(value, base_dir):
    """Resolve explicit paths relative to config; otherwise search PATH."""
    value = str(value)
    path = Path(value).expanduser()

    if path.is_absolute() or "/" in value or "\\" in value:
        if not path.is_absolute():
            path = base_dir / path
        return str(path.resolve())

    found = shutil.which(value)
    return found if found is not None else value


def resolve_tether_config(config, base_dir=None):
    """Normalize a config dictionary and resolve its path-valued fields."""
    base_dir = Path(base_dir or ".").expanduser().resolve()
    cfg = _deep_merge(DEFAULT_CONFIG, config)
    cfg = check_tdock_values(cfg)

    cfg["rdock"]["prm"] = _resolve_file(cfg["rdock"]["prm"], base_dir)
    cfg["rdock"]["receptor_prm"] = _resolve_file(
        cfg["rdock"]["receptor_prm"], base_dir
    )
    cfg["refinement"]["smina_config_file"] = _resolve_file(
        cfg["refinement"]["smina_config_file"], base_dir
    )

    cfg["rdock"]["run"] = _resolve_executable(
        cfg["rdock"]["run"], base_dir
    )
    cfg["ligand"]["prepare_run"] = _resolve_executable(
        cfg["ligand"]["prepare_run"], base_dir
    )
    cfg["refinement"]["smina_run"] = _resolve_executable(
        cfg["refinement"]["smina_run"], base_dir
    )
    return cfg


def load_tether_config(config_file="tether_dock.yaml"):
    """Load tether-docking method settings from YAML.

    Relative file paths inside the YAML are resolved against the YAML file's
    directory, not the caller's current working directory.
    """
    path = Path(config_file).expanduser().resolve()
    with path.open() as fp:
        user_config = yaml.safe_load(fp)
    if user_config is None:
        user_config = {}
    if not isinstance(user_config, dict):
        raise ValueError("TDock configuration must be a YAML mapping")
    cfg = resolve_tether_config(user_config, base_dir=path.parent)
    check_tdock_config(cfg)
    cfg["_config_file"] = str(path)
    cfg["_config_dir"] = str(path.parent)
    return cfg


def rdock_runs_for_conformer_count(config, n_conformers):
    """Return rDock runs/CONF using the largest key as a catch-all threshold."""
    n_conformers = int(n_conformers)
    if n_conformers < 1:
        raise ValueError("n_conformers must be >= 1")

    mapping = config["rdock"]["runs_by_conformer"]
    keys = sorted(int(key) for key in mapping)
    for key in keys:
        if n_conformers <= key:
            return int(mapping[key])
    return int(mapping[keys[-1]])
