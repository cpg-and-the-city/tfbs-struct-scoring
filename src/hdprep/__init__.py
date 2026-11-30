"""hdprep: structure preparation and base substitution for the homeodomain project."""
import hashlib
import logging
import sys
from pathlib import Path

import yaml


def load_config(path):
    """Read config.yaml; add the project root and a short config hash for logging."""
    path = Path(path).resolve()
    cfg = yaml.safe_load(path.read_text())
    cfg["_path"] = str(path)
    cfg["_root"] = str(path.parent.parent)
    cfg["_hash"] = hashlib.sha256(path.read_bytes()).hexdigest()[:12]
    # A *.local.yaml is a full standalone copy, not an overlay: nothing merges it with config.yaml, so
    # it silently goes stale as sections are added to the shared file and every stage then runs on old
    # settings. Catch the obvious form of that -- whole top-level sections missing.
    if path.name.endswith(".local.yaml") and (shared := path.parent / "config.yaml").exists():
        missing = sorted(set(yaml.safe_load(shared.read_text())) - set(cfg))
        if missing:
            raise ValueError(
                f"{path.name} is missing {missing}, which config.yaml has: it is a standalone snapshot, "
                f"not an overlay, so it has gone stale. Regenerate it, keeping only your machine-specific "
                f"edits, e.g.\n  sed 's|/opt/anaconda3/envs/amber|<your amber home>|' "
                f"config/config.yaml > config/{path.name}")
    if cfg["chain_convention"] != "auth":
        raise ValueError("chain_convention must be 'auth'; label IDs silently select the wrong chain in 1B8I/1IC8")
    return cfg


def project_path(cfg, key):
    """Return the absolute path for a key under config `paths`."""
    return Path(cfg["_root"]) / cfg["paths"][key]


def structures(cfg):
    """Return every configured template as a dict with pdb_id, chain, residues and part."""
    out = [dict(s, part="part1") for s in cfg["structures"]["part1"]]
    for role, s in cfg["structures"]["part2"].items():
        out.append(dict(s, part=f"part2_{role}"))
    return out


def start_log(stage, cfg):
    """Return a logger writing to logs/{stage}.log (overwritten each run) and stdout; logs command and config hash."""
    log_dir = project_path(cfg, "logs")
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(f"hdprep.{stage}")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False
    fmt = logging.Formatter("%(asctime)s %(message)s", "%Y-%m-%d %H:%M:%S")
    for handler in (logging.FileHandler(log_dir / f"{stage}.log", mode="w"), logging.StreamHandler(sys.stdout)):
        handler.setFormatter(fmt)
        logger.addHandler(handler)
    logger.info("command: %s", " ".join(sys.argv))
    logger.info("config: %s (sha256 %s)", cfg["_path"], cfg["_hash"])
    return logger
