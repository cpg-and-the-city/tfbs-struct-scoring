"""make setup: record Python, package, 3DNA, AmberTools and OS versions to logs/environment.txt."""
import datetime
import platform
import sys
from pathlib import Path
from importlib import metadata

from hdprep import load_config, project_path

PACKAGES = ["biopython", "certifi", "numpy", "pandas", "pyjaspar", "PyYAML", "pytest"]


def x3dna_version(cfg):
    """Return a one-line description of the configured 3DNA install, or that it is missing."""
    home = Path(cfg["_root"]) / cfg["x3dna"]["home"]
    exe = home / "bin" / "find_pair"
    if not exe.exists():
        return f"3DNA: not built at {home} (run make x3dna)"
    citation = (home / "CITATION.cff").read_text()
    version = next((l.split(":", 1)[1].strip() for l in citation.splitlines() if l.startswith("version")), "?")
    return f"3DNA: {home}; release {cfg['x3dna']['url'].split('/')[-2]}; CITATION.cff version {version}"


def ambertools_version(cfg):
    """Return the AmberTools conda package version from the configured env, or that it is missing."""
    meta = sorted((Path(cfg["amber"]["home"]) / "conda-meta").glob("ambertools-*.json"))
    if not meta:
        return f"AmberTools: not found in {cfg['amber']['home']} (run make amber)"
    return f"AmberTools: {meta[-1].stem.split('-')[1]} ({cfg['amber']['home']})"


def package_version(name):
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return "not installed"


def main(config_path):
    cfg = load_config(config_path)
    lines = [f"date: {datetime.datetime.now().isoformat(timespec='seconds')}",
             f"python: {sys.version.split()[0]}",
             f"os: {platform.platform()}",
             *[f"{p}: {package_version(p)}" for p in PACKAGES],
             x3dna_version(cfg),
             ambertools_version(cfg)]
    out = project_path(cfg, "logs") / "environment.txt"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n")
    print(out.read_text())
