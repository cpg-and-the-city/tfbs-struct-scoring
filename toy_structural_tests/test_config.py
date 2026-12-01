"""load_config guards: a machine-local config copy must not silently go stale.

config/*.local.yaml is a full standalone snapshot, not an overlay -- nothing merges it with
config.yaml. So when a section is added to the shared file, an existing local copy keeps running every
stage on old settings and says nothing. That happened: a local copy predating the `decoys`, `compare`,
`motif`, `scoring.baseline` and `methylation.reference` sections was still in use.
"""
import yaml

import pytest

from hdprep import load_config

SHARED = "config/config.yaml"


def write(tmp_path, name, cfg):
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(yaml.safe_load(open(SHARED).read())))
    path = tmp_path / name
    path.write_text(yaml.safe_dump(cfg))
    return path


def test_stale_local_copy_is_refused_and_names_the_missing_section(tmp_path):
    cfg = yaml.safe_load(open(SHARED).read())
    section = next(k for k in ("decoys", "motif", "compare") if k in cfg)
    del cfg[section]
    with pytest.raises(ValueError, match=section):
        load_config(write(tmp_path, "config.local.yaml", cfg))


def test_current_local_copy_loads(tmp_path):
    cfg = yaml.safe_load(open(SHARED).read())
    cfg["amber"]["home"] = "/somewhere/else/envs/amber"   # a legitimate machine-specific edit
    loaded = load_config(write(tmp_path, "config.local.yaml", cfg))
    assert loaded["amber"]["home"] == "/somewhere/else/envs/amber"


def test_the_shared_config_itself_is_never_checked_against_a_sibling(tmp_path):
    """Only *.local.yaml is checked; config.yaml and other names load unchanged."""
    cfg = yaml.safe_load(open(SHARED).read())
    cfg.pop("decoys", None)
    assert load_config(write(tmp_path, "config.controls.yaml", cfg))["chain_convention"] == "auth"


def test_the_repos_own_local_copy_is_current_if_it_exists():
    """Fails loudly on a developer machine whose config.local.yaml has drifted."""
    from pathlib import Path
    local = Path("config/config.local.yaml")
    if not local.exists():
        pytest.skip("no machine-local config on this checkout")
    load_config(local)
