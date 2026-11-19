"""hdscore: Member 3 energy terms (protein-DNA hydrogen bonds; methyl contacts to follow)."""


def use_coordinate_set(cfg, name):
    """Point cfg at an alternative structure set from config `coordinate_sets` (in place; returns cfg)."""
    if not name:
        return cfg
    sets = cfg.get("coordinate_sets", {})
    if name not in sets:
        raise KeyError(f"unknown coordinate set {name!r}; known: {sorted(sets)}")
    s = sets[name]
    cfg["paths"].update(prepared=s["prepared"], mutants=s["mutants"], manifest=s["manifest"])
    cfg["scoring"]["out"] = s["out"]
    cfg["_coordinate_set"] = name
    return cfg
