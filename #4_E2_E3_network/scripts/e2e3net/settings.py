"""Parameter file, settings ID, run folder and run manifest."""
import hashlib
import json
import os
import platform
import sys
from datetime import datetime
from types import SimpleNamespace

import yaml

# settings that name an input file (resolved against paths.input_dir); BULK_FILE only with USE_BULK
INPUT_KEYS = ["PROT_DE_FILE", "ANNOTATION_FILE", "STRING_LINKS", "STRING_INFO", "STRING_ALIASES",
              "RNA_DE_FILE", "DKO_DE_FILE", "BULK_FILE"]


def load_params(path):
    """Read the YAML parameter file -> (settings, paths).

    `settings` holds every UPPER-CASE key exactly as written; it is what the manifest records and what the
    settings ID is computed from. `paths` holds the input and output folders, which are not part of the ID."""
    with open(path, encoding="utf-8") as f:
        raw = yaml.safe_load(f)
    settings = {k: v for k, v in raw.items() if k.isupper()}
    paths = {"input_dir": "input", "output_dir": "output", **(raw.get("paths") or {})}
    return settings, paths


def settings_id(settings):
    """Six-character MD5 of the settings: runs with different settings get different folders."""
    return hashlib.md5(json.dumps(settings, sort_keys=True, default=str).encode()).hexdigest()[:6]


def resolve(settings, paths, root):
    """Settings with every input file joined to the input folder (relative to `root`), plus the run folder."""
    input_dir = os.path.join(root, paths["input_dir"])
    cfg = dict(settings)
    for key in INPUT_KEYS:
        if cfg.get(key):
            cfg[key] = os.path.join(input_dir, cfg[key])
    run_name = settings["RUN_NAME"] or f"{datetime.now():%Y-%m-%d}_STRING{settings['STRING_MIN_SCORE']}_{settings_id(settings)}"
    run_dir = os.path.join(root, paths["output_dir"], settings["OUT_ROOT"], run_name)
    return SimpleNamespace(**cfg), run_name, run_dir


def file_info(path, root):
    """Size and MD5 of an input file (or 'missing'); the path is recorded relative to `root`."""
    shown = os.path.relpath(path, root).replace(os.sep, "/") if path else path
    if not path or not os.path.exists(path):
        return {"path": shown, "exists": False}
    md5 = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            md5.update(block)
    return {"path": shown, "exists": True, "bytes": os.path.getsize(path), "md5": md5.hexdigest()}


def new_manifest(cfg, settings, run_name, root):
    """Run record: settings, input checksums, Python and package versions, start time."""
    import matplotlib
    import numpy as np
    import pandas as pd

    keys = INPUT_KEYS if cfg.USE_BULK else INPUT_KEYS[:-1]
    return {
        "run_name": run_name,
        "started": datetime.now().isoformat(timespec="seconds"),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": {"pandas": pd.__version__, "numpy": np.__version__, "matplotlib": matplotlib.__version__},
        "settings": settings,
        "inputs": {name: file_info(getattr(cfg, name), root) for name in keys},
    }


def write_manifest(manifest, run_dir):
    with open(os.path.join(run_dir, "run_manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2, default=str)
