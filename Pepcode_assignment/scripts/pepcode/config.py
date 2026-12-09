"""Parameter loading, paths, and input readers."""

from pathlib import Path

import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PARAMS = REPO_ROOT / "params" / "pipeline_params.yaml"


def load_params(path=None):
    """Read the YAML parameter file (default: params/pipeline_params.yaml)."""
    path = Path(path) if path else DEFAULT_PARAMS
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def resolve(relpath):
    """Return an absolute path for a path given relative to the repository root."""
    return REPO_ROOT / relpath


def output_dirs(params, key):
    """Create and return (base, tables, figures) directories for one script's output."""
    base = resolve(params["output"][key])
    tables, figures = base / "tables", base / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    return base, tables, figures


def plate_patterns(params):
    """Plate identifiers used to subset sample columns, e.g. ['p1_protein', ..., 'p27_protein']."""
    p = params["plates"]
    return [p["column_pattern"].format(i=i)
            for i in range(p["first"], p["last"] + 1) if i not in p["exclude"]]


def load_barcode_intensity(params):
    """Median-normalized barcode intensities (rows = peptide barcodes, columns = samples)."""
    df = pd.read_csv(resolve(params["input"]["barcode_intensity"]), index_col=0)
    return df[df.index.str.endswith(params["barcode_rows"]["suffix"])]


def load_sample_meta(params):
    """Sample sheet indexed by sample column name (Samples_ori)."""
    return pd.read_csv(resolve(params["input"]["sample_meta"]), index_col=1)


def load_barcode_map(params):
    """Barcode annotation: EG.PrecursorId, Barcode_Num, Target_gene, PG.Genes."""
    return pd.read_csv(resolve(params["input"]["barcode_map"]), index_col=0).iloc[:, 0:4]


def load_problematic_barcodes(params):
    """Index of carry-over-prone barcodes to remove before QC."""
    return pd.read_csv(resolve(params["input"]["problematic_barcodes"]), index_col=0).index
