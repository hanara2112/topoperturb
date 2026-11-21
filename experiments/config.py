"""Shared paths, gene identifiers and experiment settings."""
import sys
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))                 # import the topoperturb package when run as a script

DATA = ROOT / "data"
RESULTS = ROOT / "results"
N_CELLS, SEED = 150, 42

TARGETS = {
    "k562": ["ENSG00000099821", "ENSG00000168827", "ENSG00000146007", "ENSG00000119203",
             "ENSG00000122026", "ENSG00000047315", "ENSG00000091140", "ENSG00000114503"],
    "rpe1": ["ENSG00000146007", "ENSG00000119203", "ENSG00000099821", "ENSG00000168827",
             "ENSG00000174243"],
}
SYMBOLS = {
    "ENSG00000099821": "POLRMT", "ENSG00000168827": "GFM1", "ENSG00000146007": "ZMAT2",
    "ENSG00000119203": "CPSF3", "ENSG00000122026": "RPL21", "ENSG00000047315": "POLR2B",
    "ENSG00000091140": "DLD", "ENSG00000114503": "NCBP2", "ENSG00000174243": "pos. control",
}


def symbol(gene):
    return SYMBOLS.get(gene, gene)


def representation(n_pcs):
    return "genes" if n_pcs is None else f"{n_pcs}pc"


def cloud_path(cell_line, n_pcs=None):
    if n_pcs is None:
        return DATA / cell_line / "expression.npz"
    name = "clouds.npz" if n_pcs == 30 else f"clouds_{n_pcs}pc.npz"
    return DATA / cell_line / name


@lru_cache(maxsize=None)
def clouds(cell_line, n_pcs):
    from topoperturb import data
    return data.load_clouds(cloud_path(cell_line, n_pcs))[0]


def add_representation_option(parser):
    parser.add_argument("--n-pcs", type=int, help="Use this many control-fitted PCs (default: all prepared genes).")
