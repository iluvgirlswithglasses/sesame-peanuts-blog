"""Re-run sesame-peanuts on the lung slide and record which cell each transcript of the
manual ground-truth region went to (the reused matrices keep counts only).

The run is the one the reused matrices came from (default config, whole slide); its
counts are checked against them. Needs a CUDA torch with sm_100 kernels (B200):

    PYTHONPATH=src ~/tools/venv-sp-cu130/bin/python \\
        ../sesame-peanuts-blog/scripts/ch02_sesame_labels.py {nuclei,cell,both}

writes ``runs/whole-slide-7way/ground-truth/labels-sp-<mode>.parquet``: ``x, y, gene,
cell`` of every assigned transcript in the region box.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

import sesame_peanuts._pipeline as pipeline
from sesame_peanuts import AssignmentConfig, Polygons, assign_transcripts_to_polygons
from sesame_peanuts._reader import element_dir, empty_shapes, read_shapes

STORE = Path("/home/dat.ln/data-sesame/xenium-ffpe-lung-cancer.zarr")
SESAME = Path("/home/dat.ln/data-sesame/matrices/xenium-ffpe-lung-cancer")
TRANSCRIPTS = "1790664009_d8301f567ed2440ab01215d79efdfcd1"
NUCLEI = "1790667276_16e7070e4cb4480885180d8d7e300d72"
CELLS = "1790664002_06ae96f96f2a43989b1c0fc69e7761ad"
BOX = (28500.0, 10200.0, 30900.0, 12600.0)  # x0, y0, x1, y1 px of the manual region
OUT = Path("runs/whole-slide-7way/ground-truth")

mode = sys.argv[1]
records: list[pd.DataFrame] = []
_tile_counts = pipeline._tile_counts


def recording_tile_counts(data, res, region, core, totals):
    x0, y0, x1, y1 = BOX
    hit = core & (res.assignment >= 0) & (data.x >= x0) & (data.x <= x1) \
        & (data.y >= y0) & (data.y <= y1)
    if hit.any():
        records.append(pd.DataFrame({
            "x": data.x[hit], "y": data.y[hit], "gene": data.genes[data.gene[hit]],
            "cell": data.sources.ids[res.assignment[hit]].astype(str),
        }))
    return _tile_counts(data, res, region, core, totals)


pipeline._tile_counts = recording_tile_counts
nuclei = read_shapes(element_dir(STORE, "shapes", NUCLEI))
cells = read_shapes(element_dir(STORE, "shapes", CELLS))
empty = Polygons(*empty_shapes())
nuc, cel = {"nuclei": (nuclei, None), "cell": (empty, cells), "both": (nuclei, cells)}[mode]
a = assign_transcripts_to_polygons(element_dir(STORE, "points", TRANSCRIPTS), nuc, cel,
                                   AssignmentConfig())
OUT.mkdir(parents=True, exist_ok=True)
labels = pd.concat(records, ignore_index=True)
labels.to_parquet(OUT / f"labels-sp-{mode}.parquet")
a.write_h5ad(OUT / f"rerun-sp-{mode}.h5ad")

ref = ad.read_h5ad(SESAME / f"{mode}.h5ad")
same_cells = a.obs_names.equals(ref.obs_names)
diff = np.nan
if same_cells and list(a.var_names) == list(ref.var_names):
    diff = abs(sp.csr_matrix(a.X) - sp.csr_matrix(ref.X)).sum()
print(f"{mode}: {len(labels)} region transcripts; rerun {a.n_obs} cells vs reused "
      f"{ref.n_obs}; same cells {same_cells}; |count difference| {diff}")
