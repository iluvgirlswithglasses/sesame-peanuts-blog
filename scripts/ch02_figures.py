"""Chapter 2 figures, redrawn from the cached runs of notebooks/lung-cancer-whole-slide.ipynb.

Run from the repo root, after the notebook has filled runs/whole-slide:

    uv run python sesame-peanuts-blog/scripts/ch02_figures.py
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import pandas as pd

from playground.annotate import filter_cells
from playground.evals import contamination, spurious_de, synthetic_de
from playground.evals.plant import KERNELS
from playground.figures import (
    contamination_profiles,
    fold_change_recovery,
    save_figure,
    tradeoff,
    umap_grid,
    volcano_grid,
)
from playground.figures.palette import method_colors
from sesame_peanuts import AssignmentConfig, Kernel, Polygons
from sesame_peanuts._pipeline import Slide
from sesame_peanuts._reader import TranscriptsElement, element_dir
from slide_reader import SpatialXStore

STORE = Path("/home/dat.ln/data/sp-ffpe-lung-cancer")
MPP = 0.2125
TRANSCRIPTS = "sp-ffpe-lung-cancer_transcripts"
NUCLEI, CELLS = "cellpose-small-18px", "sp-ffpe-lung-cancer_segmentation"
RUNS = Path("runs/whole-slide")
OUT = Path("sesame-peanuts-blog/imgs/ch02")
DPI = 200

# notebook run name -> name in the blog
NAMES = {"nuclear": "Nuclear", "xenium-cell": "Xenium cell", "cloud": "sesame-peanuts"}
# synthetic_de method name -> notebook run name
SYNTHETIC_METHODS = {"polygon-nucleus": "nuclear", "polygon-cell": "xenium-cell", "cloud": "cloud"}
COLORS = method_colors(list(NAMES.values()))


def cached(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(f"{path} missing: run notebooks/lung-cancer-whole-slide.ipynb first")
    return path


def read(suffix: str) -> dict[str, ad.AnnData]:
    return {NAMES[m]: ad.read_h5ad(cached(RUNS / f"{m}{suffix}.h5ad")) for m in NAMES}


def save(fig, rel: str) -> None:
    path = OUT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    save_figure(fig, path, dpi=DPI)
    print("wrote", path)


def expression_figures(matrices: dict[str, ad.AnnData], annotated: dict[str, ad.AnnData]) -> None:
    save(umap_grid(annotated), "02-expression/proseg-umap.png")
    contam = {m: contamination.contamination_table(a, contamination.TUMOR_MARKERS, mpp=MPP)
              for m, a in annotated.items()}
    near_far = pd.DataFrame({m: contamination.near_far(t) for m, t in contam.items()}).T
    assigned = pd.DataFrame({m: {"assigned_fraction": contamination.assigned_fraction(filter_cells(a))}
                             for m, a in matrices.items()}).T
    points = assigned.join(near_far)
    print(points.round(4))
    save(tradeoff(points, COLORS), "02-expression/precision-recall-tradeoff.png")

    profiles = {m: contamination.distance_profile(t) for m, t in contam.items()}
    fig = contamination_profiles(profiles, COLORS, near_um=contamination.DEFAULT_NEAR_UM)
    fig.axes[0].set_title("Tumour markers in macrophages", loc="left")
    save(fig, "02-expression/precision-recall-tradeoff-by-dist.png")


def dge_figure() -> None:
    de = {NAMES[m]: pd.read_parquet(cached(RUNS / f"{m}-de.parquet")) for m in NAMES}
    spurious = {m: spurious_de.spurious_fraction(t) for m, t in de.items()}
    print({m: (int(t["is_de"].sum()), round(spurious[m], 3)) for m, t in de.items()})
    save(volcano_grid(de, spurious), "03-dge/precision-recall-de.png")


def risks_figure(nuclear_annotated: ad.AnnData, kernel: dict) -> None:
    store = SpatialXStore(STORE)
    slide = Slide(
        transcripts=TranscriptsElement(element_dir(STORE, "points", store.element_id("points", TRANSCRIPTS))),
        nuclei=Polygons(*store.polygons(NUCLEI).cells()),
        cells=Polygons(*store.polygons(CELLS).cells()),
        mpp=MPP,
    )
    cfg = synthetic_de.SyntheticConfig()
    reference = synthetic_de.reference_from(nuclear_annotated, mpp=MPP)
    genes = synthetic_de.synthetic_genes(reference.profiles, cfg.n_genes)
    pooled = {}
    for name in KERNELS:
        out_dir = cached(RUNS / f"synthetic-{name}")
        parts = synthetic_de.run(slide, reference, kernel=Kernel(**kernel), kernel_name=name,
                                 out_dir=out_dir, assign_cfg=AssignmentConfig(mpp=MPP), cfg=cfg)
        pooled[name], _ = synthetic_de.summarize(parts, genes, cfg)
    print("synthetic copies of:", ", ".join(genes))
    print(pd.concat(pooled, names=["kernel"]).pivot_table(
        index=["kernel", "k"], columns="method", values="lfc").round(2))
    labels = {s: NAMES[m] for s, m in SYNTHETIC_METHODS.items()}
    save(fold_change_recovery(pooled, labels, COLORS), "04-risks-check/leakage-vs-stripping-de.png")


def main() -> None:
    matrices = read("")
    annotated = read("-annotated")
    expression_figures(matrices, annotated)
    dge_figure()
    risks_figure(annotated["Nuclear"], matrices["sesame-peanuts"].uns["kernel"])


if __name__ == "__main__":
    main()
