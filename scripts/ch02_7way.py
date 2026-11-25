"""Chapter 2 benchmarks with seven matrices, each annotated on its own.

- Nuclear / Xenium cell: transcripts inside the polygons.
- Baysor / Proseg: nuclei as prior.
- FastReseg refining the Proseg cells.
- sesame-peanuts given the nuclei, the Xenium cells, or both.

``quality`` adds high-quality cell counts, spurious co-expression of immune and tumour
markers (after the Proseg paper, Methods 3.2.3) and silhouette widths; ``ground-truth`` scores every method on the manually
curated nuclei and cell types of a lung region. It needs the region's sesame-peanuts
transcript labels first (``ch02_sesame_labels.py``, on a GPU). Their figures go to
``05-benchmark/``; ``playground.benchmark`` draws the six that are not from the
ground-truth region, from the run dir alone.

Every step is cached under ``runs/whole-slide-7way`` (delete a file to recompute it).
Run from the repo root, one stage at a time or all. ``CH02_DATASET`` picks another slide
(see ``DATASETS``), cached in ``runs/whole-slide-7way-<name>`` with figures in
``ch02-7way-<name>``; the Atera slides have no synthetic stage:

    uv run python ../sesame-peanuts-blog/scripts/ch02_7way.py matrices
    uv run python ../sesame-peanuts-blog/scripts/ch02_7way.py evals
    uv run python ../sesame-peanuts-blog/scripts/ch02_7way.py quality
    uv run python ../sesame-peanuts-blog/scripts/ch02_7way.py ground-truth   # lung only
    uv run python ../sesame-peanuts-blog/scripts/ch02_7way.py synthetic [--kernel K] [--fold k] [--method M]
    uv run python ../sesame-peanuts-blog/scripts/ch02_7way.py de        # datasets with de_genes
    uv run python ../sesame-peanuts-blog/scripts/ch02_7way.py figures
"""

from __future__ import annotations

import argparse
import logging
import os
import pickle
import shutil
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pyarrow.dataset as ds
import shapely

from playground.annotate import annotate, drop_controls, filter_cells
from playground.benchmark import (
    COEXPRESSION_PANELS,
    METHODS,
    FIGURES,
    BenchmarkRun,
    export_all,
    write_manifest,
)
from playground.benchmark import labels as method_labels
from playground.evals import (
    contamination,
    ground_truth,
    quality,
    spurious_de,
    synthetic_de,
    synthetic_slide,
)  # fmt: skip
from playground.evals.plant import KERNELS, DisplacementKernel, Planted
from playground.markers import (
    BREAST_MARKERS,
    KIDNEY_MARKERS,
    LUNG_DE_NEGATIVES,
    LUNG_DE_POSITIVES,
    LUNG_MARKERS,
    LUNG_TRANSCRIPT_GROUPS,
    MACROPHAGES,
    TUMOR,
)  # fmt: skip
from playground.methods import baysor, fastreseg, proseg
from playground.methods._common import export_transcripts, nucleus_prior
from sesame_peanuts import AssignmentConfig, Polygons, assign_transcripts_to_polygons
from sesame_peanuts._reader import element_dir, empty_shapes, read_shapes
from sesame_peanuts._sources import _polygonal, match_nuclei
from slide_reader.assignment import assign_points
from slide_reader.expression import build_expression

log = logging.getLogger("ch02_7way")

# CH02_DATASET picks the slide. Per slide: the SpatialX store / sesame-peanuts matrices
# name, element ids, marker lists, the cell type whose markers leak into macrophages
# ("source") and the Proseg setup.
_NOFACT = ("--no-factorization",)
DATASETS = {
    "lung": dict(
        slide="xenium-ffpe-lung-cancer", suffix="",
        transcripts="1790664009_d8301f567ed2440ab01215d79efdfcd1",
        nuclei="1790667276_16e7070e4cb4480885180d8d7e300d72",
        cells="1790664002_06ae96f96f2a43989b1c0fc69e7761ad",
        markers=LUNG_MARKERS, source=TUMOR, proseg_args=_NOFACT,
        # genes of known answer for the near vs far macrophage DE (see markers.py)
        de_genes=(LUNG_DE_POSITIVES, LUNG_DE_NEGATIVES),
        # manually curated nuclei and cell types of a 510 um square (see ground_truth)
        ground_truth=Path("/home/dat.ln/data/sp-ffpe-lung-cancer")),
    "breast": dict(
        slide="xenium-ffpe-breast-cancer", suffix="-breast",
        transcripts="1784695777_5701e5f607f443ca9fa43a39be46af84",
        nuclei="1789099298_96fe8f4984b84eeea5752ccdcec3fe26",
        cells="1784695747_bb4e3636aaf448ffb682614130813be4",
        markers=BREAST_MARKERS, source=TUMOR, proseg_args=_NOFACT),
    # whole-transcriptome panels (~18k genes): Proseg's default factorized model, PCA
    # embedding for the annotation
    "atera-breast": dict(
        slide="atera-breast-cancer", suffix="-atera-breast",
        transcripts="1776875361_897e3fac6412489e8bf730cabaede059",
        nuclei="1794025406_806da1a23bdd48338b96a9082ccb28da",
        cells="1776874582_d6c760990fe049d4b2b7fd602ca73fb6",
        markers=BREAST_MARKERS, source=TUMOR, proseg_args=(), n_pcs=50),
    "atera-kidney": dict(
        slide="atera-kidney-non-desease", suffix="-atera-kidney",
        transcripts="1792497438_4fe0ee24c713409a80c685aabe2254ea",
        nuclei="1792496146_a1d440f8af5e4910845707c0f889fbb3",
        cells="1792496061_37d2a29e1f2b4887b1040fd9c32ff1af",
        markers=KIDNEY_MARKERS, source="Proximal tubule", proseg_args=(), n_pcs=50),
}
DATASET = os.environ.get("CH02_DATASET", "lung")
_D = DATASETS[DATASET]
TRANSCRIPTS_ID, NUCLEI_ID, CELLS_ID = _D["transcripts"], _D["nuclei"], _D["cells"]
MARKERS, SOURCE, N_PCS = _D["markers"], _D["source"], _D.get("n_pcs")
BIG = N_PCS is not None  # whole-transcriptome slide
STORE = Path(f"/home/dat.ln/data-sesame/{_D['slide']}.zarr")
SESAME = Path(f"/home/dat.ln/data-sesame/matrices/{_D['slide']}")
MPP = 0.2125
RUNS = Path(f"runs/whole-slide-7way{_D['suffix']}")
OUT = Path(f"../sesame-peanuts-blog/imgs/ch02-7way{_D['suffix']}")
DPI = 200
THREADS = int(os.environ.get("CH02_THREADS", "96"))

SESAME_RUNS = {"sp-nuclei": "nuclei", "sp-cell": "cell", "sp-both": "both"}
# Proseg with the nuclei as prior and the paper's expression model (a mixture of
# negative-binomial components over all genes): 3.2 otherwise factorizes panels of more
# than 200 genes, which mixed the immune and stromal cell types (cf. Proseg Fig. 12).
# FastReseg refines the Proseg matrix; made by
# sesame-peanuts/runs/whole-slide-7way/fastreseg_runs.py proseg-rec
PROSEG_RUN = "proseg-nofact" if _D["proseg_args"] == _NOFACT else "proseg"
PROSEG_CFG = proseg.ProsegConfig(THREADS, extra_args=_D["proseg_args"])
PROSEG_FACTORIZED = not _D["proseg_args"]
# run name -> name in the figures, in drawing order (set in playground.benchmark)
NAMES = method_labels(list(METHODS), proseg_factorized=PROSEG_FACTORIZED)
COLORS = {m: METHODS[m].color for m in METHODS}


# ---- inputs ------------------------------------------------------------------------------
@cache
def points() -> pd.DataFrame:
    """Every transcript (``x, y, gene`` in px); its row is its ``transcript_id``."""
    path = element_dir(STORE, "points", TRANSCRIPTS_ID) / "points.parquet"
    df = ds.dataset(str(path), format="parquet").to_table(columns=["x", "y", "gene"])
    if BIG:  # genes stay categorical: a billion Python strings would not fit
        df = df.to_pandas(strings_to_categorical=True).reset_index(drop=True)
        return df.astype({"x": np.float64, "y": np.float64})
    df = df.to_pandas().reset_index(drop=True)
    return df.astype({"x": np.float64, "y": np.float64, "gene": str})


@cache
def nuclei() -> Polygons:
    return read_shapes(element_dir(STORE, "shapes", NUCLEI_ID))


@cache
def cells() -> Polygons:
    return read_shapes(element_dir(STORE, "shapes", CELLS_ID))


def cell_radius_um() -> float:
    """Median equivalent radius of the Xenium cells (Baysor's scale)."""
    area = shapely.area(cells().geometries) * MPP**2
    return float(np.sqrt(np.median(area) / np.pi))


def prior_of(pts: pd.DataFrame, path: Path) -> np.ndarray:
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        np.save(path, nucleus_prior(pts, nuclei().ids, nuclei().geometries))
    return np.load(path)


def cached_h5ad(path: Path, build) -> ad.AnnData:
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        build().write_h5ad(path)
    return ad.read_h5ad(path)


# ---- stage 1: matrices -------------------------------------------------------------------
def external_matrices(
    pts: pd.DataFrame, work: Path, *, with_baysor: bool = True
) -> dict[str, ad.AnnData]:
    """Baysor and Proseg on ``pts``, both run at once, cached in ``work``."""
    prior = prior_of(pts, work / "nucleus-prior.npy")
    csv = work / "transcripts.csv"
    exported = None
    if not csv.exists():
        exported = export_transcripts(pts, prior, csv, mpp=MPP)
        if not with_baysor:
            exported = None  # only Baysor reads it back; frees ~50 GB on the big slides
    jobs = {"proseg": lambda: proseg.run(csv, work / PROSEG_RUN, PROSEG_CFG)}
    if with_baysor:
        bcfg = baysor.BaysorConfig(scale_um=cell_radius_um(), threads=THREADS)
        log.info("baysor scale %.2f um", bcfg.scale_um)
        jobs["baysor"] = lambda: baysor.run(csv, work / "baysor", bcfg)
    with ThreadPoolExecutor(len(jobs)) as pool:
        for f in [pool.submit(j) for j in jobs.values()]:
            f.result()
    out = {"proseg": cached_h5ad(work / f"{PROSEG_RUN}.h5ad", lambda: proseg.read(
        work / PROSEG_RUN, pts, nuclei().ids, mpp=MPP))}
    if with_baysor:
        if exported is None:
            exported = pd.read_csv(csv, usecols=["transcript_id", "x", "nucleus_id"])
        out["baysor"] = cached_h5ad(work / "baysor.h5ad", lambda: baysor.read(
            work / "baysor", exported, pts, nuclei().ids, mpp=MPP))
    return out


@cache
def nucleus_of_whole_cell() -> np.ndarray:
    """Per Xenium whole-cell polygon: the id of the one nucleus it holds, or ""."""
    owner = match_nuclei(_polygonal(nuclei().geometries), _polygonal(cells().geometries))
    counts = np.bincount(owner[owner >= 0], minlength=len(cells()))
    out = np.full(len(cells()), "", dtype=object)
    single = (owner >= 0) & (counts[np.maximum(owner, 0)] == 1)
    out[owner[single]] = nuclei().ids[single]
    return out


def proseg_both(pts: pd.DataFrame, work: Path) -> ad.AnnData:
    """Proseg as its ``--xenium`` preset sets it up: every transcript's whole cell
    (Xenium cell polygon) as prior, nuclear where it is also in a nucleus."""
    nucleus = prior_of(pts, work / "nucleus-prior.npy")
    cell_path = work / "cell-prior.npy"
    if not cell_path.exists():
        np.save(cell_path, nucleus_prior(pts, cells().ids, cells().geometries))
    csv = work / "transcripts-both.csv"
    if not csv.exists():
        export_transcripts(pts, nucleus, csv, mpp=MPP, cell_prior=np.load(cell_path))
    cfg = proseg.ProsegConfig(THREADS, cell_id_column="cell_id")
    proseg.run(csv, work / "proseg-both", cfg)
    return cached_h5ad(work / "proseg-both.h5ad", lambda: proseg.read(
        work / "proseg-both", pts, nucleus_of_whole_cell(), mpp=MPP))


def matrices() -> dict[str, ad.AnnData]:
    pts = points()
    out = {
        "nuclear": cached_h5ad(RUNS / "nuclear.h5ad", lambda: build_expression(
            pts, nuclei().ids, nuclei().geometries)),
        "xenium-cell": cached_h5ad(RUNS / "xenium-cell.h5ad", lambda: build_expression(
            pts, cells().ids, cells().geometries)),
    }
    out.update(external_matrices(pts, RUNS / "external"))
    for run, mode in SESAME_RUNS.items():
        path = RUNS / f"{run}.h5ad"
        if not path.exists():
            shutil.copy(SESAME / f"{mode}.h5ad", path)
        out[run] = ad.read_h5ad(path)
    out["fastreseg-proseg-rec"] = cached_h5ad(
        RUNS / "fastreseg-proseg-rec.h5ad",
        lambda: fastreseg_on_proseg(pts, RUNS / "external", RUNS / "proseg-annotated.h5ad"))
    return {m: out[m] for m in NAMES}


def fastreseg_on_proseg(pts: pd.DataFrame, ext: Path, proseg_annotated: Path) -> ad.AnnData:
    """FastReseg (lr=0 n=10 svm=-1) refining the Proseg run in ``ext``, its reference
    profiles from that run's own annotation (cached at ``proseg_annotated``)."""
    pmat = ad.read_h5ad(cached_path(ext / f"{PROSEG_RUN}.h5ad"))
    ann = cached_h5ad(proseg_annotated, lambda: annotate(pmat, MARKERS, n_pcs=N_PCS))
    cell, ct, nuc = fastreseg.from_proseg(ext / PROSEG_RUN, len(pts), ann.obs)
    inputs = ext / "fastreseg" / "input-proseg"
    if not (inputs / "tiles.csv").exists():
        fastreseg.export(pts, cell, ct, inputs, mpp=MPP)
    cfg = fastreseg.FastResegConfig(int(os.environ.get("FASTRESEG_WORKERS", "32")),
                                    pipeline_args=fastreseg.PROSEG_REC_ARGS)
    out = fastreseg.run(inputs, ext / "fastreseg" / "proseg-rec", cfg)
    return fastreseg.read(inputs, out, pts, nuc, nuclei().ids, mpp=MPP)


# ---- stage 2: annotation, contamination, DE ----------------------------------------------
def annotated(mats: dict[str, ad.AnnData]) -> dict[str, ad.AnnData]:
    return {m: cached_h5ad(RUNS / f"{m}-annotated.h5ad", lambda a=a: annotate(a, MARKERS, n_pcs=N_PCS))
            for m, a in mats.items()}


def evals() -> None:
    mats = matrices()
    ann = annotated(mats)
    for m, a in ann.items():
        log.info("%s: %s", m, a.obs["cell_type"].value_counts().to_dict())
    rows = {}
    for m, a in ann.items():
        t = contamination.contamination_table(a, MARKERS[SOURCE], mpp=MPP, source=SOURCE)
        t.to_parquet(RUNS / f"{m}-contamination.parquet")
        rows[m] = {"cells": a.n_obs,
                   "assigned_fraction": contamination.assigned_fraction(filter_cells(mats[m])),
                   **contamination.near_far(t).to_dict()}
    print(pd.DataFrame(rows).T.round(4))


# ---- stage 2b: cells, spurious co-expression, cluster separation --------------------------
IMMUNE = ("T cells", MACROPHAGES)


def quality_evals() -> None:
    """``quality.parquet`` (per method: cells, high-quality cells, assigned fraction,
    silhouette; kept if present), ``coexpression-pairs.parquet`` and
    ``coexpression.parquet`` (immune vs tumour marker pairs of
    ``LUNG_TRANSCRIPT_GROUPS``, both directions)."""
    mats = matrices()
    if not (RUNS / "quality.parquet").exists():
        ann = annotated(mats)
        rows = {}
        for m, a in mats.items():
            n = np.asarray(a.X.sum(axis=1)).ravel()
            rows[m] = {"cells": int((n > 0).sum()),
                       "hq_cells": int(quality.high_quality(a).sum()),
                       "assigned_fraction": contamination.assigned_fraction(filter_cells(a)),
                       "silhouette": quality.silhouette(ann[m])}
            log.info("%s: %s", m, rows[m])
        pd.DataFrame(rows).T.to_parquet(RUNS / "quality.parquet")
    pairs = quality.marker_pairs(LUNG_TRANSCRIPT_GROUPS, IMMUNE, (TUMOR,))
    pairs.to_parquet(RUNS / "coexpression-pairs.parquet")
    log.info("%d immune x tumour gene pairs", len(pairs))
    co = quality.spurious_coexpression(mats, pairs, reference="nuclear")
    pd.Series(co.attrs["n_cells"]).to_frame("cells_ge_depth").to_parquet(
        RUNS / "coexpression-cells.parquet")
    co.attrs = {}
    co.to_parquet(RUNS / "coexpression.parquet")
    print(pd.read_parquet(RUNS / "quality.parquet").round(4))
    co["direction"] = co["group_j"].map(COEXPRESSION_PANELS)
    print(co.groupby(["direction", "method"])["log2_ratio"].describe().round(3))


# ---- stage 2c: the manual ground-truth region (lung) -----------------------------------
GT_RUNS = RUNS / "ground-truth"
GT_TARGETS = ("T cells", MACROPHAGES)


@cache
def truth() -> ground_truth.GroundTruth:
    d = _D["ground_truth"]
    return ground_truth.load(d / "shapes" / "cellpose-small-18px_manual.parquet",
                             d / "table" / "manual-nuclei_annotated_data.h5ad",
                             nuclei().geometries)


@cache
def truth_region() -> pd.DataFrame:
    return ground_truth.region_points(points(), truth())


def region_labels(method: str) -> pd.Series:
    """Cell (matrix obs name) of each transcript of the truth region, NaN if none."""
    region = truth_region()
    tid = region.index.to_numpy()
    ext = RUNS / "external"
    if method in ("nuclear", "xenium-cell"):
        polys = nuclei() if method == "nuclear" else cells()
        owner = assign_points(region["x"].to_numpy(), region["y"].to_numpy(), polys.geometries)
        lab = np.where(owner >= 0, np.asarray(polys.ids, dtype=object)[np.maximum(owner, 0)], None)
        return pd.Series(lab, index=region.index, dtype=object)
    if method == "baysor":
        mol = pd.read_parquet(ext / "baysor" / "molecules.parquet", columns=["cell", "is_noise"])
        kept = set(pd.read_parquet(ext / "baysor" / "cells.parquet", columns=["cell"])["cell"])
        ids = pd.read_csv(ext / "transcripts.csv", usecols=["transcript_id"])["transcript_id"]
        ok = ~mol["is_noise"].to_numpy() & mol["cell"].isin(kept).to_numpy()
        cell = pd.Series(mol["cell"].astype(str).to_numpy()[ok], index=ids.to_numpy()[ok])
        return cell.reindex(tid).set_axis(region.index)
    if method == "proseg":
        tx = pd.read_parquet(ext / PROSEG_RUN / proseg.TRANSCRIPTS,
                             columns=["transcript_id", "assignment", "background"])
        tx = tx[tx["assignment"].notna() & ~tx["background"]]
        cell = pd.Series(tx["assignment"].astype(np.int64).astype(str).to_numpy(),
                         index=tx["transcript_id"].to_numpy(np.int64))
        return cell.reindex(tid).set_axis(region.index)
    if method == "fastreseg-proseg-rec":
        fr = ext / "fastreseg"
        code, _ = fastreseg.labels(fr / "input-proseg", fr / "proseg-rec", len(points()))
        c = code[tid]
        return pd.Series(np.where(c >= 0, c.astype(str), None), index=region.index, dtype=object)
    # sesame-peanuts: recorded by ch02_sesame_labels.py (matched on x, y, gene)
    rec = pd.read_parquet(GT_RUNS / f"labels-{method}.parquet")
    key = ["x", "y", "gene"]
    rec = rec.drop_duplicates(key)
    m = region[key].reset_index().merge(rec, on=key, how="left").set_index(region.index.name or "index")
    return m["cell"].reindex(region.index)


def ground_truth_evals() -> None:
    """Per method: ``detection.parquet`` rows and, per target type, the contamination
    of each truth cell's counterpart (``contamination-<type>.parquet``, with the
    truth nuclei themselves as method "manual")."""
    gt, region = truth(), truth_region()
    GT_RUNS.mkdir(parents=True, exist_ok=True)
    mats = matrices()
    ann = annotated(mats)
    targets = {t: ground_truth.target_distances(gt, t, TUMOR, mpp=MPP) for t in GT_TARGETS}
    genes = MARKERS[TUMOR]
    det, contam = [], {t: [] for t in GT_TARGETS}
    for t, tg in targets.items():
        contam[t].append(ground_truth.truth_contamination(tg, region, genes).assign(method="manual"))
    for m in NAMES:
        lab = region_labels(m)
        log.info("%s: %.1f%% of region transcripts labelled", m, 100 * lab.notna().mean())
        matched = ground_truth.match(gt, region["truth"].to_numpy(), lab)
        matched.assign(method=m).to_parquet(GT_RUNS / f"match-{m}.parquet")
        cell_type = ann[m].obs["cell_type"].astype(str)
        det.append(ground_truth.detection(gt, matched, cell_type).assign(method=m))
        clean = drop_controls(mats[m])
        for t, tg in targets.items():
            contam[t].append(ground_truth.contamination(tg, matched, clean, genes).assign(method=m))
    det = pd.concat(det, ignore_index=True)
    det.to_parquet(GT_RUNS / "detection.parquet")
    for t, parts in contam.items():
        c = pd.concat(parts)
        c["cell"] = c["cell"].astype(str)
        c.to_parquet(GT_RUNS / f"contamination-{t.lower().replace(' ', '-')}.parquet")
    pooled = det.groupby(["method", "type"])[["n", "detected", "correct"]].sum()
    print((pooled.assign(det_pct=100 * pooled["detected"] / pooled["n"],
                         correct_pct=100 * pooled["correct"] / pooled["n"])).round(1))


# ---- stage 3: synthetic genes of known fold change -----------------------------------------
SYN_RUNS = RUNS / "synthetic"
# synthetic method -> run name ("truth": the planted counts)
SYN_METHODS = {"truth": None, **{METHODS[m].synthetic: m for m in NAMES}}
# scored on the selected macrophages they match, not the ones every method matches: Baysor
# matches about 15% fewer, and those are hard cells at tumour borders
PARTIAL = ("baysor",)
SYN_CFG = synthetic_de.SyntheticConfig()
ASSIGN_CFG = AssignmentConfig(mpp=MPP)


@cache
def reference() -> synthetic_de.Reference:
    nuclear = ad.read_h5ad(cached_path(RUNS / "nuclear-annotated.h5ad"))
    return synthetic_de.reference_from(nuclear, mpp=MPP,
                                       large_tumour_q=(SYN_CFG.large_tumour_q,))


@cache
def syn_genes() -> list[str]:
    return synthetic_de.synthetic_genes(reference().profiles, SYN_CFG.n_genes)


@cache
def syn_names() -> list[str]:
    return [f"SYN-{g}" for g in syn_genes()]


@cache
def slide_cells() -> synthetic_slide.SlideCells:
    path = SYN_RUNS / "cells.pkl"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        cells_ = synthetic_slide.slide_cells(
            points(), (nuclei().ids, nuclei().geometries), (cells().ids, cells().geometries),
            reference(), syn_genes(), nucleus_margin_px=ASSIGN_CFG.nucleus_margin_px,
            tile_px=synthetic_slide.tile_px(ASSIGN_CFG.tile_um, MPP), cfg=SYN_CFG,
        )  # fmt: skip
        path.write_bytes(pickle.dumps(cells_))
    return pickle.loads(path.read_bytes())


def cached_path(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(f"{path} missing: run an earlier stage first")
    return path


def planting_kernel() -> tuple[DisplacementKernel, float]:
    k = ad.read_h5ad(cached_path(RUNS / "sp-both.h5ad"), backed="r").uns["kernel"]
    fitted = DisplacementKernel(sigma_um=k["sigma_um"], tail_weight=k["tail_weight"],
                                ell_um=k["ell_um"])
    return fitted, float(k["nucleus_weight"])


def planted(kernel: str, fold: float) -> tuple[Path, Planted, pd.DataFrame]:
    """Work dir, the planted transcripts and real + planted points of one run."""
    work = SYN_RUNS / f"{kernel}-k{fold:g}"
    path = work / "planted.parquet"
    if not path.exists():
        fitted, nucleus_weight = planting_kernel()
        p = synthetic_slide.plant_slide(
            points(), slide_cells(), syn_genes(), fitted=fitted,
            nucleus_weight=nucleus_weight, kernel_name=kernel, fold=fold, mpp=MPP,
        )  # fmt: skip
        work.mkdir(parents=True, exist_ok=True)
        p.points.assign(source=p.source).to_parquet(path)
    df = pd.read_parquet(path)
    p = Planted(points=df[["x", "y", "gene"]], source=df["source"].to_numpy())
    pts_dir = work / "points"
    if not (pts_dir / "zarr.json").exists():
        synthetic_slide.write_points(points(), p, pts_dir, mpp=MPP)
    table = ds.dataset(str(pts_dir / "points.parquet"), format="parquet").to_table()
    pts = table.to_pandas().astype({"x": np.float64, "y": np.float64, "gene": str})
    return work, p, pts


def synthetic_matrix(method: str, work: Path, pts: pd.DataFrame) -> ad.AnnData:
    if method == "polygon-nucleus":
        return build_expression(pts, nuclei().ids, nuclei().geometries)
    if method == "polygon-cell":
        return build_expression(pts, cells().ids, cells().geometries)
    if method == "proseg":
        return external_matrices(pts, work / "external", with_baysor=False)["proseg"]
    if method == "baysor":
        return external_matrices(pts, work / "external", with_baysor=True)["baysor"]
    if method == "fastreseg":  # on this slide's Proseg run, annotated on its own
        return fastreseg_on_proseg(pts, work / "external", work / "proseg-annotated.h5ad")
    empty = Polygons(*empty_shapes())
    nuc, cel = {"sp-nuclei": (nuclei(), None), "sp-cell": (empty, cells()),
                "sp-both": (nuclei(), cells())}[method]
    return assign_transcripts_to_polygons(work / "points", nuc, cel, ASSIGN_CFG)


def synthetic_score(kernel: str, fold: float, method: str) -> pd.DataFrame:
    work = SYN_RUNS / f"{kernel}-k{fold:g}"
    path = work / f"score-{method}.parquet"
    if not path.exists():
        work, p, pts = planted(kernel, fold)
        sc = slide_cells()
        scored = pd.Index(sc.sources.ids[sc.scored].astype(str))
        if method == "truth":
            t = synthetic_slide.score_truth(sc, p, syn_names())
        else:
            a = cached_h5ad(work / f"{method}.h5ad",
                            lambda: synthetic_matrix(method, work, pts))
            t = synthetic_slide.score(a, sc.sources, scored, syn_names())
        t.to_parquet(path)
        log.info("%s k=%g %s: %d scored cells", kernel, fold, method, len(t))
    return pd.read_parquet(path)


def synthetic(kernels, folds, methods) -> dict[str, pd.DataFrame]:
    for kernel in kernels:
        for fold in folds:
            for m in methods:
                synthetic_score(kernel, fold, m)
    pooled = {}
    if set(kernels) != set(KERNELS) or set(folds) != set(SYN_CFG.folds) \
            or set(methods) != set(SYN_METHODS):
        return pooled
    keep = synthetic_slide.selected(slide_cells(), reference(), SYN_CFG)
    on_partial = {}
    for kernel in KERNELS:
        scores = {(k, m): synthetic_score(kernel, k, m)
                  for k in SYN_CFG.folds for m in SYN_METHODS}
        # every method on the selected cells, partial ones on those they match; then, as
        # a check, every method on the cells the partial methods match too
        for out, partial in ((pooled, PARTIAL), (on_partial, ())):
            parts = synthetic_slide.tile_parts(scores, slide_cells(), syn_names(), SYN_CFG,
                                               keep=keep, partial=partial)
            log.info("%s: %d tiles, %d cells (%d near)", kernel, len(parts),
                     sum(len(p["near"]) for p in parts), sum(p["near"].sum() for p in parts))
            out[kernel], _ = synthetic_de.summarize(parts, syn_genes(), SYN_CFG,
                                                    methods=list(SYN_METHODS))
        pooled[kernel].to_parquet(SYN_RUNS / f"pooled-{kernel}.parquet")
        on_partial[kernel].to_parquet(SYN_RUNS / f"pooled-{kernel}-partial-cells.parquet")
    print("synthetic copies of:", ", ".join(syn_genes()))
    both = pd.concat(pooled, names=["kernel"])
    print(both[both["k"] == SYN_CFG.folds[0]].pivot_table(
        index="kernel", columns="method", values=["n_cells", "n_near"]).astype(int))
    print(both.pivot_table(index=["kernel", "k"], columns="method", values="lfc").round(2))
    print(f"every method on the cells {', '.join(PARTIAL)} matches:")
    print(pd.concat(on_partial, names=["kernel"]).pivot_table(
        index=["kernel", "k"], columns="method", values="lfc").round(2))
    return pooled


# ---- stage 4: figures ----------------------------------------------------------------------
# ---- stage 4: near vs far macrophage DE on genes of known answer -------------------------
DE_CFG = spurious_de.DEConfig()
ALVEOLAR = "Alveolar macrophage program"


def marker_de_run(
    mats: dict[str, ad.AnnData], positives: dict[str, int], negatives: list[str],
    groups: dict[str, str],
) -> tuple[pd.DataFrame, pd.DataFrame]:  # fmt: skip
    """The labelled DE table (long, ``method`` column) and the scores (index method) of
    run name -> matrix, every method on the selected macrophages every method but the
    partial ones has a row for."""
    sc = slide_cells()
    keep = synthetic_slide.selected(sc, reference(), SYN_CFG)
    counts = {m: spurious_de.nucleus_counts(a, sc.sources) for m, a in mats.items()}
    full = [c.obs_names for m, c in counts.items() if METHODS[m].synthetic not in PARTIAL]
    design = spurious_de.design_cells(sc, keep, full, min_cells=DE_CFG.min_cells)
    log.info("DE design: %d macrophages (%d near) in %d tiles", len(design),
             design["near"].sum(), design["tile"].nunique())
    tables, scores = [], {}
    for m, c in counts.items():
        t, scores[m] = spurious_de.near_far_de(c, design, positives, negatives, cfg=DE_CFG,
                                               n_cpus=16)
        rank = {g: i for i, g in enumerate(groups)}  # drawing order of the labelled genes
        tables.append(t.assign(method=m, group=t.index.map(groups).fillna(""),
                               order=t.index.map(rank).fillna(-1).astype(int)))
        log.info("%s: %s", m, scores[m].round(3).to_dict())
    calls = pd.concat(tables).rename_axis("gene").reset_index()
    return calls, pd.DataFrame(scores).T.rename_axis("method")


def de_stage() -> None:
    """``marker-de.parquet`` and ``marker-de-scores.parquet``: near vs far macrophage DE
    on the genes of known answer of the dataset (``de_genes``)."""
    if "de_genes" not in _D:
        log.info("%s has no genes of known answer: no DE stage", DATASET)
        return
    pos, neg_groups = _D["de_genes"]
    neg = [g for gs in neg_groups.values() for g in gs]
    groups = {**{g: ALVEOLAR for g in pos},
              **{g: grp for grp, gs in neg_groups.items() for g in gs}}
    calls, scores = marker_de_run(matrices(), pos, neg, groups)
    calls.to_parquet(RUNS / "marker-de.parquet")
    scores.to_parquet(RUNS / "marker-de-scores.parquet")
    print(scores[["tp", "fp", "fn", "precision", "recall", "f1", "fpr", "coverage"]].round(3))


def bench_name(entry) -> str:
    """File name of a ``playground.benchmark`` entry point in ``05-benchmark/``."""
    return next(name for name, draw in FIGURES.items() if draw is entry)


def figures() -> None:
    from playground.figures import (
        contamination_profiles,
        save_figure,
        tradeoff,
        umap_grid,
    )  # fmt: skip
    colors = {NAMES[m]: COLORS[m] for m in NAMES}
    run = BenchmarkRun(RUNS, dpi=DPI)

    def save(fig, rel: str) -> None:
        path = OUT / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        save_figure(fig, path, dpi=DPI)
        print("wrote", path)

    def matrix_path(m: str) -> Path:
        if m == "proseg":
            return RUNS / "external" / f"{PROSEG_RUN}.h5ad"
        return RUNS / "external" / f"{m}.h5ad" if m == "baysor" else RUNS / f"{m}.h5ad"

    mats = {NAMES[m]: ad.read_h5ad(cached_path(matrix_path(m))) for m in NAMES}
    save(umap_grid(run.annotated), "02-expression/proseg-umap.png")

    contam = {NAMES[m]: pd.read_parquet(cached_path(RUNS / f"{m}-contamination.parquet"))
              for m in NAMES}
    near_far = pd.DataFrame({m: contamination.near_far(t) for m, t in contam.items()}).T
    assigned = pd.DataFrame({m: {"assigned_fraction": contamination.assigned_fraction(
        filter_cells(a))} for m, a in mats.items()}).T
    pts = assigned.join(near_far)
    print(pts.round(4))
    save(tradeoff(pts, colors), "02-expression/precision-recall-tradeoff.png")
    profiles = {m: contamination.distance_profile(t) for m, t in contam.items()}
    fig = contamination_profiles(profiles, colors, near_um=contamination.DEFAULT_NEAR_UM,
                                 source=SOURCE)
    title = "Tumour" if SOURCE == TUMOR else SOURCE
    fig.axes[0].set_title(f"{title} markers in macrophages", loc="left")
    save(fig, "02-expression/precision-recall-tradeoff-by-dist.png")

    if (RUNS / "marker-de.parquet").exists():
        print(run.marker_de_scores[["tp", "fp", "fn", "precision", "recall", "f1", "fpr"]]
              .round(3))
        volcano = run.marker_de_volcano()
        save(volcano, "03-dge/precision-recall-de.png")
        save(volcano, f"05-benchmark/{bench_name(BenchmarkRun.marker_de_volcano)}")
        save(run.marker_de(), f"05-benchmark/{bench_name(BenchmarkRun.marker_de)}")

    # the 05-benchmark figures from the run dir alone, then the ground-truth ones
    print(run.quality.round(4))
    for path in export_all(run, OUT / "05-benchmark", only=(
            "assigned_and_high_quality", "spurious_coexpression", "umap_silhouette")):
        print("wrote", path)
    if any(SYN_RUNS.glob("pooled-*.parquet")):
        fig = run.synthetic_de()
        save(fig, "04-risks-check/leakage-vs-stripping-de.png")
        save(fig, f"05-benchmark/{bench_name(BenchmarkRun.synthetic_de)}")
    ground_truth_figures(save, colors)


def ground_truth_figures(save, colors: dict[str, str]) -> None:
    """The 05-benchmark/ground-truth figures, from the ground-truth stage."""
    from playground.figures import contamination_by_distance, detection_grid

    if not (GT_RUNS / "detection.parquet").exists():
        return
    order = list(NAMES.values())
    det = pd.read_parquet(GT_RUNS / "detection.parquet")
    det["method"] = det["method"].map(NAMES)
    by_conf = det.groupby(["method", "type", "confidence"])[["n", "detected", "correct"]] \
        .sum().reset_index()
    print(by_conf.pivot_table(index="method", columns=["type", "confidence"],
                              values="correct").reindex(order))
    save(detection_grid(by_conf, order, colors),
         "05-benchmark/ground-truth/1-detection-by-confidence.png")
    by_edit = det.groupby(["method", "type", "edited"])[["n", "detected", "correct"]] \
        .sum().reset_index()
    by_edit["confidence"] = np.where(by_edit["edited"], "edited", "unedited")
    fig = detection_grid(by_edit, order, colors, levels=("unedited", "edited"),
                         level_names={"unedited": "nuclei as in the input",
                                      "edited": "nuclei redrawn by hand"})
    fig.suptitle("Detected (pale) and correctly typed (solid), by whether the nucleus was "
                 "drawn by hand (edited) or kept from the input nuclei (unedited)",
                 x=0.01, ha="left", fontsize=10)
    save(fig, "05-benchmark/ground-truth/2-detection-edited-vs-unedited-nuclei.png")
    for i, (t, slug) in enumerate((("T cells", "t-cell"), (MACROPHAGES, "macrophage")), 3):
        c = pd.read_parquet(GT_RUNS / f"contamination-{t.lower().replace(' ', '-')}.parquet")
        names = {"manual": "Manual nuclei (truth)", **NAMES}
        sums = {names[m]: ground_truth.distance_summary(c[c["method"] == m])
                for m in ["manual", *NAMES]}
        fig = contamination_by_distance(sums, colors, reference="Manual nuclei (truth)",
                                        bins=ground_truth.BIN_LABELS, target=t)
        fig.suptitle(f"Tumour-marker counts in the cell holding each manually typed "
                     f"{(t[:-1] if t.endswith('s') else t).lower()} nucleus", x=0.01, ha="left",
                     fontsize=10)
        save(fig, f"05-benchmark/ground-truth/{i}-{slug}-tumour-contamination-vs-distance.png")
        print(t, pd.DataFrame({m: s.set_index("group")["mean"] for m, s in sums.items()})
              .T.round(4).to_string())


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=["matrices", "evals", "quality", "ground-truth", "synthetic",
                                  "de", "figures", "all"])
    p.add_argument("--kernel", action="append")
    p.add_argument("--fold", action="append", type=float)
    p.add_argument("--method", action="append")
    args = p.parse_args()
    RUNS.mkdir(parents=True, exist_ok=True)
    write_manifest(RUNS, list(NAMES), proseg_factorized=PROSEG_FACTORIZED, dataset=DATASET)
    if args.stage in ("matrices", "all"):
        for m, a in matrices().items():
            log.info("%s: %d cells, %.1f%% assigned", m, a.n_obs,
                     100 * contamination.assigned_fraction(a))
    if args.stage in ("evals", "all"):
        evals()
    if args.stage in ("quality", "all"):
        quality_evals()
    if args.stage in ("ground-truth", "all") and "ground_truth" in _D:
        ground_truth_evals()
    if args.stage in ("synthetic", "all"):
        synthetic(args.kernel or list(KERNELS), args.fold or list(SYN_CFG.folds),
                  args.method or list(SYN_METHODS))
    if args.stage in ("de", "all"):
        de_stage()
    if args.stage in ("figures", "all"):
        figures()


if __name__ == "__main__":
    main()
