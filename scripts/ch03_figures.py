"""Panels of the chapter 3 overview diagram, on the chapter 1 close-up.

Fits the study area as one tile (kernel learned, as ``learn_kernel`` does), keeps a few
EM snapshots, and draws one PNG per step of the diagram on the 60 µm box around the
macrophage of Figures 1 and 3. Run from the sesame-peanuts repo root:

    uv run python sesame-peanuts-blog/scripts/ch03_figures.py            # fit once, cached
    uv run python sesame-peanuts-blog/scripts/ch03_figures.py --refit

Writes ``sesame-peanuts-blog/imgs/ch03/step{1..5}-*.png`` and ``own-profile.png``.
"""

from __future__ import annotations

import argparse
import logging
import math
import pickle
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import shapely
import torch
from matplotlib.collections import PolyCollection
from matplotlib.patches import FancyArrowPatch

from playground.markers import LUNG_MARKERS, MACROPHAGES, TUMOR
from sesame_peanuts import AssignmentConfig, Polygons
from sesame_peanuts._celltypes import assign_points, seed_counts, seed_types
from sesame_peanuts._decision import decide, source_types
from sesame_peanuts._footprint import CELL, NUC, CloudEvaluator
from sesame_peanuts._model import _Engine, _spatial_start, _start_types
from sesame_peanuts._pipeline import Slide, _model_config, _prepare, read_tile
from sesame_peanuts._reader import TranscriptsElement, element_dir
from sesame_peanuts._sources import CELL_ONLY, NUCLEUS_AND_CELL, NUCLEUS_ONLY
from sesame_peanuts.config import Region
from slide_reader import SpatialXStore

log = logging.getLogger("ch03_figures")

BLOG = Path(__file__).resolve().parents[1]
REPO = BLOG.parent
OUT = BLOG / "imgs" / "ch03"
CACHE = REPO / "runs" / "blog-ch03" / "state.pkl"

STORE = Path("~/data/sp-ffpe-lung-cancer").expanduser()
TRANSCRIPTS = "sp-ffpe-lung-cancer_transcripts"
NUCLEI, CELLS = "cellpose-small-18px", "sp-ffpe-lung-cancer_segmentation"
MPP = 0.2125
STUDY_AREA = Region(x0=28500, x1=30900, y0=10200, y1=12600)
# the 60 µm box of Figures 1 and 3 (transeg-v1 walkthrough), store px (x0, x1, y0, y1)
BOX = np.array([28860.2388, 29142.5917, 10239.3368, 10521.6898])
SIDE_UM = (BOX[1] - BOX[0]) * MPP
GRID_UM = 0.25
SNAP_AT = (9, 49)  # EM iterations snapshotted besides the start and the end
STRIP = (9, 49, "final")  # EM states drawn after the cell-outline baseline
ARROW_UM = 9.0

TYPE_COLORS = {  # same as Figure 3
    TUMOR: "#2f6fd6", MACROPHAGES: "#d0457a", "T cells": "#128a62",
    "Endothelial cells": "#e0a020", "Fibroblasts": "#9a6a3a", "Mast cells": "#7b4fd6",
    "B cells": "#17a2b8", "Smooth muscle cells": "#7a8290", "Alveolar cells": "#93b83a",
    "Respiratory ciliated cells": "#c06a2b",
}
OTHER, BACKGROUND, UNSEEDED = "#9aa0ad", "#c9cbd3", "#eceef3"
EDGE = "#9aa0ad"


# --- compute ---------------------------------------------------------------------------
def name_groups(profiles: np.ndarray, groups: np.ndarray, genes: np.ndarray) -> np.ndarray:
    """Display name per cell-type group: the marker set most enriched in it (log ratio to
    the mean over groups). Only labels the figures; the model never sees markers."""
    ids = np.unique(groups)
    prof = np.stack([profiles[groups == g].mean(0) for g in ids])
    lr = np.log(prof + 1e-9) - np.log(prof.mean(0, keepdims=True) + 1e-9)
    sets = {t: np.isin(genes, m) for t, m in LUNG_MARKERS.items() if np.isin(genes, m).any()}
    score = np.stack([lr[:, s].mean(1) for s in sets.values()], 1)
    names = np.array(list(sets))[score.argmax(1)].astype(object)
    for n in set(names):  # keep names unique
        dup = np.flatnonzero(names == n)
        if len(dup) > 1:
            for j, i in enumerate(dup[np.argsort(-score[dup, list(sets).index(n)])][1:], 2):
                names[i] = f"{n} {j}"
    return names


def snapshot(eng, r, r0, data, groups, zoom_t) -> dict:
    q = eng.q.cpu().numpy()
    types = source_types(q, groups)
    a, _ = decide(r.cpu().numpy(), r0.cpu().numpy(), data.pair_t, data.pair_c,
                  data.n_transcripts, source_type=types)
    return {"assignment": a, "types": types, "q": q, "n_cg": eng.n_cg.cpu().numpy(),
            "phi": eng.phi.cpu().numpy(), "zoom": a[zoom_t]}


def grid_cloud(data, src: int, kernel, device: str) -> np.ndarray:
    """Cloud density f of one source on a grid over the box (per µm²)."""
    step = GRID_UM / MPP
    gx = np.arange(BOX[0] + step / 2, BOX[1], step)
    gy = np.arange(BOX[2] + step / 2, BOX[3], step)
    xx, yy = np.meshgrid(gx, gy)
    ev = CloudEvaluator(data.footprints, np.full(xx.size, src),
                        np.column_stack([xx.ravel(), yy.ravel()]), device=device)
    nuc_c, cell_c = (ev.densities(p, "core", kernel.sigma).cpu().numpy() for p in (NUC, CELL))
    nuc_t, cell_t = (ev.densities(p, "tail", kernel.ell).cpu().numpy() for p in (NUC, CELL))
    w = kernel.w_nuc if data.sources.has_nucleus[src] else 0.0
    f = ((1 - kernel.rho) * (w * nuc_c + (1 - w) * cell_c)
         + kernel.rho * (w * nuc_t + (1 - w) * cell_t))
    return (f / MPP**2).reshape(xx.shape)


def compute(device: str) -> dict:
    store = SpatialXStore(STORE)
    config = AssignmentConfig(mpp=MPP)
    slide = Slide(
        transcripts=TranscriptsElement(
            element_dir(STORE, "points", store.element_id("points", TRANSCRIPTS))),
        nuclei=Polygons(*store.polygons(NUCLEI).cells()),
        cells=Polygons(*store.polygons(CELLS).cells()),
        mpp=MPP,
    )
    tile = read_tile(slide, STUDY_AREA, config.margin_um / MPP)
    data = _prepare(tile, MPP, config.nucleus_margin_px)
    cfg = replace(_model_config(config), n_iter=config.calibration_n_iter, learn_kernel=True)
    seed = seed_types(seed_counts(data), data.genes, is_control=data.is_control,
                      min_counts=cfg.min_counts, min_cells=cfg.min_type_cells,
                      resolution=cfg.type_resolution, merge_distance=cfg.type_merge_distance,
                      prior=cfg.type_prior, seed=cfg.seed)
    groups = np.asarray(seed.groups)
    zoom_t = np.flatnonzero((data.x >= BOX[0]) & (data.x < BOX[1])
                            & (data.y >= BOX[2]) & (data.y < BOX[3]))

    # the loop of ``_model.fit``, with snapshots
    eng = _Engine(data, cfg)
    r, r0 = _spatial_start(eng)
    _start_types(eng, seed)
    snaps = {"start": snapshot(eng, r, r0, data, groups, zoom_t)}
    for it in range(cfg.n_iter):
        logw, logw0 = eng.log_weights(r, eng.density())
        r_new, r0_new, _ = eng.normalize(logw, logw0)
        delta = (float((r_new - r).abs().sum()) + float((r0_new - r0).abs().sum())) / eng.M
        r = (1 - cfg.damping) * r + cfg.damping * r_new
        r0 = (1 - cfg.damping) * r0 + cfg.damping * r0_new
        eng.update_counts(r, r0)
        eng.update_types()
        if (it + 1) % cfg.weights_every == 0:
            eng.update_weights(r)
        if (it + 1) % cfg.kernel_every == 0:
            eng.update_scale(r, "core")
            eng.update_scale(r, "tail")
        if it in SNAP_AT:
            snaps[it] = snapshot(eng, r, r0, data, groups, zoom_t)
        if delta < cfg.tol and it >= 2 * cfg.kernel_every:
            break
    snaps["final"] = snapshot(eng, r, r0, data, groups, zoom_t)
    log.info("EM stopped after %d iterations; kernel %s", it + 1, eng.kernel.in_um(MPP))

    src = data.sources
    centre = np.array([(BOX[0] + BOX[1]) / 2, (BOX[2] + BOX[3]) / 2])
    hot = int(np.argmin(np.hypot(*(src.position - centre).T)))
    return {
        "data": data, "seed": seed, "groups": groups, "zoom_t": zoom_t, "snaps": snaps,
        "kernel": eng.kernel, "alpha": cfg.alpha, "hot": hot,
        "names": name_groups(seed.profiles, groups, data.genes),
        "owner": assign_points(data.x, data.y, src.cell),
        "r": r.cpu().numpy(), "r0": r0.cpu().numpy(),
        "cloud": grid_cloud(data, hot, eng.kernel, device),
        "raw_nuclei": tile.nuclei[1], "raw_cells": tile.cells[1],
    }


# --- drawing helpers -------------------------------------------------------------------
def xy(x, y):
    return (np.asarray(x) - BOX[0]) * MPP, (np.asarray(y) - BOX[2]) * MPP


def rings(geoms) -> list[np.ndarray | None]:
    out = []
    for g in geoms:
        if g is None or g.is_empty:
            out.append(None)
            continue
        poly = max(getattr(g, "geoms", [g]), key=lambda p: p.area)
        out.append(np.column_stack(xy(*np.asarray(poly.exterior.coords).T)))
    return out


def visible(geoms) -> np.ndarray:
    b = shapely.box(BOX[0], BOX[2], BOX[1], BOX[3])
    return np.flatnonzero([g is not None and g.intersects(b) for g in geoms])


def polys(ax, geoms, faces="none", edges=EDGE, lw=0.6, alpha=1.0, z=1) -> None:
    rr = rings(geoms)
    keep = [p for p in rr if p is not None]
    if not keep:
        return
    if not isinstance(faces, str):
        faces = [f for f, p in zip(faces, rr) if p is not None]
    ax.add_collection(PolyCollection(keep, facecolors=faces, edgecolors=edges,
                                     linewidths=lw, alpha=alpha, zorder=z))


def frame(ax, title: str = "", scale_bar: bool = True) -> None:
    ax.set_xlim(0, SIDE_UM)
    ax.set_ylim(SIDE_UM, 0)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    if title:
        ax.set_title(title, loc="left", fontsize=10)
    if scale_bar:
        ax.plot([SIDE_UM - 12, SIDE_UM - 2], [SIDE_UM - 3, SIDE_UM - 3], color="k", lw=2,
                zorder=6)
        ax.text(SIDE_UM - 7, SIDE_UM - 4.2, "10 µm", ha="center", fontsize=7, zorder=6)


def legend(ax, colors: dict, loc="lower left", marker="o", **kw) -> None:
    handles = [plt.Line2D([], [], ls="", marker=marker, color=c, label=k, markersize=6)
               for k, c in colors.items()]
    ax.legend(handles=handles, loc=loc, fontsize=7, frameon=True, framealpha=0.9, **kw)


def type_color(name) -> str:
    if not isinstance(name, str) or name == "":
        return BACKGROUND
    return TYPE_COLORS.get(name.rsplit(" ", 1)[0] if name[-1].isdigit() else name, OTHER)


def save(fig, name: str) -> None:
    path = OUT / name
    fig.savefig(path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    log.info("wrote %s", path)


class Scene:
    def __init__(self, s: dict) -> None:
        self.s = s
        self.data = s["data"]
        self.src = self.data.sources
        self.vis = visible(self.src.cell)
        self.hot = s["hot"]
        self.genes = self.data.genes[self.data.gene]

    def type_name(self, snap: str) -> np.ndarray:
        """Display name of every source's type in ``snap``."""
        return self.s["names"][self.s["snaps"][snap]["types"]]

    def assigned_name(self, snap: str) -> np.ndarray:
        """Display type of the source each zoom transcript went to ('' = background)."""
        a = self.s["snaps"][snap]["zoom"]
        return np.where(a >= 0, self.type_name(snap)[np.maximum(a, 0)], "")

    def hot_outline(self, ax, lw=1.8, color=None) -> None:
        polys(ax, [self.src.cell[self.hot]], edges=color or TYPE_COLORS[MACROPHAGES], lw=lw,
              z=4)

    def tumour_in_hot(self) -> np.ndarray:
        """Zoom indices of tumour-marker transcripts inside the macrophage outline."""
        zt = self.s["zoom_t"]
        return np.flatnonzero(np.isin(self.genes[zt], LUNG_MARKERS[TUMOR])
                              & (self.s["owner"][zt] == self.hot))


# --- panels ----------------------------------------------------------------------------
def step1_cells(sc: Scene) -> None:
    """Nucleus + membrane outlines -> one list of cells."""
    s, src = sc.s, sc.src
    fig, axes = plt.subplots(1, 2, figsize=(8, 4.2))
    ax = axes[0]
    cells = [g for g in s["raw_cells"] if g is not None]
    nuclei = [g for g in s["raw_nuclei"] if g is not None]
    polys(ax, [cells[i] for i in visible(cells)], faces="#f6f7fa", edges="#ffb000", lw=0.9)
    polys(ax, [nuclei[i] for i in visible(nuclei)], faces="#5c6bc0", edges="#3a3d7a",
          lw=0.5, alpha=0.55, z=2)
    legend(ax, {"membrane": "#ffb000", "nucleus": "#5c6bc0"}, marker="s")
    frame(ax, "input: two segmentations")

    ax = axes[1]
    kind_colors = {NUCLEUS_AND_CELL: "#8fb3e8", NUCLEUS_ONLY: "#f2b36b", CELL_ONLY: "#b7a6e8"}
    vis = sc.vis
    polys(ax, src.cell[vis], faces=[kind_colors[k] for k in src.kind[vis]], edges="white",
          lw=1.0)
    polys(ax, src.nucleus[vis], faces="#3a3d7a", edges="none", alpha=0.5, z=2)
    sc.hot_outline(ax)
    legend(ax, {"nucleus + membrane": kind_colors[NUCLEUS_AND_CELL],
                "nucleus only": kind_colors[NUCLEUS_ONLY],
                "membrane only": kind_colors[CELL_ONLY]}, marker="s")
    frame(ax, f"output: {len(vis)} cells")
    fig.tight_layout()
    save(fig, "step1-cells.png")


def draw_cloud(sc: Scene, ax, edges="#5c6070") -> None:
    """The macrophage's cloud over the cell outlines."""
    cloud = sc.s["cloud"]
    shown = np.where(cloud >= cloud.max() * 1e-3, cloud, np.nan)
    ax.imshow(shown / cloud.max(), cmap="magma_r", extent=(0, SIDE_UM, SIDE_UM, 0),
              norm=matplotlib.colors.LogNorm(vmin=1e-3, vmax=1))
    polys(ax, sc.src.cell[sc.vis], edges=edges, lw=0.45, z=2)
    sc.hot_outline(ax)


def pull_curve(k, d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Core and tail of the learned kernel at distances ``d`` (µm), relative to d = 0."""
    sigma, ell, rho = k.sigma * MPP, k.ell * MPP, k.rho
    core = (1 - rho) * np.exp(-(d**2) / (2 * sigma**2)) / (2 * math.pi * sigma**2)
    tail = rho * np.exp(-d / ell) / (2 * math.pi * ell**2)
    top = core[0] + tail[0]
    return core / top, tail / top


def step2_reach(sc: Scene) -> None:
    """The macrophage's cloud and the learned pull-vs-distance curve."""
    k = sc.s["kernel"]
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 4.2), gridspec_kw={"width_ratios": [1, 1.05]})
    ax = axes[0]
    draw_cloud(sc, ax)
    frame(ax, "the macrophage's arm (its cloud)")

    ax = axes[1]
    sigma, ell, rho = k.sigma * MPP, k.ell * MPP, k.rho
    d = np.linspace(0, 12, 400)
    core, tail = pull_curve(k, d)
    ax.semilogy(d, core + tail, color="k", lw=2, label="pull")
    ax.semilogy(d, np.maximum(core, 1e-6), color="#4338a8", ls="--",
                label=f"core: {sigma:.2f} µm (imaging noise)")
    ax.semilogy(d, np.maximum(tail, 1e-6), color=TYPE_COLORS[MACROPHAGES], ls="--",
                label=f"tail: {ell:.2f} µm, {100 * rho:.0f}% of mRNA (3D spread)")
    ax.set_ylim(1e-4, 1.5)
    ax.set_xlim(0, 12)
    ax.set_xlabel("distance from the cell (µm)")
    ax.set_ylabel("pull, relative")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=7, frameon=False, loc="upper right")
    ax.set_title("learned once, shared by every cell", loc="left", fontsize=10)
    fig.tight_layout()
    save(fig, "step2-reach.png")


def step3_profiles(sc: Scene) -> None:
    """Seeded type of every cell, and the cluster profiles over marker genes."""
    s, seed = sc.s, sc.s["seed"]
    names, groups, genes = s["names"], s["groups"], sc.data.genes
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.2), gridspec_kw={"width_ratios": [1, 1.25]})
    ax = axes[0]
    vis = sc.vis
    labels = seed.labels[vis]
    seeded = [names[groups[k]] if k >= 0 else "" for k in labels]
    polys(ax, sc.src.cell[vis], faces=[type_color(t) if t else UNSEEDED for t in seeded],
          edges="white", lw=0.9, alpha=0.85)
    sc.hot_outline(ax, color="k")
    present = [t for t in dict.fromkeys(seeded) if t]
    legend(ax, {**{t: type_color(t) for t in present}, "too few nuclear counts": UNSEEDED},
           marker="s", loc="upper left")
    frame(ax, "each cell starts from its cluster")

    ax = axes[1]
    show_types = [t for t in (TUMOR, MACROPHAGES, "T cells", "Endothelial cells",
                              "Fibroblasts", "Smooth muscle cells")
                  if any(str(n).startswith(t) for n in names)]
    cols = [(t, g) for t in show_types for g in LUNG_MARKERS[t][:4] if g in set(genes)]
    gidx = [int(np.flatnonzero(genes == g)[0]) for _, g in cols]
    order = np.argsort([str(names[groups[k]]) for k in range(len(seed.profiles))], kind="stable")
    m = seed.profiles[np.ix_(order, gidx)]
    ax.imshow(m / m.max(0, keepdims=True), cmap="Purples", aspect="auto", vmin=0, vmax=1)
    n_cells = np.bincount(seed.labels[seed.labels >= 0], minlength=len(seed.profiles))
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{names[groups[k]]} ({n_cells[k]})" for k in order], fontsize=7)
    for tick, k in zip(ax.get_yticklabels(), order):
        tick.set_color(type_color(names[groups[k]]))
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([g for _, g in cols], rotation=60, ha="right", fontsize=7)
    for tick, (t, _) in zip(ax.get_xticklabels(), cols):
        tick.set_color(type_color(t))
    ax.set_title("cluster profiles from nuclear counts (scaled per gene)", loc="left",
                 fontsize=10)
    fig.tight_layout()
    save(fig, "step3-profiles.png")


def per_type_pulls(sc: Scene, i: int) -> list[tuple[int, float]]:
    """(source, posterior) of the strongest candidate of each cell type for transcript
    ``i``, strongest first; the posterior is summed over that type's candidates."""
    data, names = sc.data, sc.type_name("final")
    idx = np.flatnonzero(data.pair_t == i)
    post, cand = sc.s["r"][idx], data.pair_c[idx]
    out = []
    for t in dict.fromkeys(names[cand]):
        m = names[cand] == t
        out.append((int(cand[m][np.argmax(post[m])]), float(post[m].sum())))
    return sorted(out, key=lambda p: -p[1])


def pick_transcript(sc: Scene) -> int | None:
    """A tumour-marker transcript inside the macrophage that ends at a tumour cell, where
    the macrophage pulls hardest while the two pulls point in clearly different ways."""
    s, data, src = sc.s, sc.data, sc.src
    zt = s["zoom_t"]
    names = sc.type_name("final")
    final = s["snaps"]["final"]["assignment"]
    best, best_share = None, -1.0
    for j in sc.tumour_in_hot():
        i = int(zt[j])
        if final[i] < 0 or not str(names[final[i]]).startswith(TUMOR):
            continue
        pulls = dict((str(names[c]), (c, p)) for c, p in per_type_pulls(sc, i))
        if TUMOR not in pulls or MACROPHAGES not in pulls:
            continue
        here = np.array([data.x[i], data.y[i]])
        u, v = (src.position[pulls[t][0]] - here for t in (TUMOR, MACROPHAGES))
        cos = float(u @ v / (np.linalg.norm(u) * np.linalg.norm(v) + 1e-9))
        share = pulls[MACROPHAGES][1]
        if cos < 0.3 and share > best_share:
            best, best_share = i, share
    return best


def draw_tug(sc: Scene, ax, fontsize: float = 8, length: float = ARROW_UM) -> int | None:
    """Cells filled by type, and arrows from one contested transcript towards the
    strongest cell of each type, thick as that type's share. Returns the transcript."""
    s, data, src = sc.s, sc.data, sc.src
    names = sc.type_name("final")
    polys(ax, src.cell[sc.vis], faces=[type_color(names[i]) for i in sc.vis], edges="white",
          lw=0.8, alpha=0.3)
    sc.hot_outline(ax)
    i = pick_transcript(sc)
    if i is None:
        return None
    tx, ty = xy(data.x[i], data.y[i])
    pulls = per_type_pulls(sc, i)
    for c, share in [p for p in pulls[:3] if p[1] >= 0.01]:
        cx, cy = xy(*src.position[c])
        d = np.hypot(cx - tx, cy - ty) or 1.0
        ex, ey = tx + length * (cx - tx) / d, ty + length * (cy - ty) / d
        col = type_color(names[c])
        ax.add_patch(FancyArrowPatch((tx, ty), (ex, ey), arrowstyle="-|>",
                                     mutation_scale=7 + 9 * share, lw=0.8 + 4 * share,
                                     color=col, shrinkA=3, shrinkB=0, zorder=5))
        lx, ly = tx + (length + 2.6) * (cx - tx) / d, ty + (length + 2.6) * (cy - ty) / d
        ax.text(lx, ly, f"{100 * share:.0f}%", ha="center", va="center", fontsize=fontsize,
                color=col, fontweight="bold", zorder=6,
                bbox={"fc": "white", "ec": "none", "alpha": 0.8, "pad": 0.6})
    ax.scatter([tx], [ty], marker="*", s=170, c="k", ec="white", lw=0.8, zorder=7)
    log.info("contested %s transcript: %s, background %.3f", sc.genes[i],
             [(str(names[c]), round(p, 3)) for c, p in pulls], float(s["r0"][i]))
    return i


def step4_tug(sc: Scene) -> None:
    """One contested transcript, and the tumour-marker transcripts inside the macrophage
    over the EM rounds."""
    s, data, src = sc.s, sc.data, sc.src
    fig = plt.figure(figsize=(15, 4.4))
    gs = fig.add_gridspec(1, 5, width_ratios=[1.35, 1, 1, 1, 1], wspace=0.08)

    ax = fig.add_subplot(gs[0])
    i = draw_tug(sc, ax)
    if i is not None:
        ax.text(1.5, 1.5, f"background: {100 * float(s['r0'][i]):.0f}%", ha="left",
                va="top", fontsize=8, color="#52514e", zorder=6,
                bbox={"fc": "white", "ec": "none", "alpha": 0.8, "pad": 0.8})
    frame(ax, "tug of war" if i is None else f"tug of war over one {sc.genes[i]} transcript")
    names = sc.type_name("final")

    zt = s["zoom_t"]
    inside = sc.tumour_in_hot()
    px, py = xy(data.x[zt][inside], data.y[zt][inside])
    owner = s["owner"][zt][inside]
    by_outline = np.where(owner >= 0, names[np.maximum(owner, 0)], "")
    strips = [("inside the cell outline", by_outline)] + [
        (f"round {key + 1}" if isinstance(key, int) else "converged",
         sc.assigned_name(key)[inside]) for key in STRIP]
    for col, (title, t) in enumerate(strips, start=1):
        ax = fig.add_subplot(gs[col])
        polys(ax, src.cell[sc.vis], edges="#c4c7cf", lw=0.5)
        sc.hot_outline(ax, lw=1.4)
        ax.scatter(px, py, c=[type_color(x) for x in t], s=14, ec="white", lw=0.3, zorder=5)
        t = t.astype(str)
        kept = int(np.char.startswith(t, MACROPHAGES).sum())
        moved = int(np.char.startswith(t, TUMOR).sum())
        frame(ax, f"{title}\n{kept} macrophage · {moved} tumour", scale_bar=False)
        ax.title.set_fontsize(9)
        if col == 1:
            legend(ax, {"→ macrophage": TYPE_COLORS[MACROPHAGES],
                        "→ tumour cell": TYPE_COLORS[TUMOR],
                        "→ background (unclaimed)": BACKGROUND})
    save(fig, "step4-tug-of-war.png")


def step5_final(sc: Scene) -> None:
    """Every transcript coloured by the type of its cell: outline vs sesame-peanuts."""
    s, data, src = sc.s, sc.data, sc.src
    zt = s["zoom_t"]
    gx, gy = xy(data.x[zt], data.y[zt])
    owner = s["owner"][zt]
    names = sc.type_name("final")
    by_outline = np.where(owner >= 0, names[np.maximum(owner, 0)], "")
    by_cloud = sc.assigned_name("final")
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.4))
    for ax, t, title in ((axes[0], by_outline, "inside the cell outline"),
                         (axes[1], by_cloud, "sesame-peanuts")):
        polys(ax, src.cell[sc.vis], edges="#c4c7cf", lw=0.5)
        sc.hot_outline(ax, lw=1.4)
        bg = t == ""
        ax.scatter(gx[bg], gy[bg], c=BACKGROUND, s=2, lw=0, zorder=2)
        ax.scatter(gx[~bg], gy[~bg], c=[type_color(x) for x in t[~bg]], s=3, lw=0, zorder=3)
        tum = np.isin(sc.genes[zt], LUNG_MARKERS[TUMOR]) & (owner == sc.hot)
        n_mac = int(np.char.startswith(t[tum].astype(str), MACROPHAGES).sum())
        frame(ax, f"{title}\n{n_mac} tumour-marker transcripts in the macrophage")
    present = [n for n in dict.fromkeys(names[sc.vis]) if isinstance(n, str)]
    legend(axes[1], {**{n: type_color(n) for n in present}, "background": BACKGROUND},
           loc="upper left")
    fig.tight_layout()
    save(fig, "step5-final.png")


def own_profile(sc: Scene) -> None:
    """Macrophages' own profile vs their cluster's, for macrophage markers: the spread is
    the up- and down-regulation that a pinned profile would erase."""
    s, data = sc.s, sc.data
    snap = s["snaps"]["final"]
    names = sc.type_name("final")
    n_cg, mu = snap["n_cg"], snap["q"] @ snap["phi"]
    n_c = n_cg.sum(1)
    mac = np.flatnonzero(np.char.startswith(names.astype(str), MACROPHAGES) & (n_c >= 100))
    theta = (n_cg + s["alpha"] * mu) / (n_c[:, None] + s["alpha"])
    genes = [g for g in LUNG_MARKERS[MACROPHAGES] if g in set(data.genes)][:5]
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    for j, g in enumerate(genes):
        k = int(np.flatnonzero(data.genes == g)[0])
        ratio = np.log2(theta[mac, k] / mu[mac, k])
        jitter = (np.random.default_rng(j).random(len(mac)) - 0.5) * 0.5
        ax.scatter(j + jitter, ratio, s=6, color=TYPE_COLORS[MACROPHAGES], alpha=0.5, lw=0)
        ax.hlines(np.median(ratio), j - 0.3, j + 0.3, color="k", lw=1.5)
    ax.axhline(0, color=OTHER, lw=1, ls="--")
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes)
    ax.set_ylabel("log₂ (own profile / cluster profile)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"{len(mac)} macrophages (≥ 100 transcripts) keep their own levels",
                 loc="left", fontsize=10)
    fig.tight_layout()
    save(fig, "own-profile.png")


OVERVIEW_SIZE = (19.0, 6.4)  # inches
OVERVIEW_PANEL = 0.52  # panel height, fraction of the figure height
OVERVIEW_BOTTOM = 0.2  # panel bottom; captions sit below
OVERVIEW_GAP = 0.034  # between panels, fraction of the figure width


def overview(sc: Scene) -> None:
    """Figure 4: the five steps on the close-up, space and expression bracketed, with the
    loop of step 4 drawn out."""
    s, data, src = sc.s, sc.data, sc.src
    fig = plt.figure(figsize=OVERVIEW_SIZE)
    w_fig, h_fig = OVERVIEW_SIZE
    side = OVERVIEW_PANEL * h_fig / w_fig
    left = (1 - 5 * side - 4 * OVERVIEW_GAP) / 2
    x0 = [left + k * (side + OVERVIEW_GAP) for k in range(5)]
    top = OVERVIEW_BOTTOM + OVERVIEW_PANEL
    axes = [fig.add_axes((x, OVERVIEW_BOTTOM, side, OVERVIEW_PANEL)) for x in x0]
    names = sc.type_name("final")
    vis = sc.vis

    # 1 -- cells
    ax = axes[0]
    nuclei = [g for g in s["raw_nuclei"] if g is not None]
    polys(ax, src.cell[vis], faces="#f3f4f8", edges="#ffb000", lw=0.9)
    polys(ax, [nuclei[i] for i in visible(nuclei)], faces="#5c6bc0", edges="none",
          alpha=0.55, z=2)
    sc.hot_outline(ax)

    # 2 -- reach
    ax = axes[1]
    draw_cloud(sc, ax, edges="#8a8f9c")
    ins = ax.inset_axes((0.64, 0.68, 0.33, 0.29))
    d = np.linspace(0, 10, 300)
    core, tail = pull_curve(s["kernel"], d)
    ins.semilogy(d, core + tail, color="k", lw=1.6)
    ins.set_ylim(1e-3, 1.5)
    ins.set_xlim(0, 10)
    ins.set_xticks([0, 5, 10])
    ins.set_yticks([])
    ins.set_xlabel("µm", fontsize=7, labelpad=0)
    ins.set_ylabel("pull", fontsize=7, labelpad=1)
    ins.tick_params(labelsize=6, length=2, pad=1)
    ins.set_facecolor((1, 1, 1, 0.92))

    # 3 -- starting profiles
    ax = axes[2]
    seed = s["seed"]
    seeded = [s["names"][s["groups"][k]] if k >= 0 else "" for k in seed.labels[vis]]
    polys(ax, src.cell[vis], faces=[type_color(t) if t else UNSEEDED for t in seeded],
          edges="white", lw=0.9, alpha=0.85)
    sc.hot_outline(ax, color="k")

    # 4 -- tug of war
    ax = axes[3]
    draw_tug(sc, ax, fontsize=10, length=12.0)
    ax.text(SIDE_UM / 2, SIDE_UM - 2, "pull = reach × size × cell profile", ha="center",
            va="bottom", fontsize=9.5, zorder=8,
            bbox={"fc": "white", "ec": "#c4c7cf", "boxstyle": "round,pad=0.35"})

    # 5 -- final call
    ax = axes[4]
    zt = s["zoom_t"]
    gx, gy = xy(data.x[zt], data.y[zt])
    t = sc.assigned_name("final")
    polys(ax, src.cell[vis], edges="#c4c7cf", lw=0.5)
    sc.hot_outline(ax, lw=1.4)
    bg = t == ""
    ax.scatter(gx[bg], gy[bg], c=BACKGROUND, s=1.5, lw=0, zorder=2)
    ax.scatter(gx[~bg], gy[~bg], c=[type_color(x) for x in t[~bg]], s=2.2, lw=0, zorder=3)

    for ax in axes:
        frame(ax, scale_bar=ax is axes[4])

    titles = ["1  Build the cells", "2  Learn the arm's reach", "3  Initialize cell profiles",
              "4  Tug of war", "5  Final call"]
    captions = [
        "Merge nucleus and membrane\noutlines into one list of cells.",
        "Decide where a cell may reclaim its\ntranscripts, and how its pull drops off.",
        "Leiden-cluster the nuclear counts;\neach cell starts from its cluster.",
        "",
        "Each transcript goes to one cell\nor background → CELL×GENE matrix.",
    ]
    for x, title, cap in zip(x0, titles, captions):
        fig.text(x, top + 0.025, title, fontsize=13, fontweight="bold", ha="left",
                 va="bottom")
        fig.text(x, OVERVIEW_BOTTOM - 0.03, cap, fontsize=10, ha="left", va="top",
                 color="#3a3d4a", linespacing=1.35)

    # step 4's loop, drawn under its panel
    cx, cy = x0[3] + side / 2, OVERVIEW_BOTTOM - 0.1
    box = {"fc": "#f3f4f8", "ec": "#9aa0ad", "boxstyle": "round,pad=0.4"}
    left_box = fig.text(cx - side * 0.27, cy, "reassign\ntranscripts", ha="center",
                        va="center", fontsize=9.5, bbox=box)
    right_box = fig.text(cx + side * 0.27, cy, "update each\ncell's profile", ha="center",
                         va="center", fontsize=9.5, bbox=box)
    for start, end, rad in (((cx - side * 0.12, cy + 0.035), (cx + side * 0.12, cy + 0.035), -0.5),
                            ((cx + side * 0.12, cy - 0.035), (cx - side * 0.12, cy - 0.035), -0.5)):
        fig.add_artist(FancyArrowPatch(start, end, transform=fig.transFigure,
                                       connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
                                       mutation_scale=12, lw=1.4, color="#3a3d4a"))
    del left_box, right_box

    # arrows between the steps
    for k in range(4):
        y = OVERVIEW_BOTTOM + OVERVIEW_PANEL / 2
        fig.add_artist(FancyArrowPatch((x0[k] + side + 0.004, y), (x0[k + 1] - 0.004, y),
                                       transform=fig.transFigure, arrowstyle="-|>",
                                       mutation_scale=18, lw=2, color="#3a3d4a"))

    # brackets: steps 1-2 model space, steps 3-4 model expression
    y = top + 0.12
    for a, b, label in ((0, 1, "where a cell's transcripts land  (space)"),
                        (2, 3, "which genes a cell makes  (expression)")):
        xa, xb = x0[a], x0[b] + side
        fig.add_artist(plt.Line2D([xa, xa, xb, xb], [y - 0.02, y, y, y - 0.02],
                                  transform=fig.transFigure, color="#3a3d4a", lw=1.2))
        fig.text((xa + xb) / 2, y + 0.012, label, ha="center", va="bottom", fontsize=11,
                 color="#3a3d4a", style="italic")

    # one legend for the cell-type colours of panels 3-5
    present = [n for n in dict.fromkeys(names[vis]) if isinstance(n, str)]
    handles = [plt.Line2D([], [], ls="", marker="s", color=type_color(n), label=n,
                          markersize=8) for n in present]
    handles += [plt.Line2D([], [], ls="", marker="s", color=UNSEEDED, markeredgecolor=EDGE,
                           label="too few nuclear counts", markersize=8),
                plt.Line2D([], [], ls="", marker="s", color=BACKGROUND, label="background",
                           markersize=8)]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False,
               fontsize=9.5, bbox_to_anchor=(0.5, -0.005))
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"overview.{ext}", dpi=220, bbox_inches="tight",
                    facecolor="white")
    plt.close(fig)
    log.info("wrote %s", OUT / "overview.png")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--refit", action="store_true")
    p.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    args = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
    if args.refit or not CACHE.exists():
        state = compute(args.device)
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        CACHE.write_bytes(pickle.dumps(state))
    else:
        state = pickle.loads(CACHE.read_bytes())
    OUT.mkdir(parents=True, exist_ok=True)
    sc = Scene(state)
    log.info("macrophage %s: final type %s", sc.src.ids[sc.hot], sc.type_name("final")[sc.hot])
    for draw in (step1_cells, step2_reach, step3_profiles, step4_tug, step5_final, own_profile,
                 overview):
        draw(sc)


if __name__ == "__main__":
    main()
