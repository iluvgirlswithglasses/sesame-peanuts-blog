"""Derives the breast and kidney marker lists of ``playground.markers`` from the
supplementary data of two papers; prints them as Python.

- Breast: Janesick et al. 2023, Nat Commun 14, 8353 (doi.org/10.1038/s41467-023-43458-x),
  source data of Fig. 3k: the z-scored mean expression of the 313 panel genes in each
  Xenium cell type. A gene marks the type where its z-score is highest; each type keeps
  its top ``TOP`` genes, and subtypes are pooled into coarse types (hybrid, unlabelled
  and proliferating-tumour clusters dropped).
- Kidney: Lake et al. 2023, Nature 619, 585-594 (doi.org/10.1038/s41586-023-05769-3),
  Supplementary Table 5 (curated snCv3 cell type marker genes): the "Positive Markers"
  of every subclass, pooled by level-1 subclass; immune subclasses kept apart.

    curl -sLO https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-43458-x/MediaObjects/41467_2023_43458_MOESM4_ESM.xlsx
    curl -sLO https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-05769-3/MediaObjects/41586_2023_5769_MOESM6_ESM.zip
    unzip 41586_2023_5769_MOESM6_ESM.zip
    uv run --no-project --with pandas --with openpyxl python ch02_markers.py \\
        41467_2023_43458_MOESM4_ESM.xlsx "2021-07-12390D-s6/2021-07-12390D-Supplementary Table 5.xlsx"
"""

from __future__ import annotations

import sys

import pandas as pd

TOP = 6  # breast: genes kept per heatmap cell type

# Janesick Fig. 3k column -> coarse type (None: dropped)
BREAST_TYPES = {
    # the proliferating tumour's top genes are cell-cycle genes (MKI67, TOP2A, ...), which
    # dividing immune cells share: kept out of the tumour markers
    "DCIS_1": "Tumor", "DCIS_2": "Tumor", "Invasive_Tumor": "Tumor",
    "Prolif_Invasive_Tumor": None,
    "Myoepi_ACTA2+": "Myoepithelial cells", "Myoepi_KRT15+": "Myoepithelial cells",
    "CD8+_T_Cells": "T cells", "CD4+_T_Cells": "T cells",
    "B_Cells": "B cells",
    "Macrophages_1": "Macrophages", "Macrophages_2": "Macrophages",
    "IRF7+_DCs": "Dendritic cells", "LAMP3+_DCs": "Dendritic cells",
    "Mast_Cells": "Mast cells",
    "Stromal": "Fibroblasts",
    "Perivascular-Like": "Perivascular-like cells",
    "Endothelial": "Endothelial cells",
    "T_Cell_&_Tumor_Hybrid": None, "Stromal_&_T_Cell_Hybrid": None, "Unlabeled": None,
}  # fmt: skip

# Lake Table 5 "Subclass Level 1" (or level 3 for immune cells) -> type
KIDNEY_TYPES = {
    "PT": "Proximal tubule", "POD": "Podocytes", "PEC": "Parietal epithelial cells",
    "TL": "Thin limb", "DTL": "Thin limb", "ATL": "Thin limb",
    "TAL": "Thick ascending limb", "DCT": "Distal convoluted tubule",
    "CNT": "Connecting tubule", "PC": "Principal cells", "IC": "Intercalated cells",
    "EC": "Endothelial cells", "VSM/P": "Vascular smooth muscle and pericytes",
    "FIB": "Fibroblasts", "NEU": "Schwann and neural cells",
    "B": "B cells", "PL": "Plasma cells", "T": "T cells", "NKT": "NK and NKT cells",
    "MAST": "Mast cells",
    # resident (MAC-M2) and monocyte-derived macrophages and monocytes pooled: kept apart,
    # one matrix's macrophage clusters were all named after the other two
    "MAC-M2": "Macrophages", "MDC": "Macrophages", "ncMON": "Macrophages",
    "cDC": "Dendritic cells", "pDC": "Dendritic cells",
    "N": "Neutrophils",
}  # fmt: skip


def breast(path: str) -> dict[str, list[str]]:
    z = pd.read_excel(path, sheet_name="Fig. 3k Heatmap").set_index("Genes")
    best = z.idxmax(axis=1)
    out: dict[str, list[str]] = {}
    for col, coarse in BREAST_TYPES.items():
        if coarse is None:
            continue
        genes = z.loc[best == col, col].sort_values(ascending=False).index[:TOP]
        out.setdefault(coarse, []).extend(g for g in genes if g not in out.get(coarse, []))
    return out


def kidney(path: str) -> dict[str, list[str]]:
    t = pd.read_excel(path, header=None).dropna(how="all").dropna(axis=1, how="all")
    header = t.index[t.iloc[:, 0].astype(str).str.startswith("Subclass (Full Name)")][0]
    t.columns = t.loc[header].astype(str)
    t = t.loc[header + 1 :].dropna(subset=["Subclass Level 1"])
    out: dict[str, list[str]] = {}
    for _, row in t.iterrows():
        level1, level3 = str(row["Subclass Level 1"]), str(row["Subclass Level 3"])
        key = level3 if level1 == "IMM" else level1
        if key not in KIDNEY_TYPES or pd.isna(row["Positive Markers"]):
            continue  # IMM's own row: PTPRC only
        genes = [g.strip() for g in str(row["Positive Markers"]).split(",")]
        markers = out.setdefault(KIDNEY_TYPES[key], [])
        markers.extend(g for g in genes if g and g not in markers)
    return out


if __name__ == "__main__":
    for name, d in (("BREAST_MARKERS", breast(sys.argv[1])), ("KIDNEY_MARKERS", kidney(sys.argv[2]))):
        print(f"{name}: dict[str, list[str]] = {{")
        for t, gs in d.items():
            print(f"    {t!r}: {gs!r},")
        print("}")
