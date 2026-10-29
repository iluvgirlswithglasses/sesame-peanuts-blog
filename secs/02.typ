#import "../components.typ": *

= Results <sec_results>

== What we measure <ch02_sec_design>

All results in this chapter come from the whole slide of the Xenium Human Lung Cancer dataset @xenium_lung2024. We compare three CELL#sym.times;GENE matrices built from the same transcripts:

- *Nuclear*: count the transcripts that fall inside each nucleus polygon, produced by our SpatialX pipeline.
- *Xenium cell*: count the transcripts that fall inside each cell polygon of the vendor's segmentation.
- *sesame-peanuts*: the denoised matrix, given both segmentations. Each of its cells keeps the id of its nucleus, so its rows line up with the nuclear matrix.

The exception is @ch02_sec_celltype, which isolates the effect of denoising alone: it compares the Xenium cell matrix with the same matrix after denoising, and no nucleus segmentation is used there at all.

Each test targets one of the three kinds of damage from the introduction (@tbl_ch02_design). The fourth test checks for potential trade-offs of this method.

#figure(
  table(
    columns: (auto, 1fr, auto),
    align: (left, left, left),
    stroke: none,
    table.hline(),
    table.header([*Damage*], [*Test*], [*Section*]),
    table.hline(stroke: 0.5pt),
    [Wrong cell-type prediction], [Do immune cells on a tumour sheet get the right label?], [@ch02_sec_celltype],
    [Wrong gene expression], [How many tumour transcripts end up inside macrophages?], [@ch02_sec_expression],
    [False discoveries], [Which genes look up-regulated in macrophages next to tumour?], [@ch02_sec_dge],
    [_Trade-off_], [Are real changes near tumour still detected after denoising?], [@ch02_sec_risks_check],
    table.hline(),
  ),
  caption: [The four tests of this chapter.],
) <tbl_ch02_design>

== Cell-type prediction <ch02_sec_celltype>

When a T cell is squeezed between tumour cells, its polygon also holds tumour transcripts, and the tumour cells around it pick up some of its CD3D. In the embedding, such cells sit between clusters, and a cell-type predictor has to guess.

To see what denoising alone does, we gave sesame-peanuts only the Xenium cell segmentation, with no nuclear, so both matrices start from the same cells. We ran BioTuring's MetaReference prediction on the Xenium cell matrix with and without denoising, and coloured the t-SNE by CD3D (@fig_ch02_tsne). Without denoising, CD3D is scattered across the whole embedding. After denoising, it is concentrated in the T-cell clusters, and fewer cells pass the same CD3D threshold (11,855 against 13,099).

#figure(
  grid(
    columns: (1fr, 2.6fr),
    stack(
      spacing: 4pt,
      image("../imgs/ch02/01-celltype-pred/celltypes.png"),
      txt_smol[(a) Cell types],
    ),
    grid(
      columns: (1fr, 1fr),
      gutter: 4pt,
      image("../imgs/ch02/01-celltype-pred/tnse-type-xenium-crop.png"),
      image("../imgs/ch02/01-celltype-pred/tnse-type-sesame-crop.png"),
      txt_smol[(b) Xenium cell],
      txt_smol[(c) Xenium cell + sesame-peanuts],
      image("../imgs/ch02/01-celltype-pred/tnse-cd3d-xenium-crop.png"),
      image("../imgs/ch02/01-celltype-pred/tnse-cd3d-sesame-crop.png"),
      txt_smol[(d) CD3D, Xenium cell],
      txt_smol[(e) CD3D, Xenium cell + sesame-peanuts],
    ),
  ),
  caption: [t-SNE of the Xenium matrix, before and after denoising, coloured by MetaReference cell type (a--c) and by CD3D (d--e). After denoising, CD3D is more concentrated in the T-cell clusters.],
) <fig_ch02_tsne>

The effect matters most where cell overlap. @fig_ch02_annotation returns to the close-up of @fig_ch01_lung_cancer_demo_region. The macrophage markers (MS4A4A, FCGR1A, AIF1, MRC1) mark where the macrophages are. The tumour markers (MALL, EPCAM, CAPN8) are everywhere, because the macrophages lie on top of a tumour sheet. On the Xenium matrix, the macrophages whose transcripts are outnumbered by the tumour's are predicted as tumour. After denoising, MetaReference calls them macrophages.

#figure(
  grid(
    columns: (1fr, 1fr),
    gutter: 4pt,
    image("../imgs/ch02/01-celltype-pred/anno-markers-macrophage-crop.png"),
    image("../imgs/ch02/01-celltype-pred/anno-markers-tumour-crop.png"),
    txt_smol[(a) Macrophage markers],
    txt_smol[(b) Tumour markers],
    image("../imgs/ch02/01-celltype-pred/anno-result-xenium-crop.png"),
    image("../imgs/ch02/01-celltype-pred/anno-result-sesame-crop.png"),
    txt_smol[(c) Prediction on Xenium cell],
    txt_smol[(d) Prediction on Xenium cell + sesame-peanuts],
  ),
  caption: [MetaReference prediction on the close-up of @fig_ch01_lung_cancer_demo_region. Large red dots are cells predicted as macrophages. Denoising recovers the macrophages that sit on the tumour sheet. Marker genes are from @proseg2025.],
) <fig_ch02_annotation>

== Gene expression <ch02_sec_expression>

Proseg's paper @proseg2025 gives a clean way to measure how much a cell's expression are leaked from its neighbours. Tumour markers (MALL, EPCAM, CAPN8, KRT7, TMC5) should be nearly absent from macrophages, so the share of a macrophage's counts that are tumour markers tells us how many tumour transcripts it has collected. We call this spurious share "contamination". Macrophages more than 30 #sym.mu\m from any tumour cell give the baseline, and macrophages touching a tumour cell (centroids within 15 #sym.mu\m) show the leakage on top of it.

@fig_ch02_contam_dist shows contamination against the distance to the nearest tumour cell. Away from the tumour, all three methods are flat. As a macrophage approaches the tumour, the polygon methods climb steeply: touching macrophages reach about 4% contamination in the nuclear matrix and 5% in the Xenium cell matrix. With sesame-peanuts they reach under 2%.

#figure(
  image("../imgs/ch02/02-expression/precision-recall-tradeoff-by-dist.png", width: 85%),
  caption: [Contamination of macrophages by distance to the nearest tumour cell, mean #sym.plus.minus standard error. The grey band marks macrophages touching a tumour cell.],
) <fig_ch02_contam_dist>

Contamination alone can be gamed: a method that keeps only the transcripts in the very centre of each nucleus would be clean but would throw most of the data away. That is the usual trade-off of polygon methods. sesame-peanuts breaks this trade-off (@fig_ch02_tradeoff): it assigns the most transcripts, with the lowest excess contamination.

#figure(
  image("../imgs/ch02/02-expression/precision-recall-tradeoff.png", width: 60%),
  caption: [Share of transcripts assigned to a cell against excess contamination (touching minus far macrophages). The ideal method sits in the bottom-right corner.],
) <fig_ch02_tradeoff>

sesame-peanuts does not reach zero. Some tumour transcripts stay with the macrophages, because the method only moves a transcript when the evidence says so. This design is intentionally because being overzealous would have a cost, which will be measured by @ch02_sec_risks_check.

The cleaner expression also shows up in the embedding. Using Proseg's ten lung cell types and their marker lists, we cluster each matrix and draw its UMAP (@fig_ch02_umap).

#figure(
  image("../imgs/ch02/02-expression/proseg-umap.png"),
  caption: [UMAP of each matrix, coloured by cell type from Proseg's marker lists.],
) <fig_ch02_umap>

== False discoveries <ch02_sec_dge>

A common question in tumour immunology is how macrophages change when they are next to a tumour. Proseg's paper turns this question into a test of the matrix. Split the macrophages into those adjacent to a tumour cell and the rest, and run a differential expression test (DESeq2) between them. A DE call is _spurious_ if the gene is up in adjacent macrophages and is also more abundant in tumour cells than in macrophages: the "up-regulation" could be nothing more than tumour transcripts leaking in.

@fig_ch02_volcano shows the result. The Xenium cell matrix makes the most calls (95), and a third of them are spurious. Its strongest hits are MALL, TCIM and EPCAM, which are all tumour genes, not macrophage biology. The nuclear matrix is cleaner but still has 22% spurious calls, with MALL among its top hits. sesame-peanuts makes as many calls as the nuclear matrix (62 against 60), and only two of them are spurious. Its strongest hits are the macrophage genes PPARG, MARCO, FCGR3A, MCEMP1, FCGR1A and VCAN.

#figure(
  image("../imgs/ch02/03-dge/precision-recall-de.png"),
  caption: [Differential expression of macrophages adjacent to tumour against the other macrophages. Red: DE calls that may come from tumour transcripts leaking in.],
) <fig_ch02_volcano>

This test has a blind spot: it calls an up-regulation "spurious" whenever tumour cells make more of the gene, yet a macrophage near a tumour can genuinely up-regulate such a gene. The test cannot tell this biology from leakage, so it would even reward an overzealous method that hands every such transcript to the tumour. For sesame-peanuts this is a real risk: a tumour cell that makes far more of a gene pulls hard on it, and could take the macrophage's own transcripts along with the leaked ones, erasing a genuine up-regulation discovery. The next section measures whether it does.

== The cost of denoising <ch02_sec_risks_check>

Measuring this needs a ground truth of which cell made which transcript, which is not available in this Xenium Human Lung Cancer dataset, so we must curate it ourselves. Experiments on real biological groundtruth will follow in an extended blog.

We pick eight real genes that tumour cells make in abundance but macrophages rarely do (observed from nuclear matrix): CYP2B6, TCIM, TFPI, STEAP4, MET, NTN4, EGFR and CFTR. For each gene, we add a synthetic copy to the panel. Every cell expresses the copy at its cell type's average expression for the original gene, and its transcripts are scattered around the cell that made them (@fig_ch02_plant). The copies therefore behave like the real genes, the only difference is that we know which cell made each transcript. To ensure unbiased test results, we scattered them using 3 different methods.

#figure(
  image("../imgs/ch02/04-risks-check/leakage-vs-stripping-vis.png"),
  caption: [Planted synthetic transcripts around the macrophage of @fig_ch01_lung_cancer_demo_region, under the three ways of scattering.],
) <fig_ch02_plant>

Then we up-regulate the copies in macrophages 5--10 #sym.mu\m from a tumour by a factor $k$, and leave the macrophages more than 30 #sym.mu\m away untouched. Each value of $k$ is a separate test, with the slide denoised anew each time. Comparing near with far macrophages, a correct matrix should report:
- $k = 1$ (no change): a log#sub[2] fold change of 0;
- $k = 2$: a log#sub[2] fold change of 1;
- $k = 4$: a log#sub[2] fold change of 2.

@fig_ch02_synthetic gives the result. When nothing changed ($k = 1$), the polygon matrices report a log#sub[2] fold change of 1.2 to 1.7: they claim that macrophages near tumour make these genes 2.3 to 3.2 times more, when they do not. sesame-peanuts reports near zero in all three cases. When the change is real, the polygon matrices overshoot it, while sesame-peanuts undershoots it.

#figure(
  image("../imgs/ch02/04-risks-check/leakage-vs-stripping-de.png"),
  caption: [Reported against true log#sub[2] fold change of the synthetic genes in macrophages near tumour, with 95% intervals, for the three ways of scattering of @fig_ch02_plant.],
) <fig_ch02_synthetic>

So denoising does have a small cost. Where a macrophage and a tumour cell overlap, sesame-peanuts gives some of the macrophage's own transcripts to the tumour, and the effect shrinks. But the direction of the change and the order of the effects stay right under every kind of scattering. The two kinds of error are not equally harmful: a polygon matrix reports a discovery that does not exist, while sesame-peanuts reports a real one as somewhat smaller than it is.

#pagebreak()

