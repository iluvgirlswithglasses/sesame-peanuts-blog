
#import "../components.typ": *

= Introduction

== Motivations

In single-cell spatial transcriptomics, many downstream analyses are done on the CELLxGENE expression matrix. The process of creating this matrix -- transcript-to-cell assignment -- is commonly done by assigning each transcript to a cell whose polygon it falls in. However, tissues are physically 3D objects, whereas the images are 2D; should we do cell segmentation, we can't recover 3D boundary from a 2D image.

#figure(
  grid(
    columns: (1fr, 1fr),
    image("../imgs/ch01/challenges-1.png"),
    image("../imgs/ch01/challenges-2.png"),
  ),
  caption: [Image of macrophages sitting very close to, or on top of, a sheet of tumour cells. Dataset is Xenium Human Lung Cancer #txt_mute[(!TODO citation here)], marker genes are provided by @proseg2025.],
) <fig_ch01_lung_cancer_demo_region>

@fig_ch01_lung_cancer_demo_region shows the physical limitation of cell segmentation: there is no cut that separate transcripts of macrophages from tumour. Whatever boundary we draw for the macrophage, tumour transcripts are gonna leak in. So what if we just let them mix as-is? There are 3 kind of damages, ordered from least to worst:

+ *Wrong cell-type prediction.* In immunology, depending on how deeply the immune cells infiltrated inside of other cells (inflamed or cancer), their transcripts can be outnumbered by the transcripts of overlapping neighbours. This drowns their true identity, leading to mis-annotation.
+ *Wrong gene expression.* Even if the cell-type comes out true, albeit with low confidence, the expression of said immune cells is heavily influenced by who the neighbours are.
+ *False discoveries.* As a consequence of item (2), a tumour marker gene like CAPN8 can look up-regulated in immune cells simply because those immune cells sit next to a tumour that expresses it. Differential expression tests can handle dropout and over-dispersion, but they have no concept of this kind of noise, so the result is false positives.

== Problem statement

#grid(
  columns: (2fr, 1em, 1fr),
  [
    In order to handle this leakage, we need to recover the leaked transcripts, in both directions: send the foreign ones that leaked into a polygon back to their real cell, and give each cell back its own transcripts that were stripped outside its polygon. Prior works have their own way to do this, but none really solve the mixing problem.

    #txt_mute[!TODO: think of a figure name].
  ],
  [],
  image("../imgs/ch01/assignment.webp"),
)

== Related works

Baysor @baysor2022 adopts a statistical model of gene expression and the spatial distribution of transcripts, treating the problem as a large mixture model and inferring the assignments of transcripts to cells using expectation maximization. The inference has one flaw, however: its MRF factor rewards neighbouring transcripts for sharing a same cell. So where two cells overlap, it blends their transcripts instead of sorting them apart, and the mixing problem remains.

$
  P(x_i, z_i=u | arrow(v)_u) =
  underbrace(P(x_i | arrow(v)_u, z_i=u), "(a) data fit") dot
  underbrace(P_"MRF" (z_i=u | "adj"), "(b) neighbour agreement") dot
  underbrace(r_u, "(c) redundancy")
$ <eq_ch01_baysor>

Proseg @proseg2025 is a promising case: it also models each cell's expression probability and calculates how likely the cell should reclaim transcripts from its neighbours. But in the end it still outputs a cell shape and counts what falls inside, so the mixing problem still remains.

#figure(
  grid(
    columns: (1.25fr, 1fr),
    align: horizon,
    image("../imgs/ch01/proseg-reposition.png"),
    image("../imgs/ch01/proseg-segmentation.png"),
  ),
  caption: "Proseg still relies on segmentation to handle leakage.",
)

== Sesame-peanuts

This blog proposes a new transcript-to-cell segmentation method, sesame-peanuts, that is entirely unsupervised, capable of efficiently and accurately sort the mixing transcripts. Formally, its inputs are:

- *Transcripts list* in format $(x, y, g)$ where $g$ is gene
- *Nuclei segmentation*
- (Optionally) *membrane segmentation*

And its output is:

- A denoised CELLxGENE expression matrix.

The rationale behind the word "denoised" is clear: the mixed transcripts act as noise. Sesame-peanuts sorts them out, so its effect is denoising.

The core idea of sesame-peanuts is to model each cell with an arm for each gene. Each arm stretches out from the cell's polygon. How far it reaches is learned from the data; how hard it pulls depends on how much the cell expresses the gene; the pull force decreases as the distance increase. For this macrophage, the AIF1 cloud is dense which says its pull force is strong; while the MALL cloud is much more faint. Each $(x, y, g)$ transcript is then assigned to cell whose arm for $g$ is strongest at coordinates $(x, y)$. It's like a tug of war. With this mechanism, a cell can reclaim its lost transcripts from other cells' polygon; and likewise, can loose transcripts to its neighbours -- exactly like the problem statement stated.

#figure(
  stack(
    image("../imgs/ch01/prob-cloud.png"),
    image("../imgs/ch01/prob-share.png"),
  ),
  caption: [A macrophage's arms for 6 genes.],
) <fig_ch01_macrophage_arms>

