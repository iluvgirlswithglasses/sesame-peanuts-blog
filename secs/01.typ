#import "../components.typ": *

= Introduction

== Motivations

In single-cell spatial transcriptomics, most downstream analyses run on the CELL#sym.times;GENE expression matrix. This matrix is built by a process called _transcript-to-cell assignment_, which is commonly done by giving each transcript to the cell whose polygon it falls in. But a tissue section is a 3D object imaged in 2D. Where cells overlap in depth, their transcripts also overlap, and no 2D polygon can separate them.

#figure(
  grid(
    columns: (1fr, 1fr),
    gutter: 4pt,
    image("../imgs/ch01/challenges-1.png"),
    image("../imgs/ch01/challenges-2.png"),
  ),
  caption: [A crop showing macrophages sitting next to, or on top of, a sheet of tumour cells. The second image shows position of marker transcripts of the crop. Dataset: Xenium Human Lung Cancer @xenium_lung2024; marker genes from @proseg2025.],
) <fig_ch01_lung_cancer_demo_region>

@fig_ch01_lung_cancer_demo_region shows the physical limit of cell segmentation. There is no cut that separates the macrophages' transcripts from the tumour's: whatever boundary we draw, it will include tumour transcripts. If we let them mix as-is, three kinds of damage follow, ordered from least to worst:

+ *Wrong cell-type prediction.* An immune cell that infiltrates a tumour or an inflamed tissue can have its transcripts outnumbered by those of the cells it overlaps. Its true identity is drowned, and it is mis-annotated.
+ *Wrong gene expression.* Even when the cell type comes out right, the cell's expression profile is influenced by who its neighbours are.
+ *False discoveries.* As a result of (2), a tumour gene such as CAPN8 can look up-regulated in macrophages simply because they sit next to a tumour that makes it. This leads to false discoveries in differential expression tests.

== Problem statement

#grid(
  columns: (2fr, 1em, 1.4fr),
  align: horizon,
  [
    To undo the mixing, we need to move the leaked transcripts in both directions: send the foreign transcripts inside a polygon back to the cell that made them, and give each cell back its own transcripts that landed outside its polygon. Some transcripts belong to no cell at all and should be left as background.

    In other words, the goal is to link every transcript to the cell that made it (@fig_ch01_assignment), then produce the CELL#sym.times;GENE matrix.
  ],
  [],
  [
    #figure(
      image("../imgs/ch01/assignment.webp"),
      caption: [The goal: each transcript linked to the cell that made it, or left as background (#sym.times).],
    ) <fig_ch01_assignment>
  ],
)

== Related works

Two published methods also have similar problem statement -- which is deciding where transcripts belong using probabilistic models. Neither removes the mixing.

*Baysor* @baysor2022 treats the slide as a mixture model of gene expression and transcript positions, and assigns transcripts to cells with expectation maximization. Each assignment is scored by the three factors of @eq_ch01_baysor, where factor (b) is the problem: it rewards neighbouring transcripts for sharing a cell, so where two cells overlap and their transcripts are mixed, Baysor blends them into one region instead of sorting them apart.

$
  P(x_i, z_i=u | arrow(v)_u) =
  underbrace(P(x_i | arrow(v)_u, z_i=u), "(a) data fit") dot
  underbrace(P_"MRF" (z_i=u | "adj"), "(b) neighbour agreement") dot
  underbrace(r_u, "(c) prior")
$ <eq_ch01_baysor>

*Proseg* @proseg2025 comes closer. It also models each cell's expression, and lets cells reclaim transcripts from their neighbours by growing and shrinking their shapes one bin at a time. But its output is still a cell shape, and the matrix counts what falls inside it (@fig_ch01_proseg). Two cells cannot claim the same spot, so where cells overlap, the mixing remains.

#figure(
  grid(
    columns: (1.25fr, 1fr),
    align: horizon,
    gutter: 4pt,
    image("../imgs/ch01/proseg-reposition.png"),
    image("../imgs/ch01/proseg-segmentation.png"),
  ),
  caption: [Proseg refines cell shapes, but still counts the transcripts inside each shape. Figures from @proseg2025.],
) <fig_ch01_proseg>

== Sesame-peanuts

We propose *sesame-peanuts*, a *completely unsupervised* transcript-to-cell assignment method that sorts mixed transcripts without drawing new boundaries. Its inputs are:

- the *transcripts*, as $(x, y, g)$ where $g$ is the gene;
- the *nuclear segmentation*;
- optionally, the *membrane segmentation*.

Its output is a denoised CELL#sym.times;GENE matrix. We call it denoised because the mixed-in transcripts act as noise on each cell's expression, and sesame-peanuts removes them.

@sec_results shows how this sorting fixes each of the three aforementioned kinds of damage, and what it may costs. @sec_approach then gives an overview of how sesame-peanuts works.

