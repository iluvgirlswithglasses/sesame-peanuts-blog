
= Methodology <sec_approach>

The core idea is to give each cell an arm for every gene. The arm stretches out from the cell boundary, and its pull weakens with distance; how far it reaches is learned from the data. How hard it pulls depends on how much the cell makes of that gene. A transcript of gene $g$ at $(x, y)$ goes to the cell whose arm for $g$ pulls hardest there, like a tug of war between neighbouring cells.

@fig_ch01_macrophage_arms shows the arms of the macrophage from @fig_ch01_lung_cancer_demo_region. Its AIF1 and FCGR3A arms are strong, and it wins those transcripts well beyond its outline. Its MALL and CAPN8 arms are faint, so the tumour cells around it win those transcripts, even inside the macrophage's own outline. This is how one mechanism moves transcripts in both directions: a cell reclaims its own transcripts from inside its neighbours' polygons, and gives up foreign ones inside its own; thus making its and it's neighbours' expression less noisy.

#figure(
  stack(
    spacing: 4pt,
    image("../imgs/ch01/prob-cloud.png"),
    image("../imgs/ch01/prob-share.png"),
  ),
  caption: [The arms of one macrophage for two tumour genes, two macrophage genes and two shared genes. Top: how hard the macrophage pulls on each gene. Bottom: who wins the tug of war at each spot (pink means a macrophage wins, blue means a tumour wins). The dots at bottom row are the transcripts.],
) <fig_ch01_macrophage_arms>

The only unknown variables of this methodology are:
- The arm's reach
- Gene expression of individual cells

All of which are learnt fully unsupervised from the data, without any prior knowledge.

