
= Our approach <sec_approach>

Sesame-peanuts takes the transcripts list, the nuclei segmentation and, if available, the membrane segmentation, and returns a CELL#sym.times;GENE matrix. In between are five steps (@fig_ch03_overview).

#figure(
  image("../imgs/ch03/overview.svg"),
  caption: [Overview of sesame-peanuts, on the close-up of @fig_ch01_lung_cancer_demo_region.]
) <fig_ch03_overview>

Diagram explanation, step-by-step:
+ Should both nuclei and membrane segmentation are given, they are merged into one list of cells.
+ The reach of the cell's arm, as well as how its pull drops off, are computed.
+ A cell's *profile* is the share of its transcripts that come from each gene. To know which genes a cell pulls on, we need a first guess of its profile. This is done via Leiden clustering, and is completely unsupervised:
  - Build an expression matrix from the nuclear counts, and cluster it with Leiden
  - Merge clusters with similar average profiles, since Leiden tends to split one cell type into several sub-states.
  - Start each cell from the average profile of its cluster.
+ The cluster profile only serves as a prior to each cell. Each cell gets to update their own predicted profile, so as to best explain its observed transcript assignment.
+ Each transcript is finally given to one cell, or left unassigned as background. The choice is made in two stages: first the cell type that pulls hardest in total, then the cell of that type that pulls hardest. This keeps two neighbouring tumour cells from splitting the vote on a tumour transcript and losing it to an overlapping macrophage. Counting the assigned transcripts gives the CELL#sym.times;GENE matrix, with one row per nucleus, so it can be compared row by row with a standard segmentation-based matrix.

Step 4 is what sets sesame-peanuts apart. The simpler alternative would be to fix each cell's profile to its cluster average, and only reassign transcripts by distance and cluster membership. That works for cell-type prediction, but it erases what differential expression is looking for: cells that express a gene _more_ or _less_ than their cluster's average.

Consider a gene that one macrophage truly up-regulates. If its pull on that gene is pinned to the macrophage average, it pulls too weakly, and the ambiguous transcripts of that gene near its border go to its neighbours. The up-regulation is shrunk back towards the average. Conversely, if the macrophage truly down-regulates a gene, the pinned profile pulls too strongly, and it collects that gene's transcripts from its neighbours. The down-regulation is filled back in -- and when the neighbours are tumour cells, this is the very CAPN8 false positive of the introduction. In both directions, pinning the profile makes every cell look more like its cluster average than it is: the assignment would manufacture homogeneity.

Because each cell's pull follows its own counts, a cell that makes more of a gene pulls harder for it, and a cell that makes less pulls less. Its deviations from the cluster are kept, not corrected away.

#pagebreak()

