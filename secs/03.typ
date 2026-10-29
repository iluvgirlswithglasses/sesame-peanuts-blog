
= Our approach <sec_approach>

Sesame-peanuts takes the transcripts, the nuclear segmentation and, if available, the membrane segmentation; then returns a CELL#sym.times;GENE matrix. In between are five steps (@fig_ch03_overview).

#figure(
  image("../imgs/ch03/overview.svg"),
  caption: [Overview of sesame-peanuts, on the close-up of @fig_ch01_lung_cancer_demo_region. Step 4 alternates between reassigning transcripts and updating each cell's profile until the assignment settles.],
) <fig_ch03_overview>

+ *Build the cells.* If both nuclear and membrane segmentations are given, they are merged into one list of cells.
+ *Learn the arm.* Decide where a cell may reclaim its transcripts.
+ *Initialize cell profiles* (or gene expression of each cell). To know how hard a cell pulls on each gene, we need a first guess of its profile. We get it without any reference or marker list:
  - build an expression matrix from the nuclear counts, and cluster it with Leiden;
  - merge clusters with similar average profiles, since Leiden tends to split one cell type into several sub-states;
  - start each cell from the average profile of its cluster.
+ *Tug of war.* Each cell's pull on a transcript is its reach (step 2) times its size times its profile for that gene. The transcripts are shared out according to these pulls, then each cell updates its own profile from the transcripts it now holds. The cluster profile of step 3 is only a starting point: every cell ends up with a profile of its own.
+ *Final call.* Each transcript is given to one cell, or left as background. Counting the assigned transcripts gives the CELL#sym.times;GENE matrix, with one row per cell, so it can be compared row by row with a segmentation-based matrix.

== Why each cell keeps its own profile <sec_ch03_own_profile>

Step 4 is what sets sesame-peanuts apart. The simpler alternative would be to fix each cell's profile to its cluster average, and reassign transcripts by distance and cluster membership only. That works for cell-type prediction, but it erases exactly what differential expression is looking for: cells that make a gene _more_ or _less_ than their cluster's average.

Take a macrophage that truly up-regulates a gene. If its pull on that gene is pinned to the macrophage average, it pulls too weakly, and the transcripts of that gene go to its neighbours, resulting in the up-regulation being shrunk back towards the average. If instead it truly down-regulates a gene, the pinned profile pulls too strongly, and it collects that gene's transcripts from its neighbours, resulting in the down-regulation being filled back in. Either way, pinning the profile makes every cell look more like its cluster than it is.

Because each cell's pull follows its own counts, a cell that makes more of a gene pulls harder for it, and a cell that makes less pulls less. Its deviations from the cluster are therefore kept. This is why, in @ch02_sec_risks_check, sesame-peanuts still detects a real change in macrophages near tumour, while reporting none where there is none.

#pagebreak()

