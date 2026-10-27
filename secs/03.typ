#import "../components.typ": *

= Methods

== Our approach

Sesame-peanuts takes the transcripts list, the nuclei segmentation and, if available, the membrane segmentation, and returns a CELL#sym.times;GENE matrix. In between are five steps (@fig_ch03_overview). The first two describe _where_ a cell's transcripts can be found; the next two describe _which genes_ a cell makes. The two meet in the tug of war of step 4, where every cell pulls on the transcripts around it.

#figure(
  {
    set par(justify: false)
    let panel(title, body, height: 6.5em) = rect(
      width: 100%,
      height: height,
      inset: 0.6em,
      stroke: 0.5pt + rgb("888888"),
      radius: 3pt,
      align(center, stack(spacing: 0.6em, strong(title), txt_smol(body))),
    )
    grid(
      columns: (1fr, 1fr, 1.4fr, 1.1fr),
      column-gutter: 0.5em,
      row-gutter: 0.5em,
      panel[1\. Cells][Nucleus + membrane outlines #sym.arrow one cell.],
      panel[2\. Reach][A halo around the cell; pull vs. distance: steep core, long tail.],
      grid.cell(rowspan: 2, panel(height: 13.5em)[4\. Tug of war][Two cells pull on one transcript; arrow thickness = reach #sym.times cell profile. #linebreak() #sym.arrow.ccw reassign transcripts #sym.arrows.lr update cell profiles.]),
      grid.cell(rowspan: 2, panel(height: 13.5em)[5\. Final call][Each transcript coloured by its winning cell, grey for background; the CELL#sym.times;GENE matrix.]),
      [], panel[3\. Cell profiles][Nuclear counts #sym.arrow Leiden clusters #sym.arrow each cell starts from its cluster profile.],
    )
    txt_mute[!TODO: replace with the drawn diagram, composed from the panels of @fig_ch03_step1 to @fig_ch03_step5.]
  },
  caption: [Overview of sesame-peanuts. Steps 1--2 model space, steps 3--4 model expression.],
) <fig_ch03_overview>

=== Step 1 -- Build the cells

The nuclei and membrane segmentations are merged into one list of cells. Each nucleus is matched to the membrane polygon that covers it; a membrane polygon holding several nuclei is split between them; a nucleus without a membrane polygon is grown slightly to stand in for its cell body; and a membrane polygon without a nucleus is kept as a nucleus-free cell. Either segmentation alone works: with nuclei only, every cell is a slightly grown nucleus.

#figure(
  image("../imgs/ch03/step1-cells.png", width: 85%),
  caption: [Step 1 on the close-up of @fig_ch01_lung_cancer_demo_region: the nuclei and membrane outlines become one list of cells. The outlined cell is the macrophage of @fig_ch01_macrophage_arms.],
) <fig_ch03_step1>

=== Step 2 -- Learn the arm's reach

Transcripts do not stay inside their cell's 2D outline: part of the cell lies above or below the imaged plane, and the imaging itself adds a little noise. We model this spread as a cloud around each cell outline. The cloud is densest on the cell and fades with distance, first steeply (transcripts that sit right where they were captured) and then through a long, thin tail (transcripts projected from the parts of the cell outside the plane). A second parameter sets how much of a cell's mRNA sits in its nucleus rather than its cytoplasm.

These few numbers -- how far the arm reaches and how its pull drops off -- are a property of the chemistry and the tissue, not of a single cell. So they are learned once, on the densest region of the slide, and shared by every cell. Nothing needs to be set by hand.

#figure(
  image("../imgs/ch03/step2-reach.png", width: 90%),
  caption: [Step 2. Left: the macrophage's cloud, reaching well into its tumour neighbours. Right: the learned pull against distance. On this slide, the core is $0.55 thin upright(mu)"m"$ wide and the tail, which carries two thirds of a cell's mRNA, decays every $2.1 thin upright(mu)"m"$.],
) <fig_ch03_step2>

=== Step 3 -- Initialize the cell profiles

A cell's *profile* is the share of its transcripts that come from each gene. To know which genes a cell pulls on, we need a first guess of its profile. We take it from the transcripts inside the nuclei, which are the least contaminated by neighbours:

+ Build an expression matrix from the nuclear counts, and cluster it with Leiden.
+ Merge clusters with similar average profiles, since Leiden tends to split one cell type into several sub-states.
+ Start each cell from the average profile of its cluster. Cells with too few nuclear counts to be clustered start from no particular cluster.

This step is unsupervised: no marker genes or reference atlas are needed.

#figure(
  image("../imgs/ch03/step3-profiles.png"),
  caption: [Step 3. Right: the cluster profiles found in the nuclear counts of the study area, with the number of cells in each; the four tumour clusters are merged into one cell type. Left: the cluster every cell of the close-up starts from. Cell-type names are given from marker genes for display only; the method never uses them.],
) <fig_ch03_step3>

=== Step 4 -- Let each cell refine its own profile

This is the tug of war. For a transcript of gene $g$, every nearby cell pulls with a force

$
  "pull" = underbrace("reach", "step 2") times "cell size" times underbrace("cell's own profile for" g, "step 3, then refined")
$

and the transcript is shared among the cells in proportion to their pulls, with a share left for background (transcripts from unsegmented cells or free-floating mRNA). Then each cell updates its profile from the transcripts it now holds, and the pulls are recomputed. The two updates alternate for a fixed number of rounds (30 per tile by default).

Each cell keeps its own profile throughout. The cluster profile only serves as a prior that the cell is drawn towards: a cell with few transcripts leans on its cluster, while a cell with many transcripts is described mostly by its own counts. A cell may also move between clusters of the same cell type, but never jump to another type, so a macrophage cannot drift into "macrophage plus the tumour transcripts it overlaps".

#figure(
  image("../imgs/ch03/step4-tug-of-war.png"),
  caption: [Step 4. Left: a CAPN8 transcript that lies inside the macrophage's outline is pulled 90% by the tumour cell next door and 8% by the macrophage; arrow thickness is the share of each cell. Right: the 28 tumour-marker transcripts inside the macrophage's outline, round by round. They start unclaimed, and as the tumour cells' profiles take shape, the tumour cells claim them; the macrophage, whose profile has no room for tumour genes, never does.],
) <fig_ch03_step4>

=== Step 5 -- Make the final call

Each transcript is finally given to one cell, or left unassigned as background. The choice is made in two stages: first the cell type that pulls hardest in total, then the cell of that type that pulls hardest. This keeps two neighbouring tumour cells from splitting the vote on a tumour transcript and losing it to an overlapping macrophage. Counting the assigned transcripts gives the CELL#sym.times;GENE matrix, with one row per nucleus, so it can be compared row by row with a standard nucleus-segmentation matrix.

#figure(
  image("../imgs/ch03/step5-final.png", width: 90%),
  caption: [Step 5. Every transcript of the close-up, coloured by the type of the cell it is given to. Counting by outline gives the macrophage 28 tumour-marker transcripts; sesame-peanuts gives it none.],
) <fig_ch03_step5>

== Why each cell keeps its own profile <sec_ch03_own_profile>

Step 4 is what sets sesame-peanuts apart. The simpler alternative would be to fix each cell's profile to its cluster average, and only reassign transcripts by distance and cluster membership. That works for cell-type prediction, but it erases what differential expression is looking for: cells that express a gene _more_ or _less_ than their cluster's average.

Consider a gene that one macrophage truly up-regulates. If its pull on that gene is pinned to the macrophage average, it pulls too weakly, and the ambiguous transcripts of that gene near its border go to its neighbours. The up-regulation is shrunk back towards the average. Conversely, if the macrophage truly down-regulates a gene, the pinned profile pulls too strongly, and it collects that gene's transcripts from its neighbours. The down-regulation is filled back in -- and when the neighbours are tumour cells, this is the very CAPN8 false positive of the introduction. In both directions, pinning the profile makes every cell look more like its cluster average than it is: the assignment would manufacture homogeneity.

Because each cell's pull follows its own counts, a cell that makes more of a gene pulls harder for it, and a cell that makes less pulls less. Its deviations from the cluster are kept, not corrected away.

#figure(
  image("../imgs/ch03/own-profile.png", width: 75%),
  caption: [Each macrophage of the study area (with at least 100 transcripts) against its cluster, for five macrophage genes. A point at 0 is a cell exactly at its cluster's level; the spread is the cell-to-cell variation that pinning every profile to the cluster would erase.],
) <fig_ch03_own_profile> And since the output counts are the transcripts themselves, not the fitted profiles, the matrix that reaches the differential expression test is raw data that was only sorted, never smoothed.

The trade-off is set by how strongly a cell is drawn towards its cluster. With our default, a cell holding 300 transcripts is described half by its own counts and half by its cluster; a cell holding 1000 transcripts, mostly by its own. For a cell with only a handful of transcripts, there is too little evidence to tell a real deviation from noise, and leaning on the cluster is the safer choice.
