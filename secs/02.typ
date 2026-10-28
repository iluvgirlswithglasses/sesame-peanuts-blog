
= Results

== Designs

We focus on testing how the method fixes three listed damages.

+ *Wrong cell-type prediction.*
+ *Wrong gene expression.*
+ *False discoveries.*

Also, so as to ensure none of the fixes introduce any tradeoffs, @ch02_sec_risks_check proposes a new evaluation method for this kind of denoising.

== Help cell-type prediction

Sesame-peanuts helps cell-type prediction by deconvoluting mixed linage in cells. For example, querying CD3D on the t-SNE of these two embeddings shows that CD3D is more concentrated in T-cell clusters thanks to sesame-peanuts.

#figure(
  grid(
    columns: (1fr, 4fr),
    stack(
      image("../imgs/ch02/01-celltype-pred/celltypes.png"),
      [(a) MetaReference cell type prediction]
    ),

    grid(
      columns: (1fr, 1fr),

      image("../imgs/ch02/01-celltype-pred/tnse-type-xenium-crop.png"),
      image("../imgs/ch02/01-celltype-pred/tnse-type-sesame-crop.png"),
      [(b) Xenium's t-SNE],
      [(c) Xenium's t-SNE with denoise],

      image("../imgs/ch02/01-celltype-pred/tnse-cd3d-xenium-crop.png"),
      image("../imgs/ch02/01-celltype-pred/tnse-cd3d-sesame-crop.png"),
      [(d) CD3D presence in Xenium's t-SNE],
      [(e) CD3D presence in Xenium's t-SNE with denoise],
    )
  )
)

This is extremely helpful for cell-type prediction in area where cells of different type overlap. In this example, if we knew the marker genes for macrophage, then we can make an educated guess of where they are. But macrophage transcripts are out-numbered by tumour transcripts in this area, so down-stream analyses can miss-identify them. Sesame-peanuts fixes this problem.

#figure(
  grid(
    columns: (1fr, 1fr),
    image("../imgs/ch02/01-celltype-pred/anno-markers-macrophage-crop.png"),
    image("../imgs/ch02/01-celltype-pred/anno-markers-tumour-crop.png"),
    [(a) Macrophage markers],
    [(b) Tumour markers],

    image("../imgs/ch02/01-celltype-pred/anno-result-xenium-crop.png"),
    image("../imgs/ch02/01-celltype-pred/anno-result-sesame-crop.png"),
    [(c) MetaReference prediction result with Xenium matrix],
    [(d) MetaReference prediction result with Xenium matrix + denoise],

  )
)

Marker genes are provided by Proseg's paper. Macrophage markers are MS4A4A, FCGR1A, AIF1, MRC1; tumour markers are MALL, EPCAM, CAPN8.

== Help correcting gene expression

Proseg's paper provides a good baseline for measuring this. They measure the percentage of said tumour markers inside macrophages, which is here called "contamination %". Should this contamination is high, then the gene expression of those macrophages is made noisy by its neighbouring tumours.

// note: the "cloud" in the following figures refers to sesame-peanuts

#figure(
  grid(
    columns: (1.4fr, 1fr),
    align: horizon + center,
    inset: (x: 0pt, y: 5pt),
    image("../imgs/ch02/02-expression/precision-recall-tradeoff-by-dist.png"),
    image("../imgs/ch02/02-expression/precision-recall-tradeoff.png"),
    [Contamination % by distance],
    [Contamination % by transcripts assigned %],
  ),
)

Sesame-peanuts still shows contamination as the distance reduces -- that's the safe design, because the method doesn't want to be overzealous. We'll comeback to this in @ch02_sec_risks_check.

Additionally, since we're using Proseg's metrics, let's create UMAPs using their design too. Proseg's evals for this lung cancer dataset has 10 cell types, each with a marker list (list them here). Using them to plot UMAPs, we got this:

// from left to right: nuclei, xenium, sesame-peanuts
#figure(
  image("../imgs/ch02/02-expression/proseg-umap.png"),
)

== Help cleaning DGE discoveries

Interpret the DGE test of Proseg.

#figure(
  image("../imgs/ch02/03-dge/precision-recall-de.png"),
)

== Check for risks <ch02_sec_risks_check>

Should anyone measure _"how do macrophages change when it's near a tumour?"_, an overzealous denoising method would hide genuine discoveries. In this test, eight synthetic genes are added, each a copy of a real tumour gene that is atypical for macrophages but abdundant for tumours: CYP2B6, TCIM, TFPI, STEAP4, MET, NTN4, EGFR, CFTR.

*Does cherry-picking cost discoveries of these genes in macrophages?* Test it with a known truth: macrophages 5-10 $mu$m from tumour are compared with macrophages more than 30 $mu$m away, after their expression of these genes is multiplied by k = 1 (nothing changed), 2 or 4. Far macrophages never change, so the true log2 fold change is 0, 1 or 2.

#figure(
  image("../imgs/ch02/04-risks-check/leakage-vs-stripping-vis.png"),
  caption: "Synthetic transcript planting kernels (so as to ensure the test doesn't bias)",
)

#figure(
  image("../imgs/ch02/04-risks-check/leakage-vs-stripping-de.png"),
  caption: "Synthetic test result",
)

Remarks:
- Sesame-peanuts model successfully reports "no change" whereas other fail.
- Stripping only costs effect size, not direction.


