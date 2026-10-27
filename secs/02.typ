
= Results

== Designs

We focus on testing how the method fixes three listed damages.

+ *Wrong cell-type prediction.*
+ *Wrong gene expression.*
+ *False discoveries.*

== Help cell-type prediction

Sesame-peanuts helps cell-type prediction by deconvoluting mixed linage in cells. For example, querying CD3D on the t-SNE of these two embeddings shows that CD3D is more concentrated in T-cell clusters thanks to sesame-peanuts.

insert image here

This is extremely helpful for cell-type prediction in area where cells of different type overlap. In this example, if we knew the marker genes for macrophage, then we can make an educated guess of where they are. But macrophage transcripts are out-numbered by tumour transcripts in this area, so down-stream analyses can miss-identify them. Sesame-peanuts fixes this problem.

insert image here

== Help correcting gene expression

interpret two charts of tumour leakage in macrophage here.

== Help cleaning DGE discoveries

interpret the DGE test of proseg

== Check for risks

provide synthetic test

