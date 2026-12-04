
# Motivations

Imagine a few sacks of seeds, some sesame and some peanuts. Someone empties these sacks onto the floor, one here, one there. Each sack spills into a heap, and at many places the heaps overlap and the seeds get mixed.

Spatial transcriptomics has a similar phenomenon where cells are the sacks and transcripts are the seeds. This is due to many factors, for example:
+ Tissues are 3D but the images are 2D. Should we do cell segmentation, we can't recover 3D boundary from a 2D image.
+ Transcript diffusion and other errors in the dyeing process.

Since transcript-to-cell assignment (the process which makes CELLxGENE expression matrix) relies heavily on segmentation, the effect this has on downstream is profound: it *confounds* proximity with expression. A tumour marker gene like CAPN8 can look up-regulated in macrophages simply because those macrophages sit next to a tumour that expresses it. Consequently, the produced CELLxGENE matrix is noisy, which hurts cell-type prediction, causes false discoveries in DGE, and many more damage downstream.

Sesame-peanuts is proposed to overcome said limitation of cell segmentation. The goal changes from _"a transcript belongs to the cell whose polygon it falls in"_, into _"a transcript belongs to the cell that is most likely to have produced it"_. Evaluations are done in a [separate benchmark](https://github.com/iluvgirlswithglasses/sesame-peanuts-bench-v2) -- it is recommended to read this blog alongside this benchmark.

# Input-output

Input:
- Transcripts list, in format (x, y, gene)
- Nuclei segmentation

Output:
- CELLxGENE expression matrix

Sesame-peanuts is completely unsupervised and it does not use any external knowledge during assignment process, so any comparison with the usual transcript-to-cell assignment process is fair.

# Publications

This document is available on [BioTuring Blog](https://bioturing.com/blog/sesame-peanuts-a-transcript-to-cell-assignment-method-for-overlapping-cells/). The compiled PDF version is in [release tag](https://github.com/iluvgirlswithglasses/sesame-peanuts-blog/releases/download/v1/main.pdf).

The algorithm is available on SpatialX as "transcript denoise". Because obviously, by resolving the transcript mixing phenomenon, sesame-peanuts denoises the expression matrix.

