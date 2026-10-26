
In single-cell spatial transcriptomics, tissues are 3D but the images are 2D. Should we do cell segmentation, we can't recover 3D boundary from a 2D image.

Since transcript-to-cell assignment (the process which makes CELLxGENE expression matrix) nowadays relies heavily on segmentation, the effect this has on downstream is profound: it *confounds* proximity with expression. A tumour marker gene like CAPN8 can look up-regulated in macrophages simply because those macrophages sit next to a tumour that expresses it. Consequently, the produced CELLxGENE matrix is noisy, which hurts cell-type prediction, causes false discoveries in DGE, and many more damage downstream.

Sesame-peanuts is proposed to overcome said limitation of cell segmentation. The goal changes from _"a transcript belongs to the cell whose polygon it falls in"_, into _"a transcript belongs to the cell that is most likely to have produced it"_. Evaluations are done by measuring evidence in downstream analyses. It addresses where current methods like Baysor and Proseg fall short, and aims to have real impact on the field.

Input:
- Transcripts list, in format (x, y, gene)
- Nuclei segmentation
- (Optionally) membrane segmentation

Output:
- CELLxGENE expression matrix

