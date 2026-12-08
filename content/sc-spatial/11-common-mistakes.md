---
title: "11. Ten common mistakes"
linkTitle: "11. Ten common mistakes"
weight: 11
math: true
prev: /sc-spatial/10-spatial-analysis
next: /sc-spatial/12-exercises
---

1. **Batch confounded with condition.** It cannot be fixed afterwards.
2. **Pseudoreplication.** Testing differential expression with cells or spots as replicates.
3. **Double dipping.** Treating p-values of cluster markers as evidence.
4. **Reading UMAP as data.** Interpreting distances and cluster sizes on a 2D map.
5. **Over-correction.** Integration that erases real biology, and testing on corrected values.
6. **Ignoring ambient RNA and doublets.** False markers and "hybrid" cell types.
7. **Copying QC thresholds.** Removing cells with physiologically high %mt or little RNA.
8. **Treating a Visium spot as a cell.** Forgetting that spots are mixtures and that 73% of the tissue is unmeasured.
9. **Not checking segmentation.** Mutually exclusive markers in one cell are the warning sign.
10. **No baseline.** Not comparing a sophisticated method or foundation model with PCA plus Harmony, or with a linear model.
