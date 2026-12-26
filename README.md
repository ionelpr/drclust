# drclust

Simultaneous clustering and dimensionality reduction in R: double k-means, reduced k-means, factorial k-means, factor discriminant k-means, clustering with disjoint PCA, and disjoint PCA and disjoint factor analysis on their own. The algorithms are written in C++ (Rcpp, RcppArmadillo).

Authors: Ionel Prunila and Maurizio Vichi (Sapienza University of Rome).

## Installation

Version 0.1.2, from this repository (on Windows, Rtools is needed to compile the C++ code):

```r
install.packages("remotes")
remotes::install_github("ionelpr/drclust")
```

Version 0.1.1, from CRAN:

```r
install.packages("drclust")
```

## Citation

If you use drclust, please cite:

Prunila, I. and Vichi, M. (2025). drclust: An R Package for Simultaneous Clustering and Dimensionality Reduction. *The R Journal*, 17(4), 104–133. [doi:10.32614/RJ-2025-046](https://doi.org/10.32614/RJ-2025-046)

The changes of each version are listed in [NEWS.md](NEWS.md).
