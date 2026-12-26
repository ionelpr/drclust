# drclust 0.1.2

## Bug fixes

* `heatm()` and `silhouette()` used the data as given, whereas the models
  pre-process them (z-scores by default). They now have the argument `prep` and
  apply the same pre-processing (default `prep = 1`); an error is returned if the
  data do not agree with the model.
* `heatm()`: the rows were re-ordered by pheatmap, so the documented order (by
  cluster, and by distance from the centroid within clusters) was not displayed.
  The previous display is obtained with `dendrogram = TRUE`. Units coinciding
  with their centroid were dropped; for `doublekm()` the sums of the variables
  were compared with centroids expressed as means.
* `factkm()`: random starts now alternate between a random partition with its
  optimal loadings (as before) and a random partition with a random orthonormal
  loading matrix (as in clustrd). Loadings derived from a random partition are
  almost always close to the Q smallest-variance components, so the old starts
  explored little: on the macro data the loss stayed at 4.65 even with 1000
  starts (clustrd: 4.56).
* `disfa()`: a cluster with a single variable got loading 1, which gives a
  negative uniqueness when the data are not standardized (`prep = 0` or `2`).
  The loading is now the standard deviation of the variable (uniqueness 0).
* `disfa()`: the chi-square is the Bartlett multiplier times the ML
  discrepancy F. It used `log|Sigma| - log|S|`, which equals F only when
  `tr(Sigma^-1 S) = J` exactly.
* `mrand()`: `n(n - 1)` was computed in 32-bit integer arithmetic, which
  overflows for n > 46341 and gave wrong values (e.g. 0.82 instead of 0.25 with
  n = 60000).
* `centree()`: the dendrogram now continues Ward's hierarchy from the K
  clusters, taking their sizes into account, and its heights are the increases
  in the within-cluster deviance (for `doublekm()`, of the double k-means loss).
  Before, the centroids were treated as single points, so the merging order and
  the heights did not correspond to Ward's criterion.
* `dpseudoF()`: the checks on `maxK` and `maxQ` used `&&` instead of `||` and
  did not stop invalid values.
* `factkm()` now fits factorial k-means (Vichi and Kiers, 2001). The loadings
  were updated with the eigenvectors of the largest eigenvalues of
  `X'(H_U)X`, which is the reduced k-means (RKM) update, so `factkm()` returned
  the same solution as `redkm()`. They are now the eigenvectors of the Q
  smallest eigenvalues of `X'(I - H_U)X`, which minimize the FKM loss
  `||XA - UYm||^2`; the best start is the one with the lowest loss, now
  returned as `loss`.
* `dispca()`, `disfa()`, `dpcakm()`: the check for empty variable clusters in the
  random start summed the indices of the empty columns, so an empty first
  cluster (index 0) went undetected. It now counts them.
* `doublekm()`, `redkm()`, `factkm()`, `dpcakm()`: the reported `pseudoF` is now
  computed from the best random start. It was computed from the last one, so it
  did not match the reported fit.
* `doublekm()`, `redkm()`, `factkm()`: `maxiter` is now enforced. The loop
  condition `fdif > tol || it >= maxiter` never stopped on the iteration count.
* `doublekm()`: centroid rows and columns are reordered together with the unit
  and variable clusters. Before, sizes and deviances were sorted but centroids
  were not, so the printed centroid matrix did not line up with them.
* `redkm()`, `factkm()`, `dpcakm()`: centroids are recomputed from the final
  (sorted and, with `rot = 1`, rotated) partition and loadings, so their rows
  match the printed cluster sizes and their columns match the loading matrix.
* `dpcakm()`: the "Summary of the latent factors" rows now follow the sorted
  components. Before, they were printed in the unsorted order.
* `redkm()`, `factkm()`: with `rot = 1`, the summary of the latent factors
  refers to the rotated components that are printed.
* `disfa()`: the Bartlett-corrected chi-square used integer division, which
  turned `(2J + 4Q + 11)/6` into its integer part. It now uses floating-point
  division.
* `disfa()`: RMSEA used `1/(n - 1)` in integer arithmetic, which is always 0,
  so RMSEA was `sqrt(F/df)`. It is now `sqrt(max(0, F/df - 1/(n - 1)))`.
* `disfa()`: GFI, AGFI, the log-likelihood, AIC and BIC are computed from the
  best solution instead of the last random start. The log-likelihood constant
  is now `-nJ/2 log(2 pi)` instead of `-n/2 log(2 pi)`.
* `disfa()`: the default `Rndstart` is 20, as documented. It was 10.
* `disfa()`: the p-value column is labelled `Pr(>|t|)` (it is a t-test with
  n - 2 df), and the standard error printed next to it is the one that test uses,
  `sqrt((1 - r^2)/(n - 2))`.
* `dispca()`, `disfa()`: Cronbach's alpha of each component is computed with
  `polarize = TRUE` (see below), so that a coherent component no longer gets a
  negative alpha. For a single-variable component alpha is reported as `NA` (it
  was reported as 1).
* `dpseudoF()`: the index divided the between deviance by itself (and used
  unsquared norms), so it returned `(nJ - KQ)/(KQ - 1)` regardless of the data.
  It now uses the between and within deviances of the double partition.
* `kaiserCrit()`: keeps components with eigenvalue greater than 1 (Kaiser's
  rule). It used a 0.9 threshold.
* `centree()`: uses `hclust(..., method = "ward.D2")`, which applies Ward's
  criterion to the Euclidean distances it is given. `"ward.D"` on unsquared
  distances does not.

## New features

* `autoplot()` method for the output of all the models: biplot (units coloured
  by cluster, centroids and loadings) or parallel coordinates plot of the
  component scores. It returns a ggplot object. The data are pre-processed as in
  the model.
* The output of the models now has class `drclust` (preceded by the name of the
  function, e.g. `redkm`). Its content and the way it is printed do not change.
* New functions `dummy()` and `mixprep()` for qualitative and mixed data.
  `dummy()` gives the complete disjunctive (indicator) coding. `mixprep()`
  gives the PCAMIX/FAMD coding: z-scores for quantitative variables, and
  centred indicator columns divided by the square root of the category
  frequency for qualitative ones. The result is analysed with `prep = 0`; for
  purely qualitative data its principal components are those of multiple
  correspondence analysis. `drop = TRUE` removes one category per variable, as
  needed by `fdkm()`.
* New function `fdkm()`: factor discriminant k-means (Rocci, Gattone and Vichi,
  2011), fitted as factorial k-means on the standardized principal components
  of the centred data, with loadings expressed on the original variables
  (`A'SA = I`). The solution does not depend on the scale of the variables, so
  there is no pre-processing argument.
* All model functions accept a user-supplied starting partition: `Ustart` (units)
  in `doublekm()`, `redkm()`, `factkm()`, `fdkm()`, `dpcakm()`, and `Vstart`
  (variables) in `doublekm()`, `dpcakm()`, `dispca()`, `disfa()`. Either a binary
  row-stochastic membership matrix or a vector of labels is accepted. The first
  run starts from it and the other `Rndstart - 1` runs from random partitions;
  with `Rndstart = 1` only the supplied start is used.
* `CronbachAlpha()` gains a logical argument `polarize` (default `FALSE`). With
  `polarize = TRUE`, the variables with a negative loading on the first principal
  component of their correlation matrix are reversed before the index is computed.
  `CronbachAlpha()` now returns `NA` for a single variable.

## Documentation

* `citation("drclust")` now gives the reference of the R Journal article
  (Prunila and Vichi, 2025), which is also shown when the package is attached.
* `mrand()` now cites Hubert and Arabie (1985) for the Adjusted Rand Index.
