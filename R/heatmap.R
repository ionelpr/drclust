# data heatmap on a reduced subspace (ordered by clusters, which are also ordered)

#' @name heatm
#' @title Heatmap of a partition in a reduced subspace
#' @description
#' Plots the heatmap of the component scores of the units (for doublekm, of the means of the variable-clusters). The clusters are ordered by the distance between their centroid and the grand mean and, within each cluster, the units are ordered by the distance from their centroid.
#' 
#' @usage heatm(data, drclust_out, prep = 1, dendrogram = FALSE)
#' 
#' @param data Units x variables data matrix.
#' @param drclust_out Out of either doublekm, redkm, factkm, fdkm or dpcakm.
#' @param prep Pre-processing of the data used to obtain drclust_out: 1 z-score transform (default), 2 min-max transform, 0 none. The data must be given as they were given to the model; an error is returned if data and prep do not agree with it (not checked for fdkm).
#' @param dendrogram Logical. If TRUE, the units are ordered by a hierarchical clustering of their scores (as done by pheatmap) instead of by cluster.
#' 
#' @return The pheatmap object, invisibly. Called for its side effects.
#'
#' @author Ionel Prunila, Maurizio Vichi
#' 
#' @references 
#' Kolde R. (2019) "pheatmap: Pretty Heatmaps" <https://cran.r-project.org/web/packages/pheatmap/index.html> 
#' 
#' @import pheatmap
#' @examples
#' # Iris data 
#' # Loading the numeric variables of iris data
#' iris <- as.matrix(iris[,-5]) 
#' 
#' # standardizing the data
#' iris <- scale(iris)
#' 
#' # applying a clustering algorithm
#' drclust_out <- dpcakm(iris, 20, 3)
#' 
#' # obtain a heatmap based on the output of the clustering algorithm and the data
#' h <- heatm(iris, drclust_out)
#' 
#' @export

require(pheatmap)
heatm = function(data, drclust_out, prep = 1, dendrogram = FALSE){
  if(missing(data) || missing(drclust_out))
    stop("The dataset and the model must be given")
  X <- .drclust_check(data, drclust_out)
  Y <- .drclust_scores(drclust_out, X, prep)$Y
  Q <- ncol(Y)
  rownames(Y) <- if(is.null(rownames(X))) seq_len(nrow(X)) else make.unique(rownames(X))
  colnames(Y) <- paste(if(is.null(drclust_out$A)) "Var-cluster" else "Component", seq_len(Q))
  U <- drclust_out$U
  cl <- max.col(U, ties.method = "first")
  centers <- crossprod(U, Y) / colSums(U)
  # clusters by distance from the grand mean, units by distance from their centroid
  dk <- rowSums(sweep(centers, 2, colMeans(Y))^2)
  du <- rowSums((Y - centers[cl, , drop = FALSE])^2)
  ord <- order(dk[cl], cl, du)
  ann <- data.frame(Cluster = factor(cl, levels = seq_len(ncol(U))), row.names = rownames(Y))
  sizes <- table(factor(cl[ord], levels = unique(cl[ord])))
  if(dendrogram)
    h <- pheatmap::pheatmap(Y[ord, , drop = FALSE], main = "Heatmap", cluster_cols = FALSE, annotation_row = ann)
  else
    h <- pheatmap::pheatmap(Y[ord, , drop = FALSE], main = "Heatmap", cluster_cols = FALSE, cluster_rows = FALSE,
                            gaps_row = cumsum(sizes)[-length(sizes)], annotation_row = ann)
  invisible(h)
}
