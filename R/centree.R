#' @name centree
#' @title Ward dendrogram of the centroids of partitioning models
#' @description
#' Plots the Ward (1963) dendrogram obtained by successively merging the K clusters of a partitioning model. The plot is a diagnostic tool for the choice of the number of clusters.
#'
#' @details
#' The hierarchy starts from the K clusters of the model, with their centroids and sizes, and at each step merges the two clusters whose merger gives the smallest increase in the within-cluster deviance (Ward's minimum-variance criterion). Merging clusters a and b, with sizes \eqn{n_a}, \eqn{n_b} and centroids \eqn{c_a}, \eqn{c_b}, increases the within-cluster deviance by \eqn{n_a n_b/(n_a + n_b) ||c_a - c_b||^2}, which is the height at which they are joined. Hence the heights are the increases in the loss function of the model (with the loadings kept fixed) and the tree is the upper part of the Ward tree that would be obtained from the units. Distances are computed in the space of the centroids (the reduced space for \code{redkm}, \code{factkm}, \code{fdkm} and \code{dpcakm}); for \code{doublekm} each column of the centroid matrix is weighted by the number of variables in the corresponding variable-cluster.
#'
#' @usage centree(drclust_out)
#'
#' @param drclust_out Output of either doublekm, redkm, factkm, fdkm or dpcakm.
#'
#' @return \item{centroids-dm}{Centroids x centroids Euclidean distance matrix (in the space where the merging costs are computed).}
#'
#' @author Ionel Prunila, Maurizio Vichi
#'
#' @references
#' Ward J. H. (1963) "Hierarchical Grouping to Optimize an Objective Function" <doi:10.1080/01621459.1963.10500845>
#'
#' @examples
#' # Iris data
#' # Loading the numeric variables of iris data
#' iris <- as.matrix(iris[,-5])
#'
#' dc_out <- dpcakm(iris, 20, 3)
#' d <- centree(dc_out)
#'
#' @export
centree = function(drclust_out){
  tryCatch(
    expr = {
  centers = drclust_out$centers
  if(is.null(centers))
    stop("The centroid matrix is empty")
  centers = as.matrix(centers)
  if(nrow(centers)<3)
    stop("The dendrogram can be built from at least 3 centroids")
  if(any(is.na(centers)))
    stop("The centroid matrix must not contain NA values")
  if(!is.numeric(centers))
    stop("The centroid matrix is not numeric")
  if(is.null(drclust_out$U) || ncol(drclust_out$U) != nrow(centers))
    stop("The membership matrix U of the model is needed")
  size <- colSums(drclust_out$U)
  # double k-means: each centroid value is repeated over the variables of its variable-cluster
  if(!is.null(drclust_out$V) && is.null(drclust_out$A) && ncol(drclust_out$V) == ncol(centers))
    centers <- sweep(centers, 2, sqrt(colSums(drclust_out$V)), "*")
  d <- dist(centers)
  # Ward distances between clusters: sqrt(2 n_a n_b / (n_a + n_b)) ||c_a - c_b||. With members = size,
  # hclust("ward.D2") continues the Ward hierarchy from the K clusters; a merging height h corresponds
  # to an increase h^2/2 in the within-cluster deviance.
  dW <- as.dist(sqrt(2 * outer(size, size) / outer(size, size, "+")) * as.matrix(d))
  hc <- hclust(dW, method = "ward.D2", members = size)
  hc$height <- hc$height^2 / 2
  hc$labels <- paste0("C", seq_len(nrow(centers)), " (", size, ")")
  plot(hc, xlab = "centroids (cluster size)", sub = "", ylab = "Increase in the within-cluster deviance", main = "Centroids Dendrogram (Ward)")
  return("centroids-dm" = d)
    }
  ,
  warning = function(w){
    message("Please provide the proper argument to the function")
  }
  )
}
