#' @name fdkm
#' @title Factor discriminant k-means
#' @description
#' Performs factor discriminant k-means (FDKM; Rocci, Gattone and Vichi, 2011): a partition of the units into K clusters and Q components of the variables, estimated simultaneously. As in factorial and reduced k-means, the clusters are sought in the reduced space spanned by the components, but the component scores are constrained to be uncorrelated and of unit variance (A'SA = I, with S the covariance matrix of the centred data). The total deviance in the reduced space is therefore constant, so that minimizing the within-cluster deviance (as in FKM) and maximizing the between-cluster deviance (as in RKM) give the same solution; in this sense FDKM combines linear discriminant analysis and k-means.
#'
#' Following Rocci, Gattone and Vichi (2011), the solution is obtained by fitting factorial k-means to the standardized principal components of the centred data (where it coincides with reduced k-means, so \code{redkm} is used), and by expressing the resulting loadings in terms of the original variables. The data are only centred: the solution does not depend on the scale of the variables (rescaling a variable leaves the partition, the fit and the scores unchanged), so no pre-processing argument is needed. FDKM requires the covariance matrix of the data to be non-singular (more units than variables and no linearly dependent variables).
#'
#' @usage fdkm(X, K, Q, Rndstart = 20, verbose = 0, maxiter = 100, tol = 1e-6,
#'      print = 0, Ustart = NULL)
#'
#' @param X Units x variables numeric data matrix.
#' @param K Number of clusters for the units.
#' @param Q Number of components for the variables.
#' @param Rndstart Number of runs to be performed (Default is 20).
#' @param verbose Outputs basic summary statistics for each run (1 = enabled; 0 = disabled, default option).
#' @param maxiter Maximum number of iterations allowed (if convergence is not yet reached. Default is 100).
#' @param tol Tolerance threshold (maximum difference between the values of the objective function of two consecutive iterations such that convergence is assumed. Default is 1e-6).
#' @param print Prints summary statistics of the results (1 = enabled; 0 = disabled, default option).
#' @param Ustart Optional starting partition of the units: an n x K binary, row-stochastic membership matrix, or a vector of n cluster labels in 1, ..., K. If given, the first run starts from it and the remaining Rndstart - 1 runs from random partitions; with Rndstart = 1 the algorithm is run from it only. Default NULL (all runs start from random partitions).
#'
#' @return \item{U}{Units x clusters membership matrix (binary and row-stochastic), clusters sorted by decreasing size.}
#' @return \item{A}{Variables x components loading matrix, referred to the centred original variables, such that the component scores XA are uncorrelated and of unit variance. Components are sorted by decreasing between-cluster deviance.}
#' @return \item{centers}{Clusters x components matrix of the centroids in the reduced space.}
#' @return \item{scores}{Units x components matrix of the component scores.}
#' @return \item{withinss}{Vector of within-cluster deviances in the reduced space, one per cluster.}
#' @return \item{betweenss}{Between-cluster deviance in the reduced space.}
#' @return \item{totss}{Total deviance in the reduced space (equal to nQ, constant).}
#' @return \item{size}{Number of units assigned to each cluster.}
#' @return \item{pseudoF}{Calinski-Harabasz index of the partition, computed in the reduced space.}
#' @return \item{loss}{Within-cluster deviance in the reduced space (minimized), equal to totss - betweenss.}
#' @return \item{loop}{The index of the (best) run from which the results have been chosen.}
#' @return \item{it}{The number of iterations performed during the (best) run.}
#'
#' @author Ionel Prunila, Maurizio Vichi
#'
#' @references
#' Rocci R., Gattone S.A., Vichi M. (2011) "A new dimension reduction method: factor discriminant k-means" <doi:10.1007/s00357-011-9085-9>
#'
#' Vichi M., Kiers H.A.L. (2001) "Factorial k-means analysis for two-way data" <doi:10.1016/S0167-9473(00)00064-5>
#'
#' @examples
#' # Iris data
#' # Loading the numeric variables of iris data
#' iris <- as.matrix(iris[,-5])
#'
#' # factor discriminant k-means with 3 unit-clusters and 2 components
#' out <- fdkm(iris, K = 3, Q = 2, Rndstart = 15)
#'
#' # the component scores are uncorrelated and of unit variance
#' round(crossprod(out$scores) / nrow(iris), 6)
#'
#' @export
fdkm <- function(X, K, Q, Rndstart = 20, verbose = 0, maxiter = 100, tol = 1e-6, print = 0, Ustart = NULL){
  if(missing(X) || missing(K) || missing(Q))
    stop("X, K and Q must be given")
  X <- as.matrix(X)
  if(!is.numeric(X))
    stop("X must be a numeric matrix or data.frame")
  if(anyNA(X))
    stop("X must not contain missing values")
  n <- nrow(X)
  J <- ncol(X)
  if(n <= J)
    stop("FDKM requires more units than variables")
  if(print != 0 && print != 1)
    stop("print must be equal to 0 or 1")

  # centring and standardized principal components (A'SA = I constraint)
  # (the solution is scale invariant: the variables are first brought to unit
  #  variance only for numerical stability, and the scaling is undone in A)
  Xc <- sweep(X, 2, colMeans(X))
  sdv <- sqrt(colSums(Xc^2) / n)
  if(any(sdv <= 0))
    stop("X contains constant variables")
  R <- crossprod(sweep(Xc, 2, sdv, "/")) / n
  e <- eigen(R, symmetric = TRUE)
  if(min(e$values) <= 1e-10 * max(e$values))
    stop("The covariance matrix of X is singular: FDKM requires linearly independent variables (for qualitative variables coded with mixprep, use drop = TRUE)")
  Sih <- diag(1 / sdv, J) %*% e$vectors %*% diag(1 / sqrt(e$values), J)
  Z <- Xc %*% Sih
  colnames(Z) <- paste0("SPC", seq_len(J))

  # FKM on the standardized principal components. There FKM and RKM have the same loss (up to a
  # constant) and the same updates, so redkm is used (its starts suit this case)
  out <- redkm(Z, K = K, Q = Q, Rndstart = Rndstart, verbose = verbose, maxiter = maxiter,
               tol = tol, rot = 0, prep = 0, print = 0, Ustart = Ustart)
  if(is.null(out$U))
    stop("redkm did not return a solution: check the arguments")

  # loadings on the original (centred) variables, scores and centroids
  U <- out$U
  A <- Sih %*% out$A
  Y <- Xc %*% A
  su <- colSums(U)
  centers <- diag(1 / su, K) %*% t(U) %*% Y
  # components sorted by decreasing between-cluster deviance
  ord <- order(colSums((U %*% centers)^2), decreasing = TRUE)
  A <- A[, ord, drop = FALSE]
  Y <- Y[, ord, drop = FALSE]
  centers <- centers[, ord, drop = FALSE]
  rownames(A) <- colnames(X)
  colnames(A) <- colnames(Y) <- colnames(centers) <- paste0("Comp ", seq_len(Q))
  rownames(centers) <- paste0("Clust ", seq_len(K))

  between <- sum((U %*% centers)^2)
  total <- n * Q
  within <- total - between
  withinss <- sapply(seq_len(K), function(k) sum(sweep(Y[U[, k] == 1, , drop = FALSE], 2, centers[k, ])^2))
  pseudoF <- (between / (K - 1)) / (within / (n - K))

  if(print == 1){
    cat("\n>> Between-cluster deviance in the reduced space (% of the total, constant = nQ):", 100 * between / total, "\n")
    cat("\n>> Centroid Matrix (Unit-centroids x Components):\n\n")
    print(centers)
    cat("\n>> Unit-clusters:\n\n")
    tab <- rbind(Size = su, Deviance = withinss)
    colnames(tab) <- paste0("Clust ", seq_len(K))
    print(tab)
    cat("\n>> Loading Matrix (Manifest Variables x Components):\n\n")
    print(A)
    cat("\n>> pseudoF Statistic (Calinski-Harabasz, reduced space):", pseudoF, "\n")
  }

  out <- list(U = U, A = A, centers = centers, scores = Y, withinss = withinss,
                 betweenss = between, totss = total, size = su, pseudoF = pseudoF,
                 loss = within, loop = out$loop, it = out$it)
  class(out) <- c("fdkm", "drclust")
  invisible(out)
}
