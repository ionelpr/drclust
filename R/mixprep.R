#' @name dummy
#' @title Complete disjunctive (dummy) coding of qualitative variables
#' @description
#' Codes one or more qualitative variables into the complete disjunctive (indicator) matrix: one 0/1 column for every category of every variable, so that each row has exactly one 1 per variable. No reference category is dropped.
#'
#' @usage dummy(x)
#'
#' @param x A factor, character or logical vector, or a data.frame (or matrix) whose columns are qualitative variables. Missing values are not allowed. Unused factor levels are dropped. Ordered factors are coded as nominal.
#'
#' @return An n x m binary matrix, with m the total number of categories. Columns are named \code{variable.category} (only \code{category} for a single vector). The attribute \code{assign} gives, for each column, the index of the variable it codes.
#'
#' @author Ionel Prunila, Maurizio Vichi
#'
#' @seealso \code{\link{mixprep}}
#'
#' @examples
#' G <- dummy(iris$Species)
#' head(G)
#' colSums(G)
#'
#' @export
dummy <- function(x){
  if(is.matrix(x))
    x <- as.data.frame(x, stringsAsFactors = FALSE)
  if(!is.data.frame(x)){
    G <- .indicator(x, "x")
    colnames(G) <- sub("^x\\.", "", colnames(G))
    attr(G, "assign") <- rep(1L, ncol(G))
    return(G)
  }
  if(is.null(names(x)))
    names(x) <- paste0("V", seq_along(x))
  blocks <- lapply(seq_along(x), function(j) .indicator(x[[j]], names(x)[j]))
  G <- do.call(cbind, blocks)
  attr(G, "assign") <- rep(seq_along(blocks), vapply(blocks, ncol, 1L))
  G
}

#' @name mixprep
#' @title Pre-processing of quantitative, qualitative and mixed data
#' @description
#' Transforms a data set with quantitative and/or qualitative variables into a numeric matrix to which the methods of the package can be applied with \code{prep = 0}. The coding is the one of principal component analysis of mixed data (PCAMIX; Kiers, 1991; Chavent, Kuentz-Simonet and Saracco, 2012), also known as factor analysis of mixed data (FAMD; Pagès, 2004):
#' \itemize{
#'   \item quantitative variables are standardized (z-scores, with variance computed with denominator n, as with \code{prep = 1});
#'   \item each qualitative variable is coded in its complete disjunctive (indicator) matrix (see \code{\link{dummy}}); every indicator column is centred and divided by the square root of the relative frequency of its category, \eqn{(g_s - p_s)/\sqrt{p_s}}.
#' }
#'
#' @details
#' With this coding the squared Euclidean distance between two units is the sum of the squared differences of their z-scores plus, for every qualitative variable on which they differ, \eqn{1/p_a + 1/p_b}, where \eqn{p_a} and \eqn{p_b} are the relative frequencies of their two categories (the chi-squared distance of multiple correspondence analysis). Hence:
#' \itemize{
#'   \item when all variables are qualitative, principal component analysis of the coded matrix is multiple correspondence analysis (MCA): its eigenvalues are those of MCA multiplied by the number of variables;
#'   \item when all variables are quantitative, the coding is the z-score transform, and the results equal those obtained with \code{prep = 1};
#'   \item a qualitative variable with \eqn{m_j} categories has total variance \eqn{m_j - 1}, the number of dimensions it spans, whatever the frequencies of its categories (a quantitative variable has variance 1). The variance of each principal component of the coded matrix is the sum of the squared correlations of the quantitative variables and of the squared correlation ratios of the qualitative variables with it, all bounded by 1, so that on each component the two types of variables are measured on the same scale (Kiers, 1991; Chavent, Kuentz-Simonet and Saracco, 2012).
#' }
#' The same coding is used by the function \code{cluspcamix} of the package clustrd, which implements mixed reduced and factorial k-means (van de Velden, Iodice D'Enza and Markos, 2019; Vichi, Vicari and Kiers, 2019).
#' The coded matrix must be analysed with \code{prep = 0}: standardizing it again (\code{prep = 1}) would replace the weights \eqn{1/\sqrt{p_s}} with \eqn{1/\sqrt{p_s(1 - p_s)}}, losing the properties above.
#'
#' All categories are kept, so the coding does not depend on the choice of a reference category. Since the centred indicator columns of a qualitative variable sum to zero, its coded columns are linearly dependent, and the coded matrix has rank deficiency equal to the number of qualitative variables. This is harmless for \code{redkm} and \code{factkm}, but not for \code{fdkm}, which needs a non-singular covariance matrix: for \code{fdkm} use \code{drop = TRUE}, which removes the first category of each qualitative variable. Since FDKM is invariant to non-singular linear transformations of the variables, its solution does not depend on which category is removed nor on the scaling of the columns.
#'
#' In the methods that partition the variables (\code{doublekm}, \code{dpcakm}, \code{dispca}, \code{disfa}) each indicator column is a variable, so the categories of one qualitative variable may be assigned to different clusters of variables. If this is not wanted, the categories of a variable can be kept together through \code{constr}, using the \code{assign} attribute. Note also that \code{disfa} assumes normally distributed variables.
#'
#' @usage mixprep(X, drop = FALSE)
#'
#' @param X A data.frame (or matrix) with n units in the rows. Numeric (or integer) columns are treated as quantitative; factor, character and logical columns as qualitative (ordered factors are treated as nominal). A numeric variable to be treated as qualitative must be converted with \code{factor()} first. Missing values are not allowed.
#' @param drop If TRUE, the first category of each qualitative variable is removed (needed only for \code{fdkm}, see Details). Default FALSE.
#'
#' @return A numeric n x p matrix (p = number of quantitative variables + total number of retained categories), with column names \code{variable} or \code{variable.category}, and the attributes:
#' \item{assign}{For each column, the index of the original variable it codes.}
#' \item{type}{For each original variable, \code{"quanti"} or \code{"quali"}.}
#' \item{scaled:center}{Column means subtracted (means of the variables and relative frequencies of the categories).}
#' \item{scaled:scale}{Column divisors (standard deviations and square roots of the relative frequencies).}
#'
#' @author Ionel Prunila, Maurizio Vichi
#'
#' @references
#' Chavent M., Kuentz-Simonet V., Saracco J. (2012) "Orthogonal rotation in PCAMIX" <doi:10.1007/s11634-012-0105-3>
#'
#' Kiers H.A.L. (1991) "Simple structure in component analysis techniques for mixtures of qualitative and quantitative variables" <doi:10.1007/BF02294458>
#'
#' Pagès J. (2004) "Analyse factorielle de données mixtes" Revue de Statistique Appliquée 52(4), 93-111
#'
#' van de Velden M., Iodice D'Enza A., Markos A. (2019) "Distance-based clustering of mixed data" <doi:10.1002/wics.1456>
#'
#' Vichi M., Vicari D., Kiers H.A.L. (2019) "Clustering and dimension reduction for mixed variables" <doi:10.1007/s41237-018-0068-6>
#'
#' @seealso \code{\link{dummy}}
#'
#' @examples
#' # mixed data: four quantitative and one qualitative variable
#' Xm <- mixprep(iris)
#' attr(Xm, "assign")
#'
#' # the coded matrix is analysed with prep = 0
#' out <- redkm(Xm, K = 3, Q = 2, Rndstart = 10, prep = 0)
#' table(cluster(out$U), iris$Species)
#'
#' # FDKM: one category per qualitative variable is removed
#' out2 <- fdkm(mixprep(iris, drop = TRUE), K = 3, Q = 2, Rndstart = 10)
#'
#' @export
mixprep <- function(X, drop = FALSE){
  if(is.matrix(X))
    X <- as.data.frame(X, stringsAsFactors = FALSE)
  if(!is.data.frame(X))
    stop("X must be a data.frame or a matrix")
  if(!is.logical(drop) || length(drop) != 1 || is.na(drop))
    stop("drop must be TRUE or FALSE")
  n <- nrow(X)
  if(n < 2)
    stop("X must have at least two rows")
  if(is.null(names(X)))
    names(X) <- paste0("V", seq_along(X))
  quanti <- vapply(X, function(v) is.numeric(v) && !is.factor(v), TRUE)
  quali <- vapply(X, function(v) is.factor(v) || is.character(v) || is.logical(v), TRUE)
  if(any(!quanti & !quali))
    stop("unsupported column type in: ", paste(names(X)[!quanti & !quali], collapse = ", "))

  blocks <- vector("list", ncol(X)); ctr <- scl <- vector("list", ncol(X))
  for(j in seq_along(X)){
    v <- X[[j]]
    if(anyNA(v))
      stop("missing values in variable ", names(X)[j])
    if(quanti[j]){
      m <- mean(v); s <- sqrt(mean((v - m)^2))
      if(s == 0)
        stop("variable ", names(X)[j], " is constant")
      B <- matrix((v - m) / s, ncol = 1, dimnames = list(NULL, names(X)[j]))
      ctr[[j]] <- m; scl[[j]] <- s
    }
    else{
      G <- .indicator(v, names(X)[j])
      if(ncol(G) < 2)
        stop("qualitative variable ", names(X)[j], " has a single category")
      if(drop)
        G <- G[, -1, drop = FALSE]
      p <- colMeans(G)
      B <- sweep(sweep(G, 2, p), 2, sqrt(p), "/")
      ctr[[j]] <- p; scl[[j]] <- sqrt(p)
    }
    blocks[[j]] <- B
  }
  Z <- do.call(cbind, blocks)
  rownames(Z) <- rownames(X)
  attr(Z, "assign") <- rep(seq_along(blocks), vapply(blocks, ncol, 1L))
  attr(Z, "type") <- stats::setNames(ifelse(quanti, "quanti", "quali"), names(X))
  attr(Z, "scaled:center") <- stats::setNames(unlist(ctr, use.names = FALSE), colnames(Z))
  attr(Z, "scaled:scale") <- stats::setNames(unlist(scl, use.names = FALSE), colnames(Z))
  Z
}

# indicator matrix of one qualitative variable (internal)
.indicator <- function(v, name){
  if(!(is.factor(v) || is.character(v) || is.logical(v)))
    stop("variable ", name, " is not qualitative (factor, character or logical)")
  if(anyNA(v))
    stop("missing values in variable ", name)
  f <- droplevels(factor(v, ordered = FALSE))
  G <- matrix(0, length(f), nlevels(f), dimnames = list(NULL, paste0(name, ".", levels(f))))
  G[cbind(seq_along(f), as.integer(f))] <- 1
  G
}
