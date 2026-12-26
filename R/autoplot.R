#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot

#' @name autoplot.drclust
#' @title Biplot and parallel coordinates plot of a drclust solution
#' @description
#' Displays the units, coloured by cluster, and the variable loadings in the space of the estimated components (or factors). With type = "parcoord", the component scores of the units are displayed as a parallel coordinates plot. The result is a ggplot object, which can be customized by adding labels, scales, themes and layers.
#'
#' @usage \method{autoplot}{drclust}(object, data, type = c("biplot", "parcoord"), dims = c(1, 2),
#'   prep = 1, loadings = TRUE, centers = TRUE, circle = TRUE, labels = FALSE,
#'   arrow.scale = NULL, point.size = 2, ...)
#'
#' @param object Output of doublekm, redkm, factkm, fdkm, dpcakm, dispca or disfa.
#' @param data Units x variables data matrix (or data.frame) given to the function that produced object, not pre-processed. It can be omitted for fdkm.
#' @param type "biplot" (default) or "parcoord" (parallel coordinates plot of the component scores).
#' @param dims Components to be displayed: two for the biplot, at least two for the parallel coordinates plot (where all of them are displayed by default).
#' @param prep Pre-processing of the data used to obtain object: 1 z-score transform (default), 2 min-max transform, 0 none. An error is returned if it does not agree with the solution (this cannot be checked for disfa).
#' @param loadings Logical. Should the loadings be displayed as arrows? Not used for doublekm, which has no loadings.
#' @param centers Logical. Should the centroids of the clusters be displayed (as crosses)? Not used for dispca and disfa.
#' @param circle Logical. Should the circle of radius arrow.scale be displayed? An arrow reaching it has length one, the largest possible length of a row of an orthonormal loading matrix. Not used for doublekm and fdkm.
#' @param labels Logical. Should the units be labelled with the row names of data?
#' @param arrow.scale Positive number by which the loadings are multiplied. By default, it is chosen on the basis of the scores.
#' @param point.size Size of the points.
#' @param ... Not used.
#'
#' @details
#' The scores of the units are XA, where X is the pre-processed data matrix and A the loading matrix. For doublekm, they are the means of the variables of each variable-cluster. For disfa, they are rescaled as in the function disfa. The minimum and the maximum of every component are 0 and 1 in the parallel coordinates plot.
#'
#' @return A ggplot object.
#'
#' @author Ionel Prunila, Maurizio Vichi
#'
#' @seealso \code{\link{heatm}}, \code{\link{centree}}, \code{\link{silhouette}}
#'
#' @examples
#' X <- as.matrix(iris[, -5])
#' out <- redkm(X, K = 3, Q = 2)
#'
#' # Biplot
#' autoplot(out, X)
#'
#' # Parallel coordinates plot
#' autoplot(out, X, type = "parcoord")
#'
#' # The result is a ggplot object
#' autoplot(out, X, circle = FALSE) + ggplot2::ggtitle("Iris data")
#'
#' @method autoplot drclust
#' @export
autoplot.drclust <- function(object, data, type = c("biplot", "parcoord"), dims = c(1, 2),
                             prep = 1, loadings = TRUE, centers = TRUE, circle = TRUE,
                             labels = FALSE, arrow.scale = NULL, point.size = 2, ...){
  type <- match.arg(type)
  if(is.null(object$A) && is.null(object$V))
    stop("object does not contain a solution")
  if(missing(data)){
    if(is.null(object$scores))
      stop("The data must be given")
    data <- NULL
  }
  sc <- .drclust_scores(object, data, prep)
  Y <- sc$Y
  Q <- ncol(Y)
  if(type == "parcoord" && missing(dims))
    dims <- seq_len(Q)
  if(!is.numeric(dims) || length(dims) < 2 || anyDuplicated(dims) || !all(dims %in% seq_len(Q)))
    stop("dims must contain (at least) two different components among the ", Q, " of the solution")
  if(type == "biplot" && length(dims) != 2)
    stop("The biplot displays two components")

  # units
  lab <- if(is.null(rownames(Y))) as.character(seq_len(nrow(Y))) else rownames(Y)
  df <- data.frame(unit = seq_len(nrow(Y)), label = lab, stringsAsFactors = FALSE)
  U <- object$U
  K <- if(is.null(U)) 0 else ncol(U)
  if(K > 0)
    df$cluster <- factor(max.col(U, ties.method = "first"), levels = seq_len(K))
  what <- if(inherits(object, "disfa")) "Factor" else if(is.null(object$A)) "Variable-cluster" else "Component"
  axis <- paste(what, dims)

  # parallel coordinates plot -------------------------------------------------
  if(type == "parcoord"){
    S <- Y[, dims, drop = FALSE]
    S <- apply(S, 2, function(y) if(diff(range(y)) > 0) (y - min(y)) / diff(range(y)) else rep(0.5, length(y)))
    long <- df[rep(seq_len(nrow(df)), length(dims)), , drop = FALSE]
    long$component <- factor(rep(axis, each = nrow(df)), levels = axis)
    long$score <- as.vector(S)
    p <- if(K > 0)
      ggplot2::ggplot(long, ggplot2::aes(x = .data$component, y = .data$score, group = .data$unit, colour = .data$cluster))
    else
      ggplot2::ggplot(long, ggplot2::aes(x = .data$component, y = .data$score, group = .data$unit))
    p <- p + ggplot2::geom_line(alpha = 0.6) +
      ggplot2::labs(x = NULL, y = "Score (0 = minimum, 1 = maximum)", colour = "Cluster") +
      ggplot2::theme_minimal()
    return(p)
  }

  # biplot --------------------------------------------------------------------
  df$x <- Y[, dims[1]]
  df$y <- Y[, dims[2]]
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey85") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey85")
  # the shapes are used together with the colours when they are enough
  if(K == 0)
    p <- p + ggplot2::geom_point(size = point.size, colour = "grey30")
  else if(K <= 6)
    p <- p + ggplot2::geom_point(ggplot2::aes(colour = .data$cluster, shape = .data$cluster), size = point.size)
  else
    p <- p + ggplot2::geom_point(ggplot2::aes(colour = .data$cluster), size = point.size)

  if(K > 0 && centers){
    M <- crossprod(U, Y) / colSums(U)
    cen <- data.frame(x = M[, dims[1]], y = M[, dims[2]], cluster = factor(seq_len(K), levels = seq_len(K)))
    p <- p + ggplot2::geom_point(data = cen, ggplot2::aes(colour = .data$cluster), shape = 4,
                                 size = 2 * point.size, stroke = 1.2, show.legend = FALSE)
  }
  # the labels of the units and of the variables are placed together, so that they do not overlap
  txt <- if(labels) data.frame(df[, c("x", "y", "label")], face = "plain") else NULL

  A <- object$A
  if(!is.null(A) && loadings){
    if(is.null(arrow.scale)){
      len <- if(inherits(object, "fdkm")) max(sqrt(rowSums(A[, dims]^2))) else 1
      arrow.scale <- max(abs(Y[, dims])) / len
    }
    if(!is.numeric(arrow.scale) || length(arrow.scale) != 1 || !is.finite(arrow.scale) || arrow.scale <= 0)
      stop("arrow.scale must be a positive number")
    var <- sc$variables
    arr <- data.frame(x = A[, dims[1]] * arrow.scale, y = A[, dims[2]] * arrow.scale, label = var,
                      stringsAsFactors = FALSE)
    # variables with null loadings on both the components have no arrow
    arr <- arr[arr$x != 0 | arr$y != 0, , drop = FALSE]
    if(circle && !inherits(object, "fdkm")){
      th <- seq(0, 2 * pi, length.out = 200)
      p <- p + ggplot2::geom_path(data = data.frame(x = arrow.scale * cos(th), y = arrow.scale * sin(th)),
                                  linetype = "dashed", colour = "grey70")
    }
    p <- p +
      ggplot2::geom_segment(data = arr, ggplot2::aes(x = 0, y = 0, xend = .data$x, yend = .data$y),
                            arrow = grid::arrow(length = grid::unit(0.2, "cm")), colour = "grey30")
    if(nrow(arr) > 0)
      txt <- rbind(txt, data.frame(arr, face = "bold"))
  }
  if(!is.null(txt))
    p <- p + ggrepel::geom_text_repel(data = txt, ggplot2::aes(label = .data$label, fontface = .data$face),
                                      size = 3.2, colour = "grey15", segment.colour = "grey60",
                                      max.overlaps = Inf, seed = 1)
  p + ggplot2::coord_equal() +
    ggplot2::labs(x = axis[1], y = axis[2], colour = "Cluster", shape = "Cluster") +
    ggplot2::theme_minimal()
}

# scores of the units in the space of the components (internal)
.drclust_scores <- function(object, data, prep){
  A <- object$A
  J <- if(is.null(A)) nrow(object$V) else nrow(A)
  if(!is.null(data)){
    X <- as.matrix(data)
    if(!is.numeric(X))
      stop("data must be a numeric matrix or data.frame")
    if(anyNA(X))
      stop("data must not contain missing values")
    if(ncol(X) != J || (!is.null(object$U) && nrow(X) != nrow(object$U)))
      stop("data and object do not have the same units and variables")
    variables <- colnames(X)
    units <- rownames(X)
  }
  else{
    variables <- rownames(A)
    units <- NULL
  }
  if(is.null(variables))
    variables <- paste0("V", seq_len(J))

  if(inherits(object, "fdkm"))
    Y <- object$scores
  else{
    X <- .drclust_prep(object, X, prep)
    if(is.null(A)) # double k-means: means over the variable-clusters
      Y <- sweep(X %*% object$V, 2, colSums(object$V), "/")
    else{
      Y <- X %*% A
      if(inherits(object, "disfa")){
        Y <- sweep(Y, 2, colMeans(Y))
        Y <- sweep(Y, 2, sqrt(colSums(A^2)) / sqrt(colMeans(Y^2)), "*")
      }
    }
  }
  dimnames(Y) <- list(units, NULL)
  list(Y = Y, variables = variables)
}

# data pre-processed as in the C++ functions; stops if they do not agree with object (internal)
.drclust_prep <- function(object, X, prep){
  if(length(prep) != 1 || !(prep %in% 0:2))
    stop("prep must be equal to 0, 1 or 2")
  if(prep == 1){
    Xc <- sweep(X, 2, colMeans(X))
    X <- sweep(Xc, 2, sqrt(colMeans(Xc^2)), "/")
  }
  else if(prep == 2){
    mn <- apply(X, 2, min)
    X <- sweep(sweep(X, 2, mn), 2, apply(X, 2, max) - mn, "/")
  }
  # the total deviance of fdkm refers to the scores
  if(!is.null(object$totss) && !inherits(object, "fdkm") &&
     !isTRUE(all.equal(sum(X^2), as.numeric(object$totss), tolerance = 1e-6)))
    stop("data and prep do not agree with the model: give the data and the value of prep used to obtain it")
  X
}

# checks on the data and on the partition of the units (internal)
.drclust_check <- function(data, drclust_out){
  if(is.null(data) || is.null(drclust_out))
    stop("The data or the model are empty")
  if(is.null(drclust_out$U))
    stop("The model must provide a partition of the units (doublekm, redkm, factkm, fdkm or dpcakm)")
  X <- as.matrix(data)
  if(!is.numeric(X))
    stop("The data set is not a numeric data.frame or matrix")
  if(anyNA(X))
    stop("The data must not contain NA values")
  if(nrow(X) != nrow(drclust_out$U))
    stop("The data and the model do not have the same units")
  X
}

#' @noRd
#' @method print drclust
#' @export
print.drclust <- function(x, ...){
  # printed as a plain list, as in the previous versions
  print(unclass(x), ...)
  invisible(x)
}
