# Centralized input validation and initialization helpers for CensMFM

.validate_fit_inputs <- function(cc, LI, LS, y, mu, Sigma, shape, nu, pii, g,
                                 get.init, family, error, iter.max, kmeans.param) {
  y <- as.matrix(y)
  dimnames(y) <- NULL
  if (!is.numeric(y)) stop("The response y must be a numeric matrix.", call. = FALSE)

  cc <- as.matrix(cc)
  LI <- as.matrix(LI)
  LS <- as.matrix(LS)
  dimnames(cc) <- NULL
  dimnames(LI) <- NULL
  dimnames(LS) <- NULL

  n <- nrow(y)
  p <- ncol(y)
  if (n < 1L || p < 1L) stop("y must have at least one row and one column.", call. = FALSE)
  if (!identical(dim(cc), c(n, p))) stop("cc must have the same dimensions as y.", call. = FALSE)
  if (!identical(dim(LI), c(n, p)) || !identical(dim(LS), c(n, p))) {
    stop("LI and LS must have the same dimensions as y.", call. = FALSE)
  }

  if (is.list(family)) {
    if (length(family) < 2L || !identical(family[[1L]], family[[2L]])) {
      stop("Different family specified.", call. = FALSE)
    }
    family <- family[[1L]]
  }
  if (!is.character(family) || length(family) != 1L || is.na(family) ||
      !(family %in% c("SN", "Normal", "t"))) {
    stop(paste("Family", family, "not recognized."), call. = FALSE)
  }

  if (length(g) == 0L || !is.numeric(g) || length(g) != 1L || !is.finite(g) || g < 1 || g %% 1 != 0) {
    stop("g must be a positive integer.", call. = FALSE)
  }
  g <- as.integer(g)

  if (!is.numeric(error) || length(error) != 1L || !is.finite(error) || error <= 0) {
    stop("error must be a positive numeric scalar.", call. = FALSE)
  }
  if (!is.numeric(iter.max) || length(iter.max) != 1L || !is.finite(iter.max) || iter.max < 1) {
    stop("iter.max must be a positive integer.", call. = FALSE)
  }
  iter.max <- as.integer(iter.max)

  if (family == "t") {
    if (is.null(nu) || !is.numeric(nu) || length(nu) != g || any(!is.finite(nu)) || any(nu <= 0)) {
      stop("For family = 't', nu must be a positive numeric vector of length g.", call. = FALSE)
    }
    nu <- as.numeric(nu)
  }

  if (!isTRUE(get.init)) {
    if (length(mu) != g || length(Sigma) != g || length(pii) != g) {
      stop("The model is not specified correctly (mu, Sigma, and pii must have length g).", call. = FALSE)
    }
    if (!is.numeric(pii) || any(!is.finite(pii)) || any(pii <= 0) || abs(sum(pii) - 1) > 1e-6) {
      stop("pii must contain positive weights summing to 1.", call. = FALSE)
    }
    pii <- as.numeric(pii) / sum(pii)
    for (j in seq_len(g)) {
      mu[[j]] <- as.numeric(mu[[j]])
      dimnames(mu[[j]]) <- NULL
      if (length(mu[[j]]) != p || any(!is.finite(mu[[j]]))) {
        stop("Each element of mu must be a finite numeric vector of length p.", call. = FALSE)
      }
      Sigma[[j]] <- .sym(as.matrix(Sigma[[j]]))
      dimnames(Sigma[[j]]) <- NULL
      if (!identical(dim(Sigma[[j]]), c(p, p)) || any(!is.finite(Sigma[[j]]))) {
        stop("Each element of Sigma must be a finite p x p matrix.", call. = FALSE)
      }
      if (family == "SN") {
        if (is.null(shape) || length(shape) != g) {
          stop("For family = 'SN', shape must be a list of length g.", call. = FALSE)
        }
        shape[[j]] <- as.numeric(shape[[j]])
        dimnames(shape[[j]]) <- NULL
        if (length(shape[[j]]) != p || any(!is.finite(shape[[j]]))) {
          stop("Each element of shape must be a finite numeric vector of length p.", call. = FALSE)
        }
      }
    }
  }

  list(
    cc = cc, LI = LI, LS = LS, y = y, n = n, p = p,
    mu = mu, Sigma = Sigma, shape = shape, nu = nu, pii = pii,
    g = g, family = family, error = error, iter.max = iter.max,
    kmeans.param = kmeans.param
  )
}

.init_params_kmeans <- function(y, g, family, kmeans.param = NULL) {
  p <- ncol(y)
  y1 <- if (anyNA(y)) stats::na.omit(y) else y
  if (nrow(y1) < g) {
    stop("Not enough complete observations to initialize g clusters via kmeans.", call. = FALSE)
  }

  k_iter <- if (!is.null(kmeans.param$iter.max)) kmeans.param$iter.max else 50L
  k_nstart <- if (!is.null(kmeans.param$n.start)) kmeans.param$n.start else 1L
  k_alg <- if (!is.null(kmeans.param$algorithm)) kmeans.param$algorithm else "Hartigan-Wong"

  global_var <- stats::var(y1)
  if (!is.matrix(global_var)) global_var <- matrix(global_var, p, p)
  global_var <- .sym(global_var)
  if (any(!is.finite(global_var))) global_var <- diag(p)

  mu <- vector("list", g)
  Sigma <- vector("list", g)
  shape <- vector("list", g)

  if (g > 1L) {
    init <- stats::kmeans(y1, centers = g, iter.max = k_iter, nstart = k_nstart,
                          algorithm = k_alg, trace = FALSE)
    pii <- as.numeric(init$size) / nrow(y1)
    for (s in seq_len(g)) {
      idx <- which(init$cluster == s)
      ys <- y1[idx, , drop = FALSE]
      mu[[s]] <- as.numeric(init$centers[s, ])
      if (nrow(ys) >= 2L) {
        vs <- stats::var(ys)
        if (!is.matrix(vs)) vs <- matrix(vs, p, p)
        Sigma[[s]] <- .sym(vs)
        xc <- sweep(ys, 2L, mu[[s]], "-")
        sk <- colSums(xc^3)
        sh_s <- sign(sk)
        sh_s[sh_s == 0] <- 0
        shape[[s]] <- as.numeric(sh_s)
      } else {
        Sigma[[s]] <- global_var
        shape[[s]] <- numeric(p)
      }
      dimnames(Sigma[[s]]) <- NULL
    }
  } else {
    pii <- 1
    mu[[1L]] <- as.numeric(colMeans(y1))
    Sigma[[1L]] <- global_var
    dimnames(Sigma[[1L]]) <- NULL
    sk <- .skewness(y1)
    shape[[1L]] <- as.numeric(3 * sign(sk))
  }

  list(mu = mu, Sigma = Sigma, shape = shape, pii = pii)
}

.sort_components <- function(pii, mu, Sigma, shape = NULL, nu = NULL, family = "SN") {
  g <- length(pii)
  if (g <= 1L) {
    return(list(pii = pii, mu = mu, Sigma = Sigma, shape = shape, nu = nu))
  }
  ord <- order(pii, decreasing = TRUE)
  if (identical(ord, seq_len(g))) {
    return(list(pii = pii, mu = mu, Sigma = Sigma, shape = shape, nu = nu))
  }
  list(
    pii = pii[ord],
    mu = mu[ord],
    Sigma = Sigma[ord],
    shape = if (family == "SN" && !is.null(shape)) shape[ord] else shape,
    nu = if (family == "t" && !is.null(nu)) nu[ord] else nu
  )
}
