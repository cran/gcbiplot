# Loads the thesis reference functions into an environment with the globals they expect
reference_env <- function(K) {
  env <- new.env()
  env$K <- K
  env$z_vars <- paste0("z", seq_len(K))
  env$nivel <- 0.95
  sys.source(test_path("reference_funciones.R"), envir = env)
  env
}

sim_two_level <- function(n = c(15, 10, 8, 6), K = 3, mu = NULL, T = diag(0.1, K),
                          se = c(0.05, 0.3), miss = 0, seed = 1, err_scale = 1) {
  set.seed(seed)
  G <- length(n); grp <- factor(rep(LETTERS[seq_len(G)], n)); N <- sum(n)
  if (is.null(mu)) mu <- matrix(0, G, K)
  B <- matrix(0, N, K); V <- array(0, c(N, K, K))
  Lt <- t(chol(T))
  for (i in seq_len(N)) {
    s <- stats::runif(K, se[1], se[2]) * err_scale
    R <- diag(K); R[R == 0] <- 0.2
    Vi <- diag(s) %*% R %*% diag(s)
    V[i, , ] <- Vi
    B[i, ] <- mu[as.integer(grp[i]), ] + Lt %*% stats::rnorm(K) + t(chol(Vi)) %*% stats::rnorm(K)
  }
  if (miss > 0) { m <- matrix(stats::runif(N * K) < miss, N, K); m[, 1] <- FALSE; B[m] <- NA }
  colnames(B) <- paste0("z", seq_len(K))
  gcb_data(B, V, grp)
}
