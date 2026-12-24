#' Simulate individuals from aggregated counts
#'
#' Draws a cohort whose patterns have the sizes and condition prevalences of
#' `counts`, assuming conditions are independent within each pattern. Meant
#' for teaching and testing [mmn_counts_from_individual()]; the simulated
#' people are not real and the correlations between conditions are not kept.
#'
#' @param counts An `mmn_counts` object (one method and one group are used).
#' @param n Number of people to simulate.
#' @param group,method Group and method to simulate; by default the first.
#' @param seed Optional random seed.
#' @return A list with `conditions` (0/1 matrix) and `cluster` (vector).
#' @examples
#' cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
#' sim <- mmn_simulate(cnt, n = 2000, group = "W70-79", method = "LCA", seed = 1)
#' table(sim$cluster)
#' @export
mmn_simulate <- function(counts, n = 5000, group = NULL, method = NULL, seed = NULL) {
  x <- as.data.frame(unclass(counts), stringsAsFactors = FALSE)
  if (is.null(group)) group <- x$group[1]
  if (is.null(method)) method <- x$method[x$group == group][1]
  x <- x[x$group == group & x$method == method, , drop = FALSE]
  if (!nrow(x)) stop("No rows for that group and method.", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  cl <- unique(x$cluster); cond <- sort(unique(x$condition))
  size <- tapply(x$n_k, x$cluster, `[`, 1)[cl]
  k <- sample(cl, n, replace = TRUE, prob = size / sum(size))
  P <- matrix(0, length(cl), length(cond), dimnames = list(cl, cond))
  P[cbind(match(x$cluster, cl), match(x$condition, cond))] <- x$n_dk / x$n_k
  X <- matrix(stats::rbinom(n * length(cond), 1, P[k, , drop = FALSE]), n, length(cond),
              dimnames = list(NULL, cond))
  list(conditions = X, cluster = k)
}
