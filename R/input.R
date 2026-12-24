#' Aggregated counts: the input of MMnomen
#'
#' MMnomen works on four counts per pattern and condition, so it can name
#' patterns without access to individual data (for instance, patterns
#' published elsewhere). Use [mmn_counts_from_individual()] when individual
#' data are available.
#'
#' @param x Data frame, one row per pattern and condition.
#' @param cluster,condition,N,n_k,n_d,n_dk Column names in `x`: pattern
#'   (cluster) identifier, condition, size of the reference population, size
#'   of the pattern, people with the condition in the reference population,
#'   and people with the condition in the pattern.
#' @param group,method Optional column names identifying the reference
#'   population (e.g. a sex-age stratum) and the clustering method. A pattern is
#'   identified by `group | method | cluster`.
#'
#' @return An object of class `mmn_counts` (a data frame with standard
#'   column names and a `pattern_id` column).
#' @examples
#' x <- data.frame(cluster = rep(1:2, each = 2), condition = rep(c("A", "B"), 2),
#'                 N = 100, n_k = rep(c(40, 60), each = 2),
#'                 n_d = rep(c(30, 20), 2), n_dk = c(25, 5, 5, 15))
#' mmn_counts(x)
#' @export
mmn_counts <- function(x, cluster = "cluster", condition = "condition",
                       N = "N", n_k = "n_k", n_d = "n_d", n_dk = "n_dk",
                       group = NULL, method = NULL) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  .need(x, c(cluster, condition, N, n_k, n_d, n_dk), "x")
  out <- data.frame(
    group = if (is.null(group)) "all" else as.character(x[[group]]),
    method = if (is.null(method)) "method" else as.character(x[[method]]),
    cluster = as.character(x[[cluster]]),
    condition = as.character(x[[condition]]),
    N = as.numeric(x[[N]]), n_k = as.numeric(x[[n_k]]),
    n_d = as.numeric(x[[n_d]]), n_dk = as.numeric(x[[n_dk]]),
    stringsAsFactors = FALSE)
  .validate_counts(out)
}

.validate_counts <- function(out) {
  out$pattern_id <- paste(out$group, out$method, out$cluster, sep = "|")
  tol <- 1e-8
  if (any(out$n_dk > out$n_k + tol | out$n_dk > out$n_d + tol))
    stop("n_dk cannot exceed n_k or n_d.", call. = FALSE)
  if (any(out$n_k > out$N + tol | out$n_d > out$N + tol))
    stop("n_k and n_d cannot exceed N.", call. = FALSE)
  if (any(out$n_k <= 0)) stop("Every pattern needs n_k > 0.", call. = FALSE)
  if (anyDuplicated(out[c("pattern_id", "condition")]))
    stop("Duplicated pattern-condition rows.", call. = FALSE)
  chk <- function(v, by) any(tapply(v, by, function(z) diff(range(z)) > tol))
  if (chk(out$n_k, out$pattern_id)) stop("n_k must be constant within a pattern.", call. = FALSE)
  if (chk(out$N, out$group)) stop("N must be constant within a group.", call. = FALSE)
  if (chk(out$n_d, paste(out$group, out$condition)))
    stop("n_d must be constant within a group and condition.", call. = FALSE)
  structure(out, class = c("mmn_counts", "data.frame"))
}

#' Counts from individual data
#'
#' @param conditions Matrix or data frame of 0/1 indicators, one row per
#'   person and one column per condition (column names are condition names).
#' @param cluster Either a vector with the pattern of each person (hard
#'   assignment), or a matrix of membership probabilities with one column per
#'   pattern (e.g. fuzzy c-means memberships or latent class posterior
#'   probabilities). With probabilities, counts are expected counts.
#' @param group Optional vector with the reference population of each person
#'   (e.g. sex-age stratum). Patterns are named relative to their group.
#' @param method Label of the clustering method.
#' @param weights Optional number of people represented by each row, for
#'   aggregated input such as one row per combination of conditions with its
#'   frequency. Default: one person per row.
#'
#' @return An `mmn_counts` object.
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(300 * 4, 1, 0.3), 300, dimnames = list(NULL, LETTERS[1:4]))
#' cl <- sample(1:3, 300, replace = TRUE)
#' head(mmn_counts_from_individual(X, cl))
#' @export
mmn_counts_from_individual <- function(conditions, cluster, group = NULL,
                                       method = "method", weights = NULL) {
  X <- as.matrix(conditions)
  if (is.null(colnames(X))) stop("`conditions` needs column names.", call. = FALSE)
  storage.mode(X) <- "double"
  if (any(!X %in% c(0, 1, NA))) stop("`conditions` must contain 0/1 indicators.", call. = FALSE)
  X[is.na(X)] <- 0
  if (is.matrix(cluster) || is.data.frame(cluster)) {
    P <- as.matrix(cluster)
    if (nrow(P) != nrow(X)) stop("`cluster` and `conditions` differ in rows.", call. = FALSE)
    if (is.null(colnames(P))) colnames(P) <- seq_len(ncol(P))
    if (any(abs(rowSums(P) - 1) > 1e-6)) stop("Membership probabilities must sum to 1 by row.", call. = FALSE)
  } else {
    if (length(cluster) != nrow(X)) stop("`cluster` and `conditions` differ in length.", call. = FALSE)
    f <- factor(cluster)
    P <- matrix(0, nrow(X), nlevels(f), dimnames = list(NULL, levels(f)))
    P[cbind(seq_len(nrow(X)), as.integer(f))] <- 1
  }
  w <- if (is.null(weights)) rep(1, nrow(X)) else as.numeric(weights)
  if (length(w) != nrow(X) || anyNA(w) || any(w < 0))
    stop("`weights` must be one non-negative number per row.", call. = FALSE)
  g <- if (is.null(group)) rep("all", nrow(X)) else as.character(group)
  res <- lapply(split(seq_len(nrow(X)), g), function(i) {
    Xi <- X[i, , drop = FALSE]; Pi <- P[i, , drop = FALSE] * w[i]
    keep <- colSums(Pi) > 0
    Pi <- Pi[, keep, drop = FALSE]
    ndk <- crossprod(Pi, Xi)
    data.frame(group = g[i[1]], method = method,
               cluster = rep(colnames(Pi), times = ncol(Xi)),
               condition = rep(colnames(Xi), each = ncol(Pi)),
               N = sum(w[i]),
               n_k = rep(colSums(Pi), times = ncol(Xi)),
               n_d = rep(colSums(Xi * w[i]), each = ncol(Pi)),
               n_dk = as.vector(ndk), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, res); rownames(out) <- NULL
  .validate_counts(out)
}

#' Combine counts from several methods or groups
#' @param ... `mmn_counts` objects.
#' @return An `mmn_counts` object.
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(200 * 3, 1, 0.3), 200, dimnames = list(NULL, c("DIABETES", "OBESITY", "ASTHMA")))
#' a <- mmn_counts_from_individual(X, sample(1:2, 200, TRUE), method = "kmeans")
#' b <- mmn_counts_from_individual(X, sample(1:3, 200, TRUE), method = "lca")
#' table(mmn_bind_counts(a, b)$method)
#' @export
mmn_bind_counts <- function(...) {
  l <- list(...)
  out <- do.call(rbind, lapply(l, function(z) as.data.frame(unclass(z))))
  .validate_counts(out[setdiff(names(out), "pattern_id")])
}

#' Counts from a published signature table
#'
#' Rebuilds the input of MMnomen from the tables that usually accompany a
#' published set of patterns: the prevalence of each signature condition in
#' the pattern and in its reference population, and the size of each pattern.
#' This allows patterns published elsewhere to be named and grouped with the
#' same rules.
#'
#' Conditions not listed for a pattern, but listed for other patterns of the
#' same group, are assumed to be neither over- nor under-represented in it
#' (O/E = 1). Names of patterns depend only on signature conditions and are
#' recovered well; family names average over member patterns and are less
#' exact, because sub-threshold elevations are lost. The burden qualifier
#' needs the mean number of conditions, which a signature table does not
#' contain: give it in `burden` when it is published.
#'
#' @param signature Data frame, one row per pattern and listed condition.
#' @param patterns Data frame, one row per pattern (including patterns with
#'   no listed condition), with its size.
#' @param cluster,condition,prev_k,prev_g Column names in `signature`:
#'   pattern, condition, prevalence in the pattern and prevalence in the
#'   reference population.
#' @param n_k Column name in `patterns` with the number of people.
#' @param group,method Optional column names, present in both tables.
#' @param burden Optional column name in `patterns` with the relative burden
#'   (mean number of conditions in the pattern divided by that of its group).
#' @param percent Are prevalences given as percentages (default) or
#'   proportions?
#' @param N Optional size of each reference population: a named vector by
#'   `group|method`. By default, the sum of the pattern sizes of each group
#'   and method (patterns that partition the population).
#'
#' @return An `mmn_counts` object; a published burden travels with it.
#' @examples
#' sig <- data.frame(cluster = c(1, 1, 2), condition = c("DIABETES", "OBESITY", "ASTHMA"),
#'                   prev_k = c(60, 30, 25), prev_g = c(25, 15, 8))
#' pat <- data.frame(cluster = 1:3, n_k = c(2000, 1500, 6500), burden = c(1.6, 1.1, 0.7))
#' cnt <- mmn_counts_from_signature(sig, pat, burden = "burden")
#' mmn_name(mmn_signature(cnt))
#' @export
mmn_counts_from_signature <- function(signature, patterns, cluster = "cluster", condition = "condition",
                                      prev_k = "prev_k", prev_g = "prev_g", n_k = "n_k",
                                      group = NULL, method = NULL, burden = NULL,
                                      percent = TRUE, N = NULL) {
  s <- as.data.frame(signature, stringsAsFactors = FALSE)
  p <- as.data.frame(patterns, stringsAsFactors = FALSE)
  .need(s, c(cluster, condition, prev_k, prev_g, group, method), "signature")
  .need(p, c(cluster, n_k, group, method, burden), "patterns")
  col <- function(d, v, def) if (is.null(v)) rep(def, nrow(d)) else as.character(d[[v]])
  s$.g <- col(s, group, "all"); s$.m <- col(s, method, "method"); s$.c <- as.character(s[[cluster]])
  p$.g <- col(p, group, "all"); p$.m <- col(p, method, "method"); p$.c <- as.character(p[[cluster]])
  sc <- if (percent) 100 else 1
  s$.pk <- as.numeric(s[[prev_k]]) / sc; s$.pg <- as.numeric(s[[prev_g]]) / sc
  p$.nk <- as.numeric(gsub(",", "", p[[n_k]]))
  if (anyNA(p$.nk)) stop("Missing or non-numeric pattern sizes in `patterns`.", call. = FALSE)
  gm <- paste(p$.g, p$.m, sep = "|")
  NN <- if (is.null(N)) tapply(p$.nk, gm, sum) else N
  miss <- setdiff(unique(gm), names(NN))
  if (length(miss)) stop("No N for: ", paste(miss, collapse = ", "), call. = FALSE)
  out <- lapply(seq_len(nrow(p)), function(i) {
    ss <- s[s$.g == p$.g[i], , drop = FALSE]
    cg <- ss[!duplicated(ss[[condition]]), c(condition, ".pg")]
    if (!nrow(cg)) stop("No listed condition for group ", p$.g[i], call. = FALSE)
    own <- ss[ss$.m == p$.m[i] & ss$.c == p$.c[i], , drop = FALSE]
    pk <- ifelse(cg[[condition]] %in% own[[condition]], own$.pk[match(cg[[condition]], own[[condition]])], cg$.pg)
    Ng <- unname(NN[gm[i]])
    data.frame(group = p$.g[i], method = p$.m[i], cluster = p$.c[i], condition = cg[[condition]],
               N = Ng, n_k = p$.nk[i], n_d = round(cg$.pg * Ng), n_dk = round(pk * p$.nk[i]),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  out$n_dk <- pmin(out$n_dk, out$n_d, out$n_k)
  res <- .validate_counts(out)
  if (!is.null(burden)) {
    attr(res, "burden") <- stats::setNames(as.numeric(p[[burden]]), paste(p$.g, p$.m, p$.c, sep = "|"))
  }
  res
}
