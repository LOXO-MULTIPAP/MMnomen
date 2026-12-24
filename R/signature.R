#' Disease signature of each pattern
#'
#' Computes, for every pattern and condition, the prevalence within the
#' pattern, the observed-to-expected ratio (O/E = prevalence in the pattern /
#' prevalence in the reference population), its confidence interval
#' `exp(log(O/E) +/- z / sqrt(n_dk))`, exclusivity (share of people with the
#' condition who belong to the pattern) and a relevance score; and classifies
#' each condition as `core`, `secondary` or not part of the signature.
#'
#' @param counts An `mmn_counts` object.
#' @param dict An `mmn_dictionary`.
#' @param config An `mmn_config`.
#' @param unmapped What to do with conditions missing from the dictionary:
#'   `"error"` (default) or `"drop"` (with a warning).
#'
#' @return A data frame of class `mmn_signature`, one row per pattern and
#'   condition.
#' @examples
#' cnt <- mmn_counts(loxo_counts[loxo_counts$group == "W70-79", ],
#'                   group = "group", method = "method")
#' sig <- mmn_signature(cnt)
#' # core and secondary conditions of one pattern
#' sig[sig$pattern_id == "W70-79|Fuzzy|2" & sig$role != "",
#'     c("label_en", "domain", "prev_k", "oe", "oe_lo", "role")]
#' @export
mmn_signature <- function(counts, dict = mmn_dictionary_loxo(),
                          config = mmn_config(), unmapped = c("error", "drop")) {
  unmapped <- match.arg(unmapped)
  if (!inherits(counts, "mmn_counts")) stop("`counts` must come from mmn_counts().", call. = FALSE)
  x <- as.data.frame(unclass(counts), stringsAsFactors = FALSE)
  miss <- mmn_unmapped(dict, x$condition)
  if (length(miss)) {
    msg <- paste0("Conditions not in the dictionary: ", paste(miss, collapse = ", "))
    if (unmapped == "error") stop(msg, call. = FALSE)
    warning(msg, " (dropped)", call. = FALSE)
    x <- x[!x$condition %in% miss, , drop = FALSE]
  }
  p <- config; z <- .z(config)
  x$share <- x$n_k / x$N
  x$prev_g <- x$n_d / x$N
  x$prev_k <- x$n_dk / x$n_k
  x$oe <- ifelse(x$prev_g > 0, x$prev_k / x$prev_g, NA_real_)
  x$excl <- ifelse(x$n_d > 0, x$n_dk / x$n_d, NA_real_)
  pos <- x$n_dk > 0 & !is.na(x$oe)
  x$oe_lo <- ifelse(pos, exp(log(x$oe) - z / sqrt(pmax(x$n_dk, 1e-12))), 0)
  x$oe_hi <- ifelse(pos, exp(log(x$oe) + z / sqrt(pmax(x$n_dk, 1e-12))), NA_real_)
  x$log2oe <- .clip_log2(x$oe, p$clip)
  x$relevance <- ifelse(pos, p$lambda * log(x$prev_k) + (1 - p$lambda) * log(x$oe), -Inf)
  x$role <- .role(x$oe, x$prev_k, x$oe_lo, p)
  m <- match(x$condition, dict$conditions$condition)
  x$domain <- dict$conditions$domain[m]
  x$label_en <- dict$conditions$label_en[m]
  x$label_es <- dict$conditions$label_es[m]
  structure(x, class = c("mmn_signature", "data.frame"), burden = attr(counts, "burden"))
}

.clip_log2 <- function(oe, clip) {
  v <- log2(pmax(ifelse(is.na(oe), 2^clip[1], oe), 2^clip[1]))
  pmin(pmax(v, clip[1]), clip[2])
}

.role <- function(oe, prev, lo, p) {
  oe[is.na(oe)] <- 0
  ifelse(oe >= p$oe_core & prev >= p$prev_core & lo > 1, "core",
         ifelse(oe >= p$oe_weak & prev >= p$prev_weak & lo > 1, "secondary", ""))
}
