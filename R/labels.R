#' Compare your labels with the rule-based names
#'
#' Puts the labels that analysts gave to their patterns (in free text) next to
#' the names that the explicit rules give to the same patterns, and says where
#' and how they differ. It needs no shared people: only the result of
#' [mmnomen()] for the same patterns. Use it to check labels before
#' publishing them, or to see why an audit found synonymy or homonymy.
#'
#' Each label is read into the clinical domains it refers to with the reading
#' rules of the vocabulary ([mmn_read_label()]); the column `label_domains`
#' shows how it was read, so that a reading can be questioned and the rules
#' changed. The comparison with the rule-based name uses
#' [mmn_label_equivalence()]. `issue` flags the most informative difference:
#' * *clinical label on a non-specific pattern*: the label names domains, but
#'   no condition is clearly over-represented in the pattern;
#' * *label says non-specific, but the pattern has a signature*;
#' * *label names no domain* (e.g. only "multisystem");
#' * *label omits the leading domain*: the domain with most weight in the
#'   signature is not in the label;
#' * *label names domains outside the signature*: the label refers to domains
#'   with no over-represented condition in the pattern.
#'
#' @param res Result of [mmnomen()] for the patterns that were labelled.
#' @param labels Named character vector of labels, named by pattern
#'   identifier, or a data frame with columns `pattern_id` and `label`.
#' @param dict The vocabulary used by `res`, with `label_terms`.
#' @return A data frame of class `mmn_label_comparison`, one row per labelled
#'   pattern: `pattern_id`, `label`, `label_domains`, `name` (rule-based, without
#'   tracers), `specificity`, `signature_domains`, `lead_domain`, `equivalence`
#'   and `issue`.
#' @examples
#' res <- mmnomen(mmn_counts(loxo_counts, group = "group", method = "method"))
#' experts <- setNames(loxo_expert_labels$label, loxo_expert_labels$pattern_id)
#' cmp <- mmn_compare_labels(res, experts)
#' cmp
#' table(cmp$issue)
#' @export
mmn_compare_labels <- function(res, labels, dict = res$dict) {
  if (!inherits(res, "mmnomen")) stop("`res` must be the result of mmnomen().", call. = FALSE)
  if (is.null(dict)) dict <- mmn_dictionary_loxo()
  if (is.data.frame(labels)) {
    .need(labels, c("pattern_id", "label"), "labels")
    labels <- stats::setNames(as.character(labels$label), labels$pattern_id)
  }
  if (is.null(names(labels))) stop("`labels` must be named by pattern identifier.", call. = FALSE)
  p <- res$patterns
  ids <- intersect(names(labels), p$pattern_id)
  if (!length(ids)) stop("No label matches a pattern identifier of `res`.", call. = FALSE)
  miss <- setdiff(names(labels), p$pattern_id)
  if (length(miss)) warning(length(miss), " label(s) do not match any pattern and were ignored.", call. = FALSE)
  p <- p[match(ids, p$pattern_id), ]
  lab <- unname(labels[ids])
  rd <- mmn_read_label(lab, dict)
  sig <- as.data.frame(unclass(res$signature), stringsAsFactors = FALSE)
  sig <- sig[sig$role %in% c("core", "secondary"), ]
  sig_dom <- lapply(ids, function(i) unique(sig$domain[sig$pattern_id == i]))
  name <- .untrace(p$name_en)
  eq <- mmn_label_equivalence(lab, name, dict)
  issue <- vapply(seq_along(ids), function(i) {
    d <- as.vector(rd[[i]]); ns <- isTRUE(attr(rd[[i]], "nonspecific"))
    if (p$specificity[i] == "non-specific" && length(d) && !ns) return("clinical label on a non-specific pattern")
    if (ns && p$specificity[i] != "non-specific") return("label says non-specific, but the pattern has a signature")
    if (!length(d) && !ns) return("label names no domain")
    if (p$specificity[i] == "non-specific") return("")
    if (!is.na(p$lead_domain[i]) && !(p$lead_domain[i] %in% d)) return("label omits the leading domain")
    if (length(setdiff(d, sig_dom[[i]]))) return("label names domains outside the signature")
    ""
  }, character(1))
  out <- data.frame(pattern_id = ids, label = lab,
                    label_domains = vapply(rd, function(x) paste(as.vector(x), collapse = " + "), ""),
                    name = name, specificity = p$specificity,
                    signature_domains = vapply(sig_dom, paste, "", collapse = " + "),
                    lead_domain = p$lead_domain, equivalence = eq, issue = issue,
                    stringsAsFactors = FALSE)
  structure(out, class = c("mmn_label_comparison", "data.frame"))
}

#' @export
print.mmn_label_comparison <- function(x, ...) {
  y <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  print(y[c("pattern_id", "label", "label_domains", "name", "equivalence", "issue")], row.names = FALSE, right = FALSE)
  cat("\nLabels equivalent to the rule-based name:", sum(x$equivalence == "equivalent"), "of", nrow(x), "\n")
  tb <- table(x$issue[nzchar(x$issue)])
  if (length(tb)) { cat("Differences:\n"); for (k in names(tb)) cat("  ", k, ": ", tb[[k]], "\n", sep = "") }
  invisible(x)
}

#' Agreement between analysts who labelled the same patterns
#'
#' When several analysts label the same patterns independently, compares their
#' labels pattern by pattern. Two labels agree when they are equivalent, that
#' is, when they refer to largely the same clinical domains
#' ([mmn_label_equivalence()]); wording and language do not matter.
#'
#' @param labels Data frame with columns `pattern_id`, `rater` and `label`,
#'   one row per pattern and analyst.
#' @param dict An `mmn_dictionary` with `label_terms`.
#' @return A list of class `mmn_rater_agreement` with `pairs` (one row per
#'   pattern and pair of analysts, with the equivalence of their labels),
#'   `by_pattern` (number of analysts, share of equivalent pairs and whether
#'   all labels are equivalent) and `by_rater_pair` (counts of each result for
#'   each pair of analysts).
#' @examples
#' toy <- data.frame(
#'   pattern_id = rep(c("W70-79|LCA|1", "W70-79|LCA|2", "W70-79|LCA|3"), each = 3),
#'   rater = rep(c("A", "B", "C"), 3),
#'   label = c("Cardiometabolic", "Cardiovascular and diabetes", "Cardiometabólico",
#'             "Respiratory", "COPD and asthma", "Multisystem",
#'             "Mental health", "Neuropsychiatric", "Musculoskeletal"))
#' mmn_rater_agreement(toy)
#' @export
mmn_rater_agreement <- function(labels, dict = mmn_dictionary_loxo()) {
  .need(labels, c("pattern_id", "rater", "label"), "labels")
  L <- as.data.frame(labels, stringsAsFactors = FALSE)
  L$rater <- as.character(L$rater)
  pairs <- do.call(rbind, lapply(split(L, L$pattern_id), function(z) {
    if (nrow(z) < 2) return(NULL)
    cb <- utils::combn(nrow(z), 2)
    data.frame(pattern_id = z$pattern_id[1], rater_a = z$rater[cb[1, ]], rater_b = z$rater[cb[2, ]],
               label_a = z$label[cb[1, ]], label_b = z$label[cb[2, ]], stringsAsFactors = FALSE)
  }))
  if (is.null(pairs)) stop("Each pattern needs labels from at least two analysts.", call. = FALSE)
  pairs$equivalence <- mmn_label_equivalence(pairs$label_a, pairs$label_b, dict)
  rownames(pairs) <- NULL
  by_pattern <- do.call(rbind, lapply(split(pairs, pairs$pattern_id), function(z)
    data.frame(pattern_id = z$pattern_id[1], raters = length(unique(c(z$rater_a, z$rater_b))),
               pct_equivalent_pairs = 100 * mean(z$equivalence == "equivalent"),
               all_equivalent = all(z$equivalence == "equivalent"), stringsAsFactors = FALSE)))
  rownames(by_pattern) <- NULL
  pairs$rater_pair <- paste(pmin(pairs$rater_a, pairs$rater_b), pmax(pairs$rater_a, pairs$rater_b), sep = " vs ")
  tab <- table(pairs$rater_pair, factor(pairs$equivalence, c("equivalent", "partial", "uninformative", "different")))
  by_rater_pair <- data.frame(rater_pair = rownames(tab), patterns = as.vector(rowSums(tab)),
                              equivalent = tab[, "equivalent"], partial = tab[, "partial"],
                              uninformative = tab[, "uninformative"], different = tab[, "different"],
                              row.names = NULL, stringsAsFactors = FALSE)
  pairs$rater_pair <- NULL
  structure(list(pairs = pairs, by_pattern = by_pattern, by_rater_pair = by_rater_pair),
            class = "mmn_rater_agreement")
}

#' @export
print.mmn_rater_agreement <- function(x, ...) {
  bp <- x$by_pattern
  cat("Patterns labelled by two or more analysts:", nrow(bp), "\n")
  cat("All labels equivalent:", sum(bp$all_equivalent), sprintf("(%.0f%%)", 100 * mean(bp$all_equivalent)), "\n")
  cat("Equivalent pairs of labels:", sum(x$pairs$equivalence == "equivalent"), "of", nrow(x$pairs), "\n\n")
  print(x$by_rater_pair, row.names = FALSE)
  invisible(x)
}
