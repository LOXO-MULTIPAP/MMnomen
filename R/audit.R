#' Read a free-text label into clinical domains
#'
#' Maps a label written by someone else (e.g. an expert label such as
#' `"Cardiometabolic and neuropsychiatric pattern"`) to the domains of a
#' dictionary, using its `label_terms` rules. Matching is case-insensitive,
#' and each rule is applied in order and consumes the text it matches, so
#' that "cardiometabolic" is read as MET + CV and not also as CV.
#'
#' @param label Character vector of labels.
#' @param dict An `mmn_dictionary` with `label_terms`.
#' @return A list with one element per label: a character vector of domain
#'   codes in order of appearance, with attributes `nonspecific` and
#'   `multisystem` (logical).
#' @examples
#' mmn_read_label(c("Cardiometabolic pattern", "Multisist\u00e9mico (c1)",
#'                  "Neuropsiatric and risck factor pattern"))
#' @export
mmn_read_label <- function(label, dict = mmn_dictionary_loxo()) {
  lt <- dict$label_terms
  if (is.null(lt)) stop("The dictionary has no `label_terms`.", call. = FALSE)
  lapply(label, function(l) {
    if (is.na(l) || !nzchar(l)) {
      return(structure(character(0), nonspecific = FALSE, multisystem = FALSE))
    }
    x <- tolower(l); pos <- integer(0); sys <- character(0)
    for (i in seq_len(nrow(lt))) {
      m <- regexpr(lt$pattern[i], x, perl = TRUE)
      if (m > 0) {
        s <- strsplit(lt$systems[i], ";", fixed = TRUE)[[1]]
        pos <- c(pos, rep(as.integer(m), length(s))); sys <- c(sys, s)
        mm <- gregexpr(lt$pattern[i], x, perl = TRUE)[[1]]
        for (j in seq_along(mm)) {
          substr(x, mm[j], mm[j] + attr(mm, "match.length")[j] - 1) <-
            strrep(" ", attr(mm, "match.length")[j])
        }
      }
    }
    sys <- unique(sys[order(pos)])
    structure(setdiff(sys, c("LOWSPEC", "MULTI")),
              nonspecific = .is_nonspecific(l),
              lowspec = "LOWSPEC" %in% sys && !.is_nonspecific(l),
              multisystem = "MULTI" %in% sys)
  })
}

.is_nonspecific <- function(z) grepl("non.?specific|no espec|inespec", tolower(z))

#' Are two labels equivalent?
#'
#' Two labels are compared by the domains they refer to, not by their
#' wording, so that language, word order and spelling do not matter.
#'
#' * Non-specific labels are equivalent only to other non-specific labels;
#'   against a label marked as of low specificity the pair is `"partial"`
#'   (both say the signal is weak), against any other label `"different"`.
#' * If one label names no domain (e.g. only "Multisystem"), the pair is
#'   `"uninformative"`.
#' * Otherwise the Jaccard index of the two domain sets decides:
#'   at least `min_jaccard` is `"equivalent"`; above 0, `"partial"`;
#'   0, `"different"`.
#'
#' @param a,b Character vectors of labels (recycled).
#' @param dict An `mmn_dictionary` with `label_terms`.
#' @param min_jaccard Threshold for equivalence.
#' @param same_lead If `TRUE`, equivalence also requires both labels to start
#'   with the same domain (a stricter, order-sensitive rule).
#' @return Character vector: `"equivalent"`, `"partial"`, `"uninformative"`
#'   or `"different"`.
#' @examples
#' mmn_label_equivalence("Cardiomteabolic pattern", "Metabolic cardiovascular")
#' @export
mmn_label_equivalence <- function(a, b, dict = mmn_dictionary_loxo(),
                                  min_jaccard = 0.5, same_lead = FALSE) {
  n <- max(length(a), length(b)); a <- rep_len(a, n); b <- rep_len(b, n)
  ra <- mmn_read_label(a, dict); rb <- mmn_read_label(b, dict)
  vapply(seq_len(n), function(i) {
    na <- attr(ra[[i]], "nonspecific"); nb <- attr(rb[[i]], "nonspecific")
    if (na && nb) return("equivalent")
    # non-specific vs low specificity: both say the signal is weak
    if (na || nb) return(if (isTRUE(attr(ra[[i]], "lowspec")) || isTRUE(attr(rb[[i]], "lowspec"))) "partial" else "different")
    x <- as.vector(ra[[i]]); y <- as.vector(rb[[i]])
    if (!length(x) || !length(y)) return("uninformative")
    j <- length(intersect(x, y)) / length(union(x, y))
    lead_ok <- !same_lead || x[1] == y[1]
    if (lead_ok && j >= min_jaccard) "equivalent" else if (j > 0) "partial" else "different"
  }, character(1))
}

#' Overlap of individuals between patterns
#'
#' Jaccard index of the sets of people assigned to each pair of patterns from
#' two clusterings of the same individuals: shared / (in either). Works with
#' one row per person, or with aggregated rows (e.g. one row per combination
#' of conditions) and their number of people in `weights`.
#'
#' @param a,b Vectors with the pattern of each person (or row) in each
#'   clustering, same rows and order. `NA` means not assigned.
#' @param weights Optional number of people in each row (default 1).
#' @param prefix_a,prefix_b Optional prefixes so pattern identifiers match
#'   those of [mmn_counts()] (e.g. `"W70-79|Kmeans|"`).
#' @return Data frame with columns `a`, `b`, `n_a`, `n_b`, `n_shared`,
#'   `jaccard`.
#' @examples
#' mmn_overlap(c(1, 1, 2, 2), c("x", "x", "x", "y"))
#' # aggregated: three combinations of conditions with their number of people
#' mmn_overlap(c(1, 1, 2), c("x", "y", "y"), weights = c(50, 10, 40))
#' @export
mmn_overlap <- function(a, b, weights = NULL, prefix_a = "", prefix_b = "") {
  if (length(a) != length(b)) stop("`a` and `b` must describe the same rows.", call. = FALSE)
  w <- if (is.null(weights)) rep(1, length(a)) else as.numeric(weights)
  if (length(w) != length(a)) stop("`weights` must have one value per row.", call. = FALSE)
  ok <- !is.na(a) & !is.na(b) & !is.na(w)
  tab <- stats::xtabs(w[ok] ~ as.character(a[ok]) + as.character(b[ok]))
  na <- rowSums(tab); nb <- colSums(tab)
  g <- expand.grid(i = seq_along(na), j = seq_along(nb))
  sh <- as.vector(tab[cbind(g$i, g$j)])
  data.frame(a = paste0(prefix_a, names(na)[g$i]), b = paste0(prefix_b, names(nb)[g$j]),
             n_a = as.vector(na[g$i]), n_b = as.vector(nb[g$j]), n_shared = sh,
             jaccard = sh / (as.vector(na[g$i]) + as.vector(nb[g$j]) - sh),
             stringsAsFactors = FALSE)
}

#' Overlap between methods from a crosswalk
#'
#' Computes [mmn_overlap()] for every pair of methods, within each group, from
#' a crosswalk table: one row per person, or per combination of conditions
#' with its number of people, and one column per clustering method with the
#' pattern assigned to that row. A crosswalk by combination lets several
#' centres share person-level overlap without sharing individual data.
#'
#' @param crosswalk Data frame.
#' @param methods Names of the columns holding each method's pattern. Their
#'   names are used as method labels; name the vector to relabel
#'   (e.g. `c(Kmeans = "K_means")`).
#' @param n Name of the column with the number of people per row, or `NULL`
#'   for one person per row.
#' @param group Name of the column with the group (e.g. stratum), or a single
#'   group label for the whole table.
#' @return Data frame as in [mmn_overlap()], with pattern identifiers
#'   `group|method|cluster` as in [mmn_counts()], plus `group`, `method_a`
#'   and `method_b`.
#' @examples
#' cw <- data.frame(n = c(120, 80, 60, 40), Kmeans = c(1, 2, 1, 2), LCA = c(1, 2, 2, 2))
#' mmn_overlap_crosswalk(cw, methods = c("Kmeans", "LCA"), n = "n", group = "W60-69")
#' @export
mmn_overlap_crosswalk <- function(crosswalk, methods, n = NULL, group = "all") {
  cw <- as.data.frame(crosswalk, stringsAsFactors = FALSE)
  .need(cw, c(unname(methods), n), "crosswalk")
  lab <- if (is.null(names(methods))) methods else ifelse(names(methods) == "", methods, names(methods))
  g <- if (length(group) == 1 && group %in% names(cw)) as.character(cw[[group]]) else rep(group, nrow(cw))
  w <- if (is.null(n)) NULL else cw[[n]]
  pr <- utils::combn(seq_along(methods), 2, simplify = FALSE)
  out <- lapply(split(seq_len(nrow(cw)), g), function(i) {
    gg <- g[i[1]]
    do.call(rbind, lapply(pr, function(k) {
      o <- mmn_overlap(cw[[methods[k[1]]]][i], cw[[methods[k[2]]]][i],
                       weights = if (is.null(w)) NULL else w[i],
                       prefix_a = paste0(gg, "|", lab[k[1]], "|"),
                       prefix_b = paste0(gg, "|", lab[k[2]], "|"))
      cbind(group = gg, method_a = lab[k[1]], method_b = lab[k[2]], o, stringsAsFactors = FALSE)
    }))
  })
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}

#' Audit names for synonymy and homonymy
#'
#' Uses the individuals that patterns share as an external reference to
#' judge any set of names (expert labels, MMnomen names, or both):
#' * pairs sharing most of their people (`jaccard >= same`) should carry
#'   equivalent names; when they do not, the pair is a **synonymy**;
#' * pairs sharing almost no one (`jaccard < distinct`) should carry
#'   different names; when they do not, the pair is a **homonymy**;
#' * pairs in between are not judged.
#'
#' Tracers that MMnomen appends in brackets to repeated names (e.g.
#' `"Cardiometabolic [HF, AF]"`) are ignored when labels are compared: they
#' tell two patterns apart, they do not name domains.
#'
#' @param overlap Data frame with columns `a`, `b` and `jaccard`, e.g. from
#'   [mmn_overlap()].
#' @param labels Named character vector: label of each pattern, named by
#'   pattern identifier. Several naming systems can be audited by calling the
#'   function once per system.
#' @param dict An `mmn_dictionary` with `label_terms`.
#' @param same,distinct Jaccard thresholds.
#' @param ... Passed to [mmn_label_equivalence()].
#' @return A data frame of class `mmn_audit`, one row per pair, with the zone,
#'   the equivalence of the two labels and the resulting flag.
#' @examples
#' labels <- setNames(loxo_expert_labels$label, loxo_expert_labels$pattern_id)
#' au <- mmn_audit(loxo_overlap, labels)
#' summary(au)
#' head(au[au$flag == "homonymy", c("label_a", "label_b", "jaccard")])
#' @export
mmn_audit <- function(overlap, labels, dict = mmn_dictionary_loxo(),
                      same = 0.5, distinct = 0.1, ...) {
  .need(overlap, c("a", "b", "jaccard"), "overlap")
  if (is.null(names(labels))) stop("`labels` must be named by pattern identifier.", call. = FALSE)
  ov <- overlap[overlap$a %in% names(labels) & overlap$b %in% names(labels), , drop = FALSE]
  if (!nrow(ov)) stop("No pair in `overlap` has labels for both patterns.", call. = FALSE)
  ov$label_a <- unname(labels[ov$a]); ov$label_b <- unname(labels[ov$b])
  ov$zone <- ifelse(ov$jaccard >= same, "same people",
                    ifelse(ov$jaccard < distinct, "distinct people", "intermediate"))
  untrace <- function(x) sub("\\s*\\[[^]]*\\]\\s*$", "", x)
  ov$equivalence <- mmn_label_equivalence(untrace(ov$label_a), untrace(ov$label_b), dict, ...)
  ov$flag <- ifelse(ov$zone == "same people" & ov$equivalence != "equivalent", "synonymy",
                    ifelse(ov$zone == "distinct people" & ov$equivalence == "equivalent",
                           "homonymy", ""))
  rownames(ov) <- NULL
  structure(ov, class = c("mmn_audit", "data.frame"), same = same, distinct = distinct)
}

#' @export
summary.mmn_audit <- function(object, ...) {
  tab <- table(zone = factor(object$zone, c("same people", "intermediate", "distinct people")),
               equivalence = factor(object$equivalence,
                                    c("equivalent", "partial", "uninformative", "different")))
  structure(list(table = tab, synonymy = sum(object$flag == "synonymy"),
                 homonymy = sum(object$flag == "homonymy")), class = "summary.mmn_audit")
}

#' @export
print.summary.mmn_audit <- function(x, ...) {
  print(x$table)
  cat(sprintf("\nSynonymy (same people, non-equivalent names): %d\n", x$synonymy))
  cat(sprintf("Homonymy (distinct people, equivalent names): %d\n", x$homonymy))
  invisible(x)
}

#' @export
print.mmn_audit <- function(x, ...) {
  if (!all(c("zone", "equivalence", "flag") %in% names(x))) {
    print(structure(x, class = "data.frame"), ...)
    return(invisible(x))
  }
  cat(sprintf("<mmn_audit> %d pairs\n", nrow(x)))
  print(summary(x))
  invisible(x)
}
