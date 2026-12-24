#' What happens to each class when classes are added
#'
#' Compares two solutions of the same clustering method with different numbers
#' of classes (for instance latent class models with 3 and 4 classes) through
#' the people their classes share, and says for each class of the first
#' solution where its people go and whether its name changes. Use pattern
#' names here, not family names: the classes into which a class splits often
#' fall in the same family, so family names would hide the split.
#'
#' For each class of the solution with fewer classes (`a`), the destinations
#' are the classes of the other solution (`b`) that receive at least
#' `min_share` of its people. The class is
#' * **kept** when its main destination shares at least `same` of the people
#'   of both classes (Jaccard index);
#' * **split** when no destination reaches `same` and two or more receive at
#'   least `min_share` of its people;
#' * **dispersed** otherwise.
#'
#' A kept class whose name is not equivalent to that of its destination is
#' **renamed**: the same people under a different name, a synonymy.
#'
#' @param overlap Data frame with columns `a`, `b`, `n_a`, `n_shared` and
#'   `jaccard`, one row per pair of classes, with `a` in the solution with
#'   fewer classes, as returned by [mmn_overlap()] called with that solution
#'   first. Several comparisons can be stacked; a column `comparison`, if
#'   present, is kept.
#' @param labels Named character vector: name of each class, named by pattern
#'   identifier (e.g. `res$patterns$name_en`). Tracers in brackets are ignored.
#' @param dict An `mmn_dictionary` with `label_terms`, to compare names.
#' @param same Jaccard index from which a destination holds the same people.
#' @param min_share Share of a class's people that a destination must receive
#'   to be listed.
#' @return A data frame of class `mmn_transitions`, one row per class and
#'   destination: `a`, `b`, their names, `n_shared`, `share_of_a`, `jaccard`,
#'   `change` (kept, split or dispersed, for the class `a`) and `name`
#'   (same name, renamed, or empty when the class was not kept).
#' @examples
#' cnt <- mmn_counts(loxo_lca_k$counts, group = "group", method = "method")
#' res <- mmnomen(cnt)
#' lab <- setNames(res$patterns$name_en, res$patterns$pattern_id)
#' ov <- loxo_lca_k$overlap[loxo_lca_k$overlap$comparison != "k3 vs loxo", ]
#' mmn_transitions(ov, lab)
#' @export
mmn_transitions <- function(overlap, labels, dict = mmn_dictionary_loxo(),
                            same = 0.5, min_share = 0.1) {
  .need(overlap, c("a", "b", "n_a", "n_shared", "jaccard"), "overlap")
  if (is.null(names(labels))) stop("`labels` must be named by pattern identifier.", call. = FALSE)
  ov <- as.data.frame(overlap, stringsAsFactors = FALSE)
  ov$share_of_a <- ov$n_shared / ov$n_a
  out <- do.call(rbind, lapply(split(ov, ov$a, drop = TRUE), function(z) {
    z <- z[order(-z$share_of_a), , drop = FALSE]
    main_j <- z$jaccard[which.max(z$share_of_a)]
    dest <- z[z$share_of_a >= min_share, , drop = FALSE]
    if (!nrow(dest)) dest <- z[1, , drop = FALSE]
    dest$change <- if (main_j >= same) "kept" else if (nrow(dest) >= 2) "split" else "dispersed"
    dest
  }))
  out$name_a <- unname(labels[out$a]); out$name_b <- unname(labels[out$b])
  eq <- mmn_label_equivalence(.untrace(out$name_a), .untrace(out$name_b), dict)
  main <- out$change == "kept" & out$jaccard >= same
  out$name <- ifelse(main, ifelse(eq == "equivalent", "same name", "renamed"), "")
  cols <- c(intersect("comparison", names(out)), "a", "name_a", "b", "name_b", "n_shared",
            "share_of_a", "jaccard", "change", "name")
  out <- out[cols]; rownames(out) <- NULL
  structure(out, class = c("mmn_transitions", "data.frame"), same = same, min_share = min_share)
}

#' @export
print.mmn_transitions <- function(x, ...) {
  y <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  y$share_of_a <- paste0(round(100 * y$share_of_a), "%"); y$jaccard <- round(y$jaccard, 2)
  y$name_a <- .untrace(y$name_a); y$name_b <- .untrace(y$name_b)
  print(y, row.names = FALSE, right = FALSE)
  n_ren <- sum(x$name == "renamed")
  cat("\nKept classes renamed (same people, different name):", n_ren, "\n")
  invisible(x)
}

#' Stability of names across resamples
#'
#' Summarises, for each class of a reference solution, how often it reappears
#' in resampled refits of the same model (bootstrap) and how often it
#' reappears with an equivalent name. In each replicate, the class matched to
#' a reference class is the one that shares most people with it; it counts as
#' the same class when their Jaccard index reaches `same`, and as the same
#' class with the same name when, in addition, the two names are equivalent.
#'
#' @param matches Data frame with one row per replicate and reference class:
#'   `replicate`, `pattern_id` (the reference class), `jaccard` (with its best
#'   match in the replicate) and `label` (the name given to that best match by
#'   MMnomen in the replicate).
#' @param labels Named character vector: names of the reference classes, named
#'   by pattern identifier. Tracers in brackets are ignored.
#' @param dict An `mmn_dictionary` with `label_terms`, to compare names.
#' @param same Jaccard index from which the best match is the same class.
#' @return A data frame, one row per reference class: `pattern_id`, `name`,
#'   `replicates`, `median_jaccard`, `pct_matched` (% of replicates in which
#'   the class reappears) and `pct_same_name` (% in which it reappears with an
#'   equivalent name).
#' @examples
#' cnt <- mmn_counts(loxo_lca_k$counts, group = "group", method = "method")
#' res <- mmnomen(cnt)
#' mmn_stability(loxo_lca_k$bootstrap, setNames(res$patterns$name_en, res$patterns$pattern_id))
#' @export
mmn_stability <- function(matches, labels, dict = mmn_dictionary_loxo(), same = 0.5) {
  .need(matches, c("replicate", "pattern_id", "jaccard", "label"), "matches")
  if (is.null(names(labels))) stop("`labels` must be named by pattern identifier.", call. = FALSE)
  m <- as.data.frame(matches, stringsAsFactors = FALSE)
  ref <- .untrace(unname(labels[m$pattern_id]))
  m$matched <- m$jaccard >= same
  m$same_name <- m$matched & mmn_label_equivalence(ref, .untrace(m$label), dict) == "equivalent"
  out <- do.call(rbind, lapply(split(m, m$pattern_id), function(z)
    data.frame(pattern_id = z$pattern_id[1], name = .untrace(unname(labels[z$pattern_id[1]])),
               replicates = length(unique(z$replicate)), median_jaccard = stats::median(z$jaccard),
               pct_matched = 100 * mean(z$matched), pct_same_name = 100 * mean(z$same_name),
               stringsAsFactors = FALSE)))
  rownames(out) <- NULL
  out
}

# Remove the tracers that MMnomen appends in brackets to repeated names
.untrace <- function(x) sub("\\s*\\[[^]]*\\]\\s*$", "", x)

#' Match the classes of resampled refits to a reference solution
#'
#' Prepares the input of [mmn_stability()] from class assignments. For each
#' replicate (a refit of the same model on a bootstrap sample, applied to
#' everyone), the classes are named with MMnomen and each class of the
#' reference solution is matched to the replicate class that shares most
#' people with it. MMnomen does not fit any model: the assignments can come
#' from any method, for instance from the bootstrap refits of
#' `MMLCA::stability_mmlca()` assigned with `MMLCA::assign_mmlca()`.
#'
#' The rows are people, or combinations of conditions with their number of
#' people in `weights`. This step uses individual or combination-level data
#' and is meant to be run where those data are kept; its result is
#' aggregated.
#'
#' @param conditions Matrix or data frame of 0/1 indicators, one row per
#'   person or combination, one column per condition.
#' @param reference Class of each row in the reference solution.
#' @param replicates Matrix or data frame with one column per replicate: the
#'   class of each row in that replicate (`NA` columns are skipped).
#' @param weights Optional number of people represented by each row.
#' @param group,method Group and method of the reference solution, so that
#'   pattern identifiers (`group|method|cluster`) match those of the names
#'   passed to [mmn_stability()].
#' @param dict,config Vocabulary and rules used to name the replicate classes,
#'   as for the reference solution.
#' @return A data frame with one row per replicate and reference class:
#'   `replicate`, `pattern_id`, `jaccard` (with its best match) and `label`
#'   (the MMnomen name of the best match).
#' @examples
#' cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
#' sim <- mmn_simulate(cnt, n = 3000, group = "W70-79", method = "LCA", seed = 1)
#' # two artificial "replicates": the reference, and the reference with 10% of rows reassigned
#' set.seed(2); alt <- sim$cluster; i <- sample(length(alt), 300); alt[i] <- sample(alt[i])
#' m <- mmn_bootstrap_matches(sim$conditions, sim$cluster, cbind(sim$cluster, alt),
#'                            group = "W70-79", method = "LCA")
#' ref <- mmnomen(mmn_counts_from_individual(sim$conditions, sim$cluster, rep("W70-79", 3000),
#'                                           method = "LCA"), families = FALSE)
#' mmn_stability(m, setNames(ref$patterns$name_en, ref$patterns$pattern_id))
#' @export
mmn_bootstrap_matches <- function(conditions, reference, replicates, weights = NULL,
                                  group = "all", method = "method",
                                  dict = mmn_dictionary_loxo(), config = mmn_config()) {
  X <- as.matrix(conditions); R <- as.data.frame(replicates, stringsAsFactors = FALSE)
  if (length(reference) != nrow(X) || nrow(R) != nrow(X))
    stop("`conditions`, `reference` and `replicates` must describe the same rows.", call. = FALSE)
  g <- rep(group, nrow(X))
  pre <- function(m) paste0(group, "|", m, "|")
  out <- lapply(seq_len(ncol(R)), function(b) {
    cl <- R[[b]]
    if (all(is.na(cl))) return(NULL)
    ok <- !is.na(cl)
    cnt <- mmn_counts_from_individual(X[ok, , drop = FALSE], cl[ok], g[ok], method = "replicate",
                                      weights = if (is.null(weights)) NULL else weights[ok])
    nb <- mmnomen(cnt, dict, config, families = FALSE, unmapped = "drop")$patterns
    o <- mmn_overlap(reference, cl, weights, prefix_a = pre(method), prefix_b = pre("replicate"))
    best <- do.call(rbind, lapply(split(o, o$a), function(z) z[which.max(z$jaccard), , drop = FALSE]))
    data.frame(replicate = b, pattern_id = best$a, jaccard = best$jaccard,
               label = .untrace(nb$name_en[match(best$b, nb$pattern_id)]), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}
