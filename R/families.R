#' Similarity between pattern signatures
#'
#' Each pattern is represented by the clipped log2(O/E) of its signature
#' conditions (0 for conditions outside the signature), and patterns are
#' compared with the cosine. Two patterns are similar when the same
#' conditions define them, whatever the method that produced them; the
#' cosine ignores intensity, which depends on the method (hard partitions give
#' larger O/E than probabilistic ones).
#'
#' @param sig An `mmn_signature`.
#' @return A symmetric matrix of cosine similarities between patterns.
#' @examples
#' cnt <- mmn_counts(loxo_counts[loxo_counts$group == "W70-79", ],
#'                   group = "group", method = "method")
#' round(mmn_similarity(mmn_signature(cnt))[1:4, 1:4], 2)
#' @export
mmn_similarity <- function(sig) {
  M <- .profile_matrix(sig)
  .cosine(M)
}

.profile_matrix <- function(sig) {
  s <- as.data.frame(unclass(sig), stringsAsFactors = FALSE)
  ids <- unique(s$pattern_id); cond <- sort(unique(s$condition))
  M <- matrix(0, length(ids), length(cond), dimnames = list(ids, cond))
  v <- ifelse(s$role != "", s$log2oe, 0)
  M[cbind(match(s$pattern_id, ids), match(s$condition, cond))] <- v
  M
}

.cosine <- function(M) {
  nr <- sqrt(rowSums(M^2)); nr[nr == 0] <- NA
  S <- tcrossprod(M) / outer(nr, nr)
  S[is.na(S)] <- 0; diag(S) <- 1
  S
}

#' Group patterns into families
#'
#' Patterns from different methods and reference populations are grouped by
#' average-linkage hierarchical clustering on `1 - cosine`, cut at
#' `1 - fam_cos`. Non-specific patterns form family 0 by rule. Members with a
#' silhouette width of at least `core_silhouette` (or in families of one or
#' two patterns) are core members; each family is named by applying the same
#' grammar to the centroid of its core members (geometric mean of O/E,
#' arithmetic mean of prevalences).
#'
#' Families are then classified by replication: **common** (present in every
#' group and every method, and the non-specific family), **partial** (at least
#' two groups or two methods) or **singular** (one pattern in one group and one
#' method). Common and partial families get codes `MF00`, `MF01`, ...;
#' singular patterns get `PS-01`, `PS-02`, ...
#'
#' @param sig An `mmn_signature`.
#' @param names The `mmn_names` built from `sig`.
#' @param dict,config As used to build `sig`.
#' @param overrides Optional data frame with columns `pattern_id`, `family`
#'   (the code of an existing family, e.g. `"MF04"`, as given by a run
#'   without overrides) and `reason`. Reassignments are applied after the
#'   rule-based families are formed and named: a reassigned pattern joins its
#'   new family as a peripheral member, family codes and names do not change,
#'   and both the rule-based and the final family of every pattern are kept.
#'   Changing a criterion (`fam_cos`, the vocabulary) is preferable, because
#'   it applies to every pattern; reassignment is meant for exceptions.
#'
#' @return An object of class `mmn_families`.
#' @examples
#' cnt <- mmn_counts(loxo_counts[loxo_counts$group == "W70-79", ],
#'                   group = "group", method = "method")
#' sig <- mmn_signature(cnt)
#' fam <- mmn_families(sig, mmn_name(sig))
#' fam
#' # a reassignment changes membership, never codes or names
#' ov <- data.frame(pattern_id = "W70-79|LCA|1", family = fam$families$code[1], reason = "example")
#' mmn_families(sig, mmn_name(sig), overrides = ov)$members[1:3, ]
#' @export
mmn_families <- function(sig, names, dict = mmn_dictionary_loxo(),
                         config = mmn_config(), overrides = NULL) {
  p <- config
  S <- mmn_similarity(sig)
  ns <- names$pattern_id[names$specificity == "non-specific"]
  # sorted (C locale) so that families do not depend on the input order
  ids <- sort(setdiff(names$pattern_id, ns), method = "radix")
  fam <- integer(0); silw <- numeric(0); hc <- NULL
  if (length(ids) == 1) {
    fam <- stats::setNames(1L, ids); silw <- stats::setNames(NA_real_, ids)
  } else if (length(ids) > 1) {
    D <- stats::as.dist(1 - S[ids, ids])
    hc <- stats::hclust(D, method = "average")
    f <- stats::cutree(hc, h = 1 - p$fam_cos)
    k <- length(unique(f))
    silw <- if (k > 1 && k < length(f)) cluster::silhouette(f, D)[, "sil_width"] else rep(NA_real_, length(f))
    names(silw) <- names(f)
    fam <- stats::setNames(match(f, unique(f[hc$order])), names(f))
  }
  mem <- data.frame(pattern_id = c(names(fam), ns),
                    family = c(unname(fam), rep(0L, length(ns))),
                    silhouette = c(unname(silw[names(fam)]), rep(NA_real_, length(ns))),
                    stringsAsFactors = FALSE)
  nfam <- stats::ave(mem$family, mem$family, FUN = length)
  mem$core_member <- nfam <= 2 | is.na(mem$silhouette) | mem$silhouette >= p$core_silhouette
  anycore <- stats::ave(mem$core_member, mem$family, FUN = any)
  mem$core_member[!anycore] <- TRUE
  info <- names[match(mem$pattern_id, names$pattern_id), c("group", "method")]
  mem <- cbind(mem, info)
  n_groups_all <- length(unique(names$group)); n_methods_all <- length(unique(names$method))
  fams <- do.call(rbind, lapply(split(mem, mem$family), function(d)
    data.frame(family = d$family[1], n_patterns = nrow(d), n_groups = length(unique(d$group)),
               n_methods = length(unique(d$method)),
               first_id = sort(d$pattern_id, method = "radix")[1])))
  fams$tier <- ifelse(fams$family == 0 | (fams$n_groups == n_groups_all & fams$n_methods == n_methods_all),
                      "common", ifelse(fams$n_groups >= 2 | fams$n_methods >= 2, "partial", "singular"))
  fams <- fams[order(match(fams$tier, c("common", "partial", "singular")), fams$family != 0,
                     -fams$n_groups, -fams$n_patterns, match(fams$first_id, sort(fams$first_id, method = "radix"))), ]
  fams$first_id <- NULL
  ns_ <- fams$tier != "singular"
  fams$code <- NA_character_
  fams$code[ns_] <- sprintf("MF%02d", seq_len(sum(ns_)) - 1)
  fams$code[!ns_] <- sprintf("PS-%02d", seq_len(sum(!ns_)))
  cen <- .centroids(sig, mem[mem$core_member, c("pattern_id", "family")], p)
  cn <- .pattern_summary(cen)
  pb <- attr(sig, "burden")
  if (!is.null(pb)) {
    core <- mem[mem$core_member, c("pattern_id", "family")]
    fb <- tapply(unname(pb[core$pattern_id]), core$family, mean, na.rm = TRUE)
    hit <- !is.na(fb[as.character(sub("^F", "", cn$base$group))])
    cn$base$burden[hit] <- unname(fb[as.character(sub("^F", "", cn$base$group))])[hit]
  }
  cnm <- .apply_grammar(cn$base, cn$dprof, dict, p)
  cnm$family <- as.integer(sub("^F", "", cnm$group))
  cnm <- .disambiguate(cnm, cen, scope = rep("all", nrow(cnm)))
  fams <- merge(fams, cnm[c("family", "name_en", "name_es", "code", "signature", "burden",
                            "specificity", "domains_named", "tracer")],
                by = "family", suffixes = c("", "_name"), sort = FALSE)
  names(fams)[names(fams) == "code_name"] <- "name_code"
  fams <- fams[order(match(fams$tier, c("common", "partial", "singular")), fams$code), ]
  rownames(fams) <- NULL
  fl <- match(mem$family, fams$family)
  mem$family_code <- fams$code[fl]; mem$tier <- fams$tier[fl]
  mem$family_name_en <- fams$name_en[fl]; mem$family_name_es <- fams$name_es[fl]
  mem <- mem[order(match(mem$family_code, fams$code), mem$pattern_id), ]
  rownames(mem) <- NULL
  # Manual reassignments: applied after the rule-based families are formed and
  # named. They change membership only; codes and names stay rule-based.
  mem$family_code_auto <- mem$family_code
  mem$family_name_en_auto <- mem$family_name_en
  mem$reassignment <- NA_character_
  fams$n_final <- fams$n_patterns
  if (!is.null(overrides) && nrow(overrides)) {
    .need(overrides, c("pattern_id", "family", "reason"), "overrides")
    bad <- setdiff(overrides$pattern_id, mem$pattern_id)
    if (length(bad)) stop("Unknown patterns in overrides: ", paste(bad, collapse = ", "), call. = FALSE)
    if (anyDuplicated(overrides$pattern_id)) stop("A pattern appears twice in overrides.", call. = FALSE)
    to <- as.character(overrides$family)
    to <- ifelse(to %in% fams$code, to, fams$code[match(suppressWarnings(as.integer(to)), fams$family)])
    if (anyNA(to)) stop("Unknown target families in overrides: ",
                        paste(overrides$family[is.na(to)], collapse = ", "),
                        ". Use family codes such as \"MF04\".", call. = FALSE)
    i <- match(overrides$pattern_id, mem$pattern_id)
    same <- mem$family_code[i] == to
    if (any(same)) warning("Overrides that keep the pattern in its own family were ignored: ",
                           paste(overrides$pattern_id[same], collapse = ", "), call. = FALSE)
    i <- i[!same]; to <- to[!same]; why <- overrides$reason[!same]
    fl <- match(to, fams$code)
    mem$reassignment[i] <- sprintf("reassigned from %s to %s: %s", mem$family_code[i], to, why)
    mem$family[i] <- fams$family[fl]; mem$family_code[i] <- to; mem$tier[i] <- fams$tier[fl]
    mem$family_name_en[i] <- fams$name_en[fl]; mem$family_name_es[i] <- fams$name_es[fl]
    mem$core_member[i] <- FALSE; mem$silhouette[i] <- NA_real_
    fams$n_final <- as.vector(table(factor(mem$family_code, levels = fams$code)))
  }
  mem$override <- NULL
  structure(list(members = mem, families = fams, S = S, hc = hc, centroids = cen,
                 overrides = overrides),
            class = "mmn_families")
}

.centroids <- function(sig, groups, p) {
  s <- as.data.frame(unclass(sig), stringsAsFactors = FALSE)
  s <- merge(s, groups, by = "pattern_id")
  key <- paste(s$family, s$condition, sep = "\r")
  agg <- function(v, f) tapply(v, key, f)
  k <- sort(unique(key))
  sp <- strsplit(k, "\r", fixed = TRUE)
  out <- data.frame(family = as.integer(vapply(sp, `[`, "", 1)), condition = vapply(sp, `[`, "", 2),
                    prev_k = agg(s$prev_k, mean)[k], prev_g = agg(s$prev_g, mean)[k],
                    oe = exp(agg(log(pmax(s$oe, 1e-3)), mean)[k]),
                    n_dk = round(agg(s$n_dk, mean)[k]), n_k = round(agg(s$n_k, mean)[k]),
                    N = round(agg(s$N, mean)[k]), n_d = round(agg(s$n_d, mean)[k]),
                    stringsAsFactors = FALSE)
  lab <- s[!duplicated(s$condition), c("condition", "domain", "label_en", "label_es")]
  out <- merge(out, lab, by = "condition")
  out$group <- paste0("F", out$family); out$method <- "family"; out$cluster <- out$group
  out$pattern_id <- paste(out$group, out$method, out$cluster, sep = "|")
  out$share <- out$n_k / out$N
  z <- .z(p)
  out$oe_lo <- exp(log(out$oe) - z / sqrt(pmax(out$n_dk, 1)))
  out$log2oe <- .clip_log2(out$oe, p$clip)
  out$relevance <- p$lambda * log(pmax(out$prev_k, 1e-6)) + (1 - p$lambda) * log(out$oe)
  out$role <- .role(out$oe, out$prev_k, out$oe_lo, p)
  out <- out[order(out$family, out$condition), ]
  rownames(out) <- NULL
  structure(out, class = c("mmn_signature", "data.frame"))
}

#' @export
print.mmn_families <- function(x, ...) {
  f <- x$families
  cat(sprintf("<mmn_families> %d families from %d patterns (%d common, %d partial, %d singular)\n",
              nrow(f), nrow(x$members), sum(f$tier == "common"), sum(f$tier == "partial"),
              sum(f$tier == "singular")))
  show <- data.frame(code = f$code, tier = f$tier, n = f$n_patterns, groups = f$n_groups,
                     methods = f$n_methods, name = f$name_en)
  if (any(f$n_final != f$n_patterns)) show <- cbind(show[1:3], n_final = f$n_final, show[-(1:3)])
  print(show, right = FALSE, row.names = FALSE)
  k <- sum(!is.na(x$members$reassignment))
  if (k) cat(sprintf("  %d manual reassignment(s); codes and names are rule-based, n_final counts members after reassignment\n", k))
  invisible(x)
}
