#' Name multimorbidity patterns
#'
#' Runs the whole procedure: signature ([mmn_signature()]), names
#' ([mmn_name()]) and, optionally, families ([mmn_families()]). The result
#' keeps the dictionary, the configuration and the package version, so the
#' run can be reported and reproduced.
#'
#' @param counts An `mmn_counts` object.
#' @param dict An `mmn_dictionary`.
#' @param config An `mmn_config`.
#' @param families Build families across methods and groups?
#' @param overrides Optional manual reassignments of patterns to families
#'   (see [mmn_families()]); they change membership, never names.
#' @param unmapped Passed to [mmn_signature()].
#'
#' @return An object of class `mmnomen` with elements `signature`, `patterns`,
#'   `families` (or `NULL`), `dict`, `config` and `provenance`.
#' @examples
#' set.seed(1)
#' d <- mmn_dictionary_loxo()
#' X <- matrix(rbinom(500 * 6, 1, 0.25), 500,
#'             dimnames = list(NULL, d$conditions$condition[c(1, 4, 10, 11, 19, 25)]))
#' X[1:150, 3:4] <- 1
#' cl <- ifelse(seq_len(500) <= 150, "A", sample(c("B", "C"), 500, TRUE))
#' res <- mmnomen(mmn_counts_from_individual(X, cl))
#' res
#' mmn_explain(res, "all|method|A")
#' @export
mmnomen <- function(counts, dict = mmn_dictionary_loxo(), config = mmn_config(),
                    families = TRUE, overrides = NULL, unmapped = c("error", "drop")) {
  sig <- mmn_signature(counts, dict, config, unmapped = match.arg(unmapped))
  nm <- mmn_name(sig, dict, config, disambiguate = TRUE)
  fam <- if (families) mmn_families(sig, nm, dict, config, overrides) else NULL
  if (!is.null(fam)) {
    i <- match(nm$pattern_id, fam$members$pattern_id)
    nm$family <- fam$members$family_code[i]
    nm$family_name_en <- fam$members$family_name_en[i]
    nm$family_name_es <- fam$members$family_name_es[i]
    nm$core_member <- fam$members$core_member[i]
    nm$family_auto <- fam$members$family_code_auto[i]
    nm$family_name_en_auto <- fam$members$family_name_en_auto[i]
    nm$reassignment <- fam$members$reassignment[i]
  }
  structure(list(signature = sig, patterns = nm, families = fam, dict = dict, config = config,
                 provenance = list(package = paste("MMnomen", utils::packageVersion("MMnomen")),
                                   dictionary = paste(dict$name, dict$version),
                                   date = Sys.time(), call = match.call())),
            class = "mmnomen")
}

#' @export
print.mmnomen <- function(x, ...) {
  p <- x$patterns
  cat(sprintf("<mmnomen> %d patterns in %d group(s) from %d method(s)\n",
              nrow(p), length(unique(p$group)), length(unique(p$method))))
  cat(sprintf("  dictionary: %s\n", x$provenance$dictionary))
  tab <- table(factor(p$specificity, c("specific", "low specificity", "non-specific")))
  cat(sprintf("  specificity: %s\n", paste(names(tab), tab, sep = " = ", collapse = ", ")))
  if (!is.null(x$families)) cat(sprintf("  families: %d\n", nrow(x$families$families)))
  cat("\n")
  print(p, ...)
  invisible(x)
}

#' @export
as.data.frame.mmnomen <- function(x, ...) as.data.frame(unclass(x$patterns), stringsAsFactors = FALSE)

#' Explain how a name was built
#'
#' Prints, step by step, the decisions that produced the name of one pattern:
#' its signature conditions with O/E and confidence intervals, the domain
#' weights, the domains retained, and the qualifiers that applied.
#'
#' @param x An `mmnomen` object.
#' @param pattern_id Identifier of the pattern.
#' @return Invisibly, a list with the pieces shown.
#' @examples
#' cnt <- mmn_counts(loxo_counts[loxo_counts$group == "W70-79", ],
#'                   group = "group", method = "method")
#' res <- mmnomen(cnt)
#' mmn_explain(res, "W70-79|Fuzzy|2")
#' @export
mmn_explain <- function(x, pattern_id) {
  p <- x$patterns[x$patterns$pattern_id == pattern_id, ]
  if (!nrow(p)) stop("Unknown pattern: ", pattern_id, call. = FALSE)
  cf <- x$config
  s <- x$signature[x$signature$pattern_id == pattern_id & x$signature$role != "", ]
  s <- s[order(s$role != "core", -s$oe), ]
  cat(sprintf("Pattern %s (%.1f%% of its group, %s people)\n", pattern_id, 100 * p$share,
              format(round(p$n_k), big.mark = ",")))
  cat(sprintf("\n1. Signature: %d core, %d secondary condition(s)\n", p$n_core, p$n_sec))
  if (nrow(s)) {
    show <- data.frame(condition = s$label_en, domain = s$domain, role = s$role,
                       prevalence = sprintf("%.1f%%", 100 * s$prev_k),
                       OE = sprintf("%.2f (%.2f-%.2f)", s$oe, s$oe_lo, s$oe_hi))
    print(show, right = FALSE, row.names = FALSE)
  }
  cat(sprintf("   -> specificity: %s\n", p$specificity))
  dp <- attr(x$patterns, "dprof"); dp <- dp[dp$pattern_id == pattern_id, ]
  if (nrow(dp)) {
    cat(sprintf("\n2. Domain weights (share of sum of log2 O/E): %s\n", p$domain_weights))
    cat(sprintf("   -> domains named (up to %g%% of weight, max %d): %s\n",
                100 * cf$cum_mass, cf$max_domains, p$domains_named))
    cat(sprintf("\n3. Effective number of domains (Hill) = %.2f -> %s\n", p$hill_domains,
                if (p$multisystem) "multisystem" else sprintf("not multisystem (< %g)", cf$multi_hill)))
  }
  cat(sprintf("\n4. Burden: %.2f conditions per person vs %.2f in the group (ratio %.2f) -> %s\n",
              p$mean_cond, p$mean_cond_group, p$burden,
              if (p$burden >= cf$burden_hi) "High-burden" else if (p$burden <= cf$burden_lo) "Low-burden" else "no qualifier"))
  cat(sprintf("\nName: %s\n      %s\nCode: %s\n", p$name_en, p$name_es, p$code))
  if (!is.null(p$family)) cat(sprintf("Family: %s, %s%s\n", p$family, p$family_name_en,
                                      if (isTRUE(p$core_member)) "" else " (peripheral member)"))
  if (!is.null(p$reassignment) && !is.na(p$reassignment)) cat(sprintf("Manual %s\n", p$reassignment))
  invisible(list(pattern = p, signature = s, domains = dp))
}
