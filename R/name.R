#' Name patterns with the explicit grammar
#'
#' Builds the name of each pattern from its signature:
#' 1. **Specificity.** No core and no secondary condition: *non-specific*.
#'    Secondary conditions only: *low specificity*. Otherwise *specific*.
#' 2. **Domains.** Each signature condition contributes log2(O/E) to the
#'    weight of its domain. Domains are taken in decreasing order of weight
#'    until they cover `cum_mass` of the total, up to `max_domains`.
#' 3. **Terms.** Domain terms come from the dictionary; when all the domains of
#'    a compound are named, the compound term replaces them
#'    (MET + CV -> "Cardiometabolic").
#' 4. **Qualifiers.** *multisystem* when the effective number of domains
#'    (Hill number) reaches `multi_hill`; *High-* or *Low-burden* by the mean
#'    number of conditions relative to the reference population.
#'
#' @param sig An `mmn_signature`.
#' @param dict The `mmn_dictionary` used to build `sig`.
#' @param config An `mmn_config`.
#' @param disambiguate If `TRUE`, patterns of the same group that end up with
#'   the same name get their two highest-O/E signature conditions appended as
#'   tracers, e.g. `"Cardiometabolic [Diabetes, Obesity]"`.
#'
#' @return A data frame of class `mmn_names`, one row per pattern.
#' @examples
#' cnt <- mmn_counts(loxo_counts[loxo_counts$group == "W70-79", ],
#'                   group = "group", method = "method")
#' sig <- mmn_signature(cnt)
#' mmn_name(sig, disambiguate = TRUE)
#' @export
mmn_name <- function(sig, dict = mmn_dictionary_loxo(), config = mmn_config(),
                     disambiguate = FALSE) {
  if (!inherits(sig, "mmn_signature")) stop("`sig` must come from mmn_signature().", call. = FALSE)
  ps <- .pattern_summary(sig)
  nm <- .apply_grammar(ps$base, ps$dprof, dict, config)
  if (disambiguate) nm <- .disambiguate(nm, sig, scope = nm$group)
  structure(nm, class = c("mmn_names", "data.frame"), dprof = ps$dprof)
}

.pattern_summary <- function(sig) {
  s <- as.data.frame(unclass(sig), stringsAsFactors = FALSE)
  ids <- unique(s$pattern_id)
  grp_mean <- tapply(s$prev_g[!duplicated(s[c("group", "condition")])],
                     s$group[!duplicated(s[c("group", "condition")])], sum)
  base <- do.call(rbind, lapply(split(s, factor(s$pattern_id, levels = ids)), function(d) {
    o <- order(-d$relevance)
    inr <- d$role[o] != ""
    co <- d$role == "core"
    data.frame(pattern_id = d$pattern_id[1], group = d$group[1], method = d$method[1],
               cluster = d$cluster[1], N = d$N[1], n_k = d$n_k[1], share = d$share[1],
               mean_cond = sum(d$prev_k), max_oe = max(d$oe, na.rm = TRUE),
               n_core = sum(co), n_sec = sum(d$role == "secondary"),
               signature = paste(utils::head(d$label_en[o][inr], 6), collapse = "; "),
               core_list = paste(d$label_en[co][order(-d$oe[co])], collapse = "; "),
               stringsAsFactors = FALSE)
  }))
  base$mean_cond_group <- unname(grp_mean[base$group])
  base$burden <- base$mean_cond / base$mean_cond_group
  pb <- attr(sig, "burden")
  if (!is.null(pb)) {
    hit <- base$pattern_id %in% names(pb) & !is.na(pb[base$pattern_id])
    base$burden[hit] <- unname(pb[base$pattern_id[hit]])
  }
  base$specificity <- ifelse(base$n_core == 0 & base$n_sec == 0, "non-specific",
                             ifelse(base$n_core == 0, "low specificity", "specific"))
  rownames(base) <- NULL
  r <- s[s$role != "", , drop = FALSE]
  if (nrow(r)) {
    key <- paste(r$pattern_id, r$domain, sep = "\r")
    mass <- tapply(log2(r$oe), key, sum)
    ncd <- tapply(r$role == "core", key, sum)
    sp <- strsplit(names(mass), "\r", fixed = TRUE)
    dprof <- data.frame(pattern_id = vapply(sp, `[`, "", 1), domain = vapply(sp, `[`, "", 2),
                        mass = as.vector(mass), n_core_dom = as.vector(ncd[names(mass)]),
                        stringsAsFactors = FALSE)
    tot <- tapply(dprof$mass, dprof$pattern_id, sum)
    dprof$dshare <- dprof$mass / tot[dprof$pattern_id]
    dprof <- dprof[order(match(dprof$pattern_id, ids), -dprof$mass, dprof$domain), ]
    rownames(dprof) <- NULL
  } else {
    dprof <- data.frame(pattern_id = character(0), domain = character(0), mass = numeric(0),
                        n_core_dom = integer(0), dshare = numeric(0))
  }
  list(base = base, dprof = dprof)
}

.compose_terms <- function(doms, dict, lang = "en") {
  tcol <- paste0("term_", lang)
  cmp <- dict$compounds
  parts <- strsplit(cmp$domains, "+", fixed = TRUE)
  terms <- character(0); abbr <- character(0); used <- character(0)
  for (d in doms) {
    if (d %in% used) next
    hit <- which(vapply(parts, function(p) d %in% p && all(p %in% doms) && !any(p %in% used),
                        logical(1)))
    if (length(hit)) {
      h <- hit[1]
      terms <- c(terms, cmp[[tcol]][h]); abbr <- c(abbr, cmp$abbr[h]); used <- c(used, parts[[h]])
    } else {
      r <- match(d, dict$domains$domain)
      terms <- c(terms, dict$domains[[tcol]][r]); abbr <- c(abbr, dict$domains$abbr[r]); used <- c(used, d)
    }
  }
  list(terms = terms, abbr = abbr)
}

.sentence <- function(x) {
  x <- tolower(x)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}
.squish <- function(x) gsub("\\s+", " ", trimws(x), perl = TRUE)

.apply_grammar <- function(base, dprof, dict, p) {
  dash <- "\u2013"; dot <- "\u00b7"
  rows <- lapply(seq_len(nrow(base)), function(i) {
    b <- base[i, ]
    dp <- dprof[dprof$pattern_id == b$pattern_id, , drop = FALSE]
    keep <- if (nrow(dp)) {
      k <- which(cumsum(dp$dshare) >= p$cum_mass - 1e-12)[1]
      dp$domain[seq_len(min(p$max_domains, k))]
    } else character(0)
    hill <- if (nrow(dp)) exp(-sum(dp$dshare * log(dp$dshare))) else 0
    multi <- hill >= p$multi_hill
    hb <- b$burden >= p$burden_hi; lb <- b$burden <= p$burden_lo
    bq_en <- if (hb) "High-burden " else if (lb) "Low-burden " else ""
    bq_es <- if (hb) " de alta carga" else if (lb) " de baja carga" else ""
    if (b$specificity == "non-specific") {
      nm_en <- if (nzchar(bq_en)) paste0(trimws(bq_en), " non-specific") else "Non-specific"
      nm_es <- paste0("No espec\u00edfico", bq_es)
      code <- paste0("NS", if (hb) "-HB" else if (lb) "-LB" else "")
    } else {
      ct_en <- .compose_terms(keep, dict, "en"); ct_es <- .compose_terms(keep, dict, "es")
      ls <- b$specificity == "low specificity"
      nm_en <- paste0(bq_en, paste(ct_en$terms, collapse = dash), if (multi) " multisystem" else "",
                      if (ls) " (low specificity)" else "")
      nm_es <- paste0(if (multi) "Multisist\u00e9mico " else "", paste(ct_es$terms, collapse = dash),
                      bq_es, if (ls) " (baja especificidad)" else "")
      code <- paste0(if (hb) "HB-" else if (lb) "LB-" else "", paste(ct_en$abbr, collapse = dot),
                     if (multi) "+" else "", if (ls) "(ls)" else "")
    }
    data.frame(domains_named = paste(keep, collapse = ","),
               domain_weights = if (nrow(dp)) paste0(dp$domain, " ", round(100 * dp$dshare), "%", collapse = ", ") else "",
               hill_domains = hill, multisystem = multi,
               lead_domain = if (length(keep)) keep[1] else "NS",
               name_en = .squish(nm_en), name_es = .squish(.sentence(nm_es)), code = code,
               stringsAsFactors = FALSE)
  })
  out <- cbind(base, do.call(rbind, rows))
  rownames(out) <- NULL
  out
}

# Append the two highest-O/E signature conditions to names repeated within a scope
.disambiguate <- function(nm, sig, scope, n = 2) {
  s <- as.data.frame(unclass(sig), stringsAsFactors = FALSE)
  s <- s[s$role != "", , drop = FALSE]
  tr <- vapply(nm$pattern_id, function(id) {
    d <- s[s$pattern_id == id, , drop = FALSE]
    if (!nrow(d)) return(NA_character_)
    paste(utils::head(d$label_en[order(-d$oe)], n), collapse = ", ")
  }, character(1))
  dup <- stats::ave(seq_along(nm$name_en), scope, nm$name_en, FUN = length) > 1
  add <- dup & !is.na(tr)
  nm$tracer <- ifelse(add, tr, NA_character_)
  nm$name_en[add] <- paste0(nm$name_en[add], " [", tr[add], "]")
  nm$name_es[add] <- paste0(nm$name_es[add], " [", tr[add], "]")
  nm
}

#' @export
print.mmn_names <- function(x, n = 20, ...) {
  if (!all(c("pattern_id", "share", "name_en") %in% names(x))) {
    print(structure(x, class = "data.frame", dprof = NULL), ...)
    return(invisible(x))
  }
  cat(sprintf("<mmn_names> %d patterns\n", nrow(x)))
  show <- data.frame(pattern = x$pattern_id, share = sprintf("%.1f%%", 100 * x$share),
                     name = x$name_en, stringsAsFactors = FALSE)
  print(utils::head(show, n), right = FALSE, row.names = FALSE)
  if (nrow(x) > n) cat(sprintf("... %d more\n", nrow(x) - n))
  invisible(x)
}
