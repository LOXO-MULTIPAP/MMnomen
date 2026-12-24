#' Build a vocabulary of clinical domains
#'
#' A dictionary tells MMnomen which clinical domain each condition belongs to,
#' how each domain is written in a name, which pairs of domains have an
#' established compound term (e.g. MET + CV = "Cardiometabolic"), and,
#' optionally, how free-text labels written by others map onto domains.
#'
#' @param conditions Data frame with columns `condition` and `domain`, and
#'   optionally `label_en` and `label_es` (short labels used in signatures).
#' @param domains Data frame with columns `domain`, `term_en`, `term_es` and
#'   `abbr`.
#' @param compounds Optional data frame with columns `domains` (two or more
#'   domain codes joined by `+`, e.g. `"MET+CV"`), `term_en`, `term_es` and
#'   `abbr`. Earlier rows take precedence.
#' @param label_terms Optional data frame with columns `pattern` (a regular
#'   expression, matched case-insensitively), `term` and `systems` (domain
#'   codes separated by `;`, or the special codes `MULTI` and `LOWSPEC`). Used
#'   by [mmn_read_label()] to read free-text labels.
#' @param name,version Identifiers recorded in every naming run.
#'
#' @return An object of class `mmn_dictionary`.
#' @seealso [mmn_dictionary_loxo()] for the dictionary used in LOXO-MULTIPAP.
#' @examples
#' conditions <- data.frame(condition = c("DIABETES", "OBESITY", "HEART_FAILURE", "ASTHMA"),
#'                          domain = c("MET", "MET", "CV", "RES"))
#' domains <- data.frame(domain = c("MET", "CV", "RES"),
#'                       term_en = c("Metabolic", "Cardiovascular", "Respiratory"),
#'                       term_es = c("Metab\u00f3lico", "Cardiovascular", "Respiratorio"),
#'                       abbr = c("MET", "CV", "RES"))
#' compounds <- data.frame(domains = "MET+CV", term_en = "Cardiometabolic",
#'                         term_es = "Cardiometab\u00f3lico", abbr = "CMET")
#' my_dict <- mmn_dictionary(conditions, domains, compounds, name = "toy")
#' my_dict
#' @export
mmn_dictionary <- function(conditions, domains, compounds = NULL,
                           label_terms = NULL, name = "custom",
                           version = NA_character_) {
  conditions <- as.data.frame(conditions, stringsAsFactors = FALSE)
  domains <- as.data.frame(domains, stringsAsFactors = FALSE)
  .need(conditions, c("condition", "domain"), "conditions")
  .need(domains, c("domain", "term_en", "term_es", "abbr"), "domains")
  if (!"label_en" %in% names(conditions)) conditions$label_en <- conditions$condition
  if (!"label_es" %in% names(conditions)) conditions$label_es <- conditions$label_en
  conditions$label_en[is.na(conditions$label_en) | conditions$label_en == ""] <-
    conditions$condition[is.na(conditions$label_en) | conditions$label_en == ""]
  if (anyDuplicated(conditions$condition))
    stop("Duplicated conditions in dictionary: ",
         paste(unique(conditions$condition[duplicated(conditions$condition)]), collapse = ", "))
  if (anyDuplicated(domains$domain)) stop("Duplicated domain codes in dictionary.")
  bad <- setdiff(conditions$domain, domains$domain)
  if (length(bad)) stop("Conditions mapped to undefined domains: ", paste(bad, collapse = ", "))
  if (is.null(compounds)) {
    compounds <- data.frame(domains = character(0), term_en = character(0),
                            term_es = character(0), abbr = character(0))
  }
  compounds <- as.data.frame(compounds, stringsAsFactors = FALSE)
  .need(compounds, c("domains", "term_en", "term_es", "abbr"), "compounds")
  parts <- strsplit(compounds$domains, "+", fixed = TRUE)
  ok <- vapply(parts, function(p) all(p %in% domains$domain), logical(1))
  if (any(!ok)) {
    warning("Dropping compounds with undefined domains: ",
            paste(compounds$domains[!ok], collapse = ", "), call. = FALSE)
    compounds <- compounds[ok, , drop = FALSE]
  }
  if (!is.null(label_terms)) {
    label_terms <- as.data.frame(label_terms, stringsAsFactors = FALSE)
    .need(label_terms, c("pattern", "term", "systems"), "label_terms")
  }
  structure(list(conditions = conditions, domains = domains,
                 compounds = compounds, label_terms = label_terms,
                 name = name, version = version),
            class = "mmn_dictionary")
}

#' The LOXO-MULTIPAP dictionary
#'
#' Dictionaries shipped with the package. `"clinical"` (default) maps 56
#' chronic conditions (SNACK-based definitions, coded with ICD-10) to 14
#' clinical domains; it is the dictionary used to name the LOXO-MULTIPAP
#' patterns. `"icd10_chapters"` maps the same conditions strictly by ICD-10
#' chapter, and is meant for sensitivity analyses.
#'
#' @param variant `"clinical"` or `"icd10_chapters"`.
#' @return An `mmn_dictionary`.
#' @examples
#' d <- mmn_dictionary_loxo()
#' d
#' head(d$conditions)
#' @export
mmn_dictionary_loxo <- function(variant = c("clinical", "icd10_chapters")) {
  variant <- match.arg(variant)
  rd <- function(f) utils::read.csv(system.file("extdata", f, package = "MMnomen"),
                                    stringsAsFactors = FALSE, encoding = "UTF-8")
  terms <- rd("loxo_label_terms.csv")
  if (variant == "clinical") {
    mmn_dictionary(rd("loxo_conditions.csv"), rd("loxo_domains.csv"),
                   rd("loxo_compounds.csv"), terms,
                   name = "LOXO clinical domains", version = "1.0")
  } else {
    suppressWarnings(
      mmn_dictionary(rd("icd10chapters_conditions.csv"), rd("icd10chapters_domains.csv"),
                     rd("loxo_compounds.csv"), terms,
                     name = "LOXO ICD-10 chapters", version = "1.0"))
  }
}

#' @export
print.mmn_dictionary <- function(x, ...) {
  cat(sprintf("<mmn_dictionary> %s (version %s)\n", x$name, x$version))
  cat(sprintf("  %d conditions in %d domains, %d compound terms%s\n",
              nrow(x$conditions), length(unique(x$conditions$domain)),
              nrow(x$compounds),
              if (is.null(x$label_terms)) "" else
                sprintf(", %d label-reading rules", nrow(x$label_terms))))
  tab <- table(factor(x$conditions$domain, levels = x$domains$domain))
  cat("  ", paste(sprintf("%s:%d", names(tab), tab), collapse = "  "), "\n", sep = "")
  invisible(x)
}

#' Check which conditions a dictionary does not cover
#'
#' @param dict An `mmn_dictionary`.
#' @param conditions Character vector of condition names (e.g. the column
#'   names of a disease matrix).
#' @return Character vector of conditions with no domain (invisibly empty if
#'   all are covered).
#' @examples
#' mmn_unmapped(mmn_dictionary_loxo(), c("DIABETES", "Hip fracture"))
#' @export
mmn_unmapped <- function(dict, conditions) {
  setdiff(unique(conditions), dict$conditions$condition)
}

.need <- function(df, cols, what) {
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop(sprintf("`%s` lacks column(s): %s", what, paste(miss, collapse = ", ")),
                         call. = FALSE)
}
