#' Start from a crosswalk of combinations of conditions
#'
#' Builds both inputs of MMnomen, the four counts per pattern and condition and
#' the people shared by patterns, from a crosswalk: one row per combination of
#' conditions, coded as a string of 0s and 1s (e.g. `"0100...1"`), with the
#' pattern that each method assigned to it, and the number of people who have
#' each combination. This is how LOXO-MULTIPAP centres shared their results
#' without sharing individuals.
#'
#' The number of people per combination can be a column of the crosswalk or a
#' separate frequency table with the same key. Position *i* of the key is
#' condition `conditions[i]`; in LOXO-MULTIPAP the order was alphabetical by
#' condition name (see the examples). A crosswalk can identify people with
#' rare combinations: use it where the data are kept and share only the
#' result, which is aggregated.
#'
#' @param crosswalk Data frame (or path to a CSV file) with the key column and
#'   one column per method with the pattern assigned to each combination.
#' @param methods Names of the method columns to use (e.g.
#'   `c("Fuzzy_c_means", "K_means", "LCA")`). A named vector renames them
#'   (`c(Fuzzy = "Fuzzy_c_means")`).
#' @param conditions Condition of each position of the key, in order.
#' @param frequencies Optional data frame (or path) with the key and the number
#'   of people per combination, when they are not in `crosswalk`.
#' @param key Name of the key column.
#' @param n Name of the column with the number of people per combination, in
#'   `crosswalk` or in `frequencies`.
#' @param group Reference population of these data (e.g. `"M60-69"`).
#' @return A list with `counts` (an `mmn_counts` object, for [mmnomen()]),
#'   `overlap` (people shared by every pair of patterns of different methods,
#'   for [mmn_audit()]) and `check` (number of combinations and people, and
#'   combinations without a frequency, which are dropped).
#' @examples
#' cond <- sort(mmn_dictionary_loxo()$conditions$condition)[1:3]
#' cw <- data.frame(Combination = c("110", "011", "100", "001"),
#'                  Kmeans = c(1, 2, 1, 2), LCA = c(1, 2, 2, 2))
#' fq <- data.frame(Combination = c("110", "011", "100", "001"), Frequency = c(120, 80, 60, 40))
#' x <- mmn_from_crosswalk(cw, c("Kmeans", "LCA"), cond, frequencies = fq, group = "W60-69")
#' x$overlap
#' \dontrun{
#' # LOXO-MULTIPAP men aged 60-69: conditions in alphabetical order
#' cond <- sort(mmn_dictionary_loxo()$conditions$condition)
#' x <- mmn_from_crosswalk("2012_H_60-69_combination_person_group_crosswalk.csv",
#'                         methods = c(Fuzzy = "Fuzzy_c_means", Kmeans = "K_means", LCA = "LCA"),
#'                         conditions = cond,
#'                         frequencies = "mortality_frequencies_2012_H_60-69.csv",
#'                         group = "M60-69")
#' res <- mmnomen(x$counts)
#' }
#' @export
mmn_from_crosswalk <- function(crosswalk, methods, conditions, frequencies = NULL,
                               key = "Combination", n = "Frequency", group = "all") {
  rd <- function(x) if (is.character(x) && length(x) == 1)
    utils::read.csv(x, colClasses = stats::setNames("character", key), stringsAsFactors = FALSE, check.names = FALSE)
    else as.data.frame(x, stringsAsFactors = FALSE)
  cw <- rd(crosswalk)
  .need(cw, c(key, unname(methods)), "crosswalk")
  cw[[key]] <- as.character(cw[[key]])
  if (!is.null(frequencies)) {
    fq <- rd(frequencies); .need(fq, c(key, n), "frequencies")
    fq[[key]] <- as.character(fq[[key]])
    cw[[".n"]] <- fq[[n]][match(cw[[key]], fq[[key]])]
  } else if (n %in% names(cw)) {
    cw[[".n"]] <- cw[[n]]
  } else {
    stop("The number of people per combination is needed: give `frequencies` or a column `n` in `crosswalk`.",
         call. = FALSE)
  }
  bad <- !grepl("^[01]+$", cw[[key]])
  if (any(bad)) stop(sum(bad), " key(s) are not strings of 0s and 1s.", call. = FALSE)
  L <- unique(nchar(cw[[key]]))
  if (length(L) != 1 || L != length(conditions))
    stop("Keys have ", paste(L, collapse = "/"), " positions but ", length(conditions),
         " conditions were given.", call. = FALSE)
  if (anyDuplicated(cw[[key]])) stop("The crosswalk has duplicated keys.", call. = FALSE)
  no_n <- is.na(cw[[".n"]])
  cw <- cw[!no_n & cw[[".n"]] > 0, , drop = FALSE]
  X <- mmn_decode_combinations(cw[[key]], conditions)
  lab <- if (is.null(names(methods))) methods else ifelse(names(methods) == "", methods, names(methods))
  g <- rep(group, nrow(cw))
  counts <- do.call(mmn_bind_counts, lapply(seq_along(methods), function(i)
    mmn_counts_from_individual(X, cw[[methods[i]]], g, method = lab[i], weights = cw[[".n"]])))
  overlap <- if (length(methods) > 1)
    mmn_overlap_crosswalk(cw, stats::setNames(unname(methods), lab), n = ".n", group = group) else NULL
  list(counts = counts, overlap = overlap,
       check = data.frame(combinations = nrow(cw), people = sum(cw[[".n"]]),
                          combinations_without_frequency = sum(no_n)))
}

#' Decode combination keys into 0/1 indicators
#'
#' @param keys Character vector of strings of 0s and 1s, all of the same length.
#' @param conditions Condition of each position, in order.
#' @return An integer matrix, one row per key and one column per condition.
#' @examples
#' mmn_decode_combinations(c("101", "010"), c("ASTHMA", "COPD", "HEART_FAILURE"))
#' @export
mmn_decode_combinations <- function(keys, conditions) {
  keys <- as.character(keys)
  if (any(nchar(keys) != length(conditions))) stop("Every key needs one position per condition.", call. = FALSE)
  M <- vapply(seq_along(conditions), function(i) as.integer(substr(keys, i, i) == "1"), integer(length(keys)))
  if (!is.matrix(M)) M <- matrix(M, nrow = length(keys))
  colnames(M) <- conditions
  M
}
