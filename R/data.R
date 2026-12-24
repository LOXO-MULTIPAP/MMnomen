#' LOXO-MULTIPAP multimorbidity patterns: aggregated counts
#'
#' Four counts per pattern and condition for the 80 multimorbidity patterns
#' of the LOXO-MULTIPAP case study: 4,334,376 people aged 60 years or older
#' with two or more chronic conditions in seven Spanish regions (2012), split
#' into eight sex-age groups, each clustered with fuzzy c-means (4 patterns),
#' k-means (3) and latent class analysis (3). Only aggregated counts were
#' shared by the participating centres; no individual data are included. One
#' count between 1 and 4 was set to 5 for disclosure control.
#'
#' @format A data frame with 4,440 rows and 8 columns:
#' \describe{
#'   \item{group}{Sex-age group: `W` women, `M` men, and age band.}
#'   \item{method}{`Fuzzy`, `Kmeans` or `LCA`.}
#'   \item{cluster}{Pattern number within group and method.}
#'   \item{condition}{Chronic condition (dictionary key, see [mmn_dictionary_loxo()]).}
#'   \item{N}{People in the group.}
#'   \item{n_k}{People in the pattern.}
#'   \item{n_d}{People in the group with the condition.}
#'   \item{n_dk}{People in the pattern with the condition.}
#' }
#' @examples
#' cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
#' res <- mmnomen(cnt)
#' res$families
"loxo_counts"

#' LOXO-MULTIPAP: people shared by patterns of different methods
#'
#' For every pair of patterns from different methods within the same
#' sex-age group (33 pairs per group, 264 in total), the number of people in
#' each pattern and in both. Computed by the centres from a crosswalk of
#' combinations of conditions to patterns (see [mmn_overlap_crosswalk()]).
#'
#' @format A data frame with 264 rows: `group`, `method_a`, `method_b`, `a`
#'   and `b` (pattern identifiers as in [mmn_counts()]), `n_a`, `n_b`,
#'   `n_shared` and `jaccard` (shared / in either).
#' @examples
#' head(loxo_overlap)
#' table(cut(loxo_overlap$jaccard, c(0, 0.1, 0.5, 1), include.lowest = TRUE, right = FALSE))
"loxo_overlap"

#' LOXO-MULTIPAP: labels given to the patterns by the analysts
#'
#' The free-text labels that the analysts of each method gave to the 80
#' patterns, in English or Spanish, as written (including typing errors).
#' Used in the case study to audit expert labels for synonymy and homonymy.
#'
#' @format A data frame with 80 rows: `pattern_id` and `label`.
#' @examples
#' head(loxo_expert_labels)
#' length(unique(loxo_expert_labels$label))
"loxo_expert_labels"
