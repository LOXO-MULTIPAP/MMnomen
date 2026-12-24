#' Configure the naming engine
#'
#' Collects every threshold used by MMnomen in one object, so that a naming
#' run can be reported, changed and reproduced. The defaults are those used in
#' the LOXO-MULTIPAP case study.
#'
#' @param oe_core,prev_core,ci_level A condition is a **core** condition of a
#'   pattern when its observed-to-expected ratio (O/E) is at least `oe_core`,
#'   its prevalence within the pattern is at least `prev_core`, and the lower
#'   limit of its `ci_level` confidence interval for the O/E exceeds 1.
#' @param oe_weak,prev_weak A condition is a **secondary** condition when
#'   `oe_weak <= O/E < oe_core`, its prevalence within the pattern is at least
#'   `prev_weak`, and the lower confidence limit exceeds 1.
#' @param lambda Weight of prevalence against O/E in the relevance score used
#'   to rank conditions (`lambda * log(prev) + (1 - lambda) * log(O/E)`).
#' @param cum_mass,max_domains The name lists the clinical domains that, in
#'   decreasing order of weight, reach `cum_mass` of the signature weight, with
#'   at most `max_domains` domains.
#' @param multi_hill A pattern is qualified as *multisystem* when the effective
#'   number of domains in its signature (Hill number of order 1) is at least
#'   this value.
#' @param burden_hi,burden_lo Burden qualifiers: mean number of conditions in
#'   the pattern relative to its reference population. At or above `burden_hi`
#'   the name is prefixed "High-burden"; at or below `burden_lo`, "Low-burden".
#' @param clip Limits applied to log2(O/E) when building signature profiles
#'   for similarity.
#' @param fam_cos Minimum cosine similarity (average linkage) for patterns to
#'   join the same family.
#' @param core_silhouette Minimum silhouette width for a pattern to count as a
#'   core member of its family (core members define the family name).
#'
#' @return An object of class `mmn_config`.
#' @examples
#' mmn_config()
#' mmn_config(oe_core = 2.5, max_domains = 2)
#' @export
mmn_config <- function(oe_core = 2, prev_core = 0.05,
                       oe_weak = 1.5, prev_weak = 0.10,
                       ci_level = 0.95, lambda = 0.5,
                       cum_mass = 0.75, max_domains = 3L,
                       multi_hill = 4,
                       burden_hi = 1.5, burden_lo = 0.8,
                       clip = c(-3, 5),
                       fam_cos = 0.5, core_silhouette = 0.25) {
  stopifnot(
    is.numeric(oe_core), oe_core > 1, oe_weak >= 1, oe_weak <= oe_core,
    prev_core > 0, prev_core < 1, prev_weak > 0, prev_weak < 1,
    ci_level > 0, ci_level < 1, lambda >= 0, lambda <= 1,
    cum_mass > 0, cum_mass <= 1, max_domains >= 1,
    multi_hill >= 1, burden_hi > 1, burden_lo < 1,
    length(clip) == 2, clip[1] < clip[2],
    fam_cos > 0, fam_cos < 1
  )
  structure(
    list(oe_core = oe_core, prev_core = prev_core,
         oe_weak = oe_weak, prev_weak = prev_weak,
         ci_level = ci_level, lambda = lambda,
         cum_mass = cum_mass, max_domains = as.integer(max_domains),
         multi_hill = multi_hill,
         burden_hi = burden_hi, burden_lo = burden_lo,
         clip = clip, fam_cos = fam_cos, core_silhouette = core_silhouette),
    class = "mmn_config")
}

#' @export
print.mmn_config <- function(x, ...) {
  cat("<mmn_config>\n")
  cat(sprintf("  core condition     : O/E >= %g, prevalence >= %g%%, lower %g%% CI > 1\n",
              x$oe_core, 100 * x$prev_core, 100 * x$ci_level))
  cat(sprintf("  secondary condition: %g <= O/E < %g, prevalence >= %g%%\n",
              x$oe_weak, x$oe_core, 100 * x$prev_weak))
  cat(sprintf("  name               : domains up to %g%% of signature weight, max %d\n",
              100 * x$cum_mass, x$max_domains))
  cat(sprintf("  multisystem        : Hill number >= %g\n", x$multi_hill))
  cat(sprintf("  burden             : high >= %g, low <= %g\n", x$burden_hi, x$burden_lo))
  cat(sprintf("  families           : cosine >= %g (average linkage), core silhouette >= %g\n",
              x$fam_cos, x$core_silhouette))
  invisible(x)
}

.z <- function(config) stats::qnorm(1 - (1 - config$ci_level) / 2)
