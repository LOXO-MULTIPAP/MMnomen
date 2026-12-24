# MMnomen

Naming multimorbidity patterns with explicit criteria.

Clustering methods (latent class analysis, k-means, fuzzy c-means, ...) find
groups of people with similar combinations of chronic conditions, but the
names of those groups are usually chosen by hand, without shared rules. The
same group of patients can then receive different names in different analyses
(synonymy), and different groups the same name (homonymy). MMnomen names
patterns with explicit, reproducible rules.

## Installation

```r
# install.packages("remotes")
remotes::install_github("LOXO-MULTIPAP/MMnomen", build_vignettes = TRUE)

# optional, for the Shiny app
install.packages(c("shiny", "bslib", "DT", "zip"))
MMnomen::run_app()
```

## What it does

| Step | Function |
|---|---|
| Input: four counts per pattern and condition (individual or aggregated data) | `mmn_counts()`, `mmn_counts_from_individual()` |
| Input rebuilt from a published signature table (patterns named elsewhere) | `mmn_counts_from_signature()` |
| Disease signature: O/E with CI, core and secondary conditions | `mmn_signature()` |
| Name with a user-supplied vocabulary and an explicit grammar | `mmn_name()` |
| Families of patterns across methods and populations | `mmn_families()` |
| Step-by-step explanation of any name | `mmn_explain()` |
| Audit of any set of names for synonymy and homonymy, using shared individuals | `mmn_overlap()`, `mmn_overlap_crosswalk()`, `mmn_audit()` |
| One method with several numbers of classes: what happens to each class, and stability of names across resamples | `mmn_transitions()`, `mmn_bootstrap_matches()`, `mmn_stability()` |
| Simulated cohort from aggregated counts (teaching, tests) | `mmn_simulate()` |
| Read free-text labels into domains | `mmn_read_label()`, `mmn_label_equivalence()` |

`mmnomen()` runs signature, names and families in one call and keeps the
dictionary, thresholds and package version with the result.

## Guided interface

`run_app()` opens a local Shiny app (needs shiny, bslib, DT and zip) that
walks through the procedure: load data (aggregated counts, or rows per person
or per combination of conditions with one column per clustering method), map
the study's conditions to the vocabulary with suggested domains, set the
rules, review names with a step-by-step explanation, review families and
record reassignments, audit names against shared people, and export the
results with `reproduce.R`, a script that rebuilds them without the app.
Nothing leaves your computer, and exports contain aggregated counts only.

## Example

```r
library(MMnomen)
cnt <- mmn_counts_from_individual(conditions = X,   # 0/1 matrix, one column per condition
                                  cluster = cl,     # pattern of each person, or membership probabilities
                                  group = stratum,  # optional reference populations
                                  method = "LCA")
res <- mmnomen(cnt)                       # LOXO dictionary and default thresholds
res
mmn_explain(res, "W70-79|LCA|2")    # pattern ids are group|method|cluster
```

Thresholds are set with `mmn_config()` and vocabularies with
`mmn_dictionary()`; `mmn_dictionary_loxo()` gives the 56-condition, 14-domain
dictionary used in LOXO-MULTIPAP.

## Data

The LOXO-MULTIPAP case study is shipped as aggregated data only:
`loxo_counts` (80 patterns x conditions), `loxo_overlap` (people shared by
264 pairs of patterns) and `loxo_expert_labels`; `loxo_lca_k` holds the
single-method example (latent classes with 3 to 5 classes and 20 bootstrap
refits in men aged 60-69). The vignette reproduces the
case study from them (`vignette("MMnomen")`):

```r
cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
res <- mmnomen(cnt)
experts <- setNames(loxo_expert_labels$label, loxo_expert_labels$pattern_id)
summary(mmn_audit(loxo_overlap, experts))
```

## Citation

Librero López J, LOXO-MULTIPAP group. Same patients, different names: explicit
criteria for naming multimorbidity patterns, and an R package (MMnomen) to
apply them. Manuscript in preparation.

## Licence

MIT.

## Status

Version 0.1.0, under development. `data-raw/` holds the scripts that build
the LOXO datasets and check them against the project outputs (not included in
the built package).
