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

## How it works

**MMnomen does two things:**

1. **Names** patterns with explicit rules: the conditions over-represented in
   each pattern, a vocabulary of clinical domains and a grammar.
2. **Audits** any set of names, its own or labels given by hand, against the
   people that patterns share: the same people should carry equivalent
   names, different people different names.

**It needs two kinds of data:** four counts per pattern and condition, to
name; and the people shared by each pair of patterns, to audit.

**They can come from four kinds of table:**

| What you have | Gives | Function |
|---|---|---|
| Counts per pattern and condition (N, n_k, n_d, n_dk) | names | `mmn_counts()` |
| One row per person: conditions (0/1) and the pattern of each method | names and audit | `mmn_counts_from_individual()`, `mmn_overlap()` |
| One row per combination of conditions (a key such as "0100...1"), the pattern of each method and the number of people | names and audit | `mmn_from_crosswalk()` |
| A published table of signatures (prevalences by pattern) | names, approximately | `mmn_counts_from_signature()` |

Rows per person or per combination stay where the data are kept; only
aggregated results need to be shared.

## Functions

| Step | Function |
|---|---|
| Run signature, names and families | `mmnomen()`; step by step `mmn_signature()`, `mmn_name()`, `mmn_families()` |
| Vocabulary and rules | `mmn_dictionary()`, `mmn_dictionary_loxo()`, `mmn_config()` |
| How a name was built | `mmn_explain()` |
| Audit names against shared people | `mmn_audit()` |
| Check your own labels: compare them with the rules, agreement between analysts | `mmn_compare_labels()`, `mmn_rater_agreement()` |
| One method, several numbers of classes; stability across resamples | `mmn_transitions()`, `mmn_bootstrap_matches()`, `mmn_stability()` |
| Read free-text labels into domains | `mmn_read_label()`, `mmn_label_equivalence()` |
| Simulated cohort from counts (teaching, tests) | `mmn_simulate()` |

`mmnomen()` runs signature, names and families in one call and keeps the
dictionary, thresholds and package version with the result.

## Guided interface

`run_app()` opens a local Shiny app (needs shiny, bslib, DT and zip) that
walks through the procedure: load data (aggregated counts, or rows per person
or per combination of conditions with one column per clustering method), map
the study's conditions to the vocabulary with suggested domains, set the
rules, review names with a step-by-step explanation, review families and
record reassignments, check your own labels against the rule-based names
and between analysts, audit names against shared people, and export the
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
