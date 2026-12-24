suppressMessages({library(MMnomen); library(data.table)})
# Run from the root of the MMnomen folder. LOXO_NAMING_DIR points to the
# LOXO naming project (outputs of R/20_run_stratum.R and R/41_cross_strata_v2.R).
pkg_dir <- getwd()
loxo_dir <- Sys.getenv("LOXO_NAMING_DIR", "../../nombre_patrones/loxo_naming")
res_file <- file.path(pkg_dir, "data-raw", "res_loxo.rds")
res <- readRDS(res_file)
setwd(loxo_dir)
ST <- c("M_60-69","M_70-79","M_80-89","M_90","H_60-69","H_70-79","H_80-89","H_90")
info <- rbindlist(lapply(ST, function(s) as.data.table(readRDS(file.path("output", s, "results.rds"))$info)), fill=TRUE)[method %in% c("Fuzzy","Kmeans","LCA")]
v <- readRDS("output/cross_strata_v2.rds")$validation
ov <- unique(v[, .(a = pmin(id_a, id_b), b = pmax(id_a, id_b), jaccard = jaccard_persons)])
ov <- ov[a %in% info$pattern_id & b %in% info$pattern_id]
ov[, `:=`(sa = sub("\\|.*", "", a), sb = sub("\\|.*", "", b), ma = sub("^[^|]*\\|([^|]*)\\|.*", "\\1", a), mb = sub("^[^|]*\\|([^|]*)\\|.*", "\\1", b))]
ov <- ov[sa == sb & ma != mb]
cat("pairs:", nrow(ov), "\n")
d <- mmn_dictionary_loxo(); cf <- mmn_config()
# within-stratum families with the package (3 methods only)
wf <- rbindlist(lapply(ST, function(s) {
  sig <- res$signature[res$signature$group == s, ]; class(sig) <- c("mmn_signature","data.frame")
  nm <- res$patterns[res$patterns$group == s, ]
  as.data.table(mmn_families(sig, nm, d, cf)$members)[, .(pattern_id, wfam = family_name_en)] }))
L <- list(
  experts = setNames(info$label_current, info$pattern_id),
  published_names = setNames(info$name_published_en, info$pattern_id),
  pkg_pattern_names = setNames(sub(" \\[.*\\]$", "", res$patterns$name_en), res$patterns$pattern_id),
  pkg_stratum_families = setNames(wf$wfam, wf$pattern_id),
  pkg_cross_families = setNames(res$patterns$family_name_en, res$patterns$pattern_id))
for (n in names(L)) { cat("\n==", n, "==\n"); print(summary(mmn_audit(as.data.frame(ov), L[[n]], d))) }
