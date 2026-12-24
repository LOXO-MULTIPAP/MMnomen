suppressMessages({library(MMnomen); library(data.table)})
# Run from the root of the MMnomen folder. LOXO_NAMING_DIR points to the
# LOXO naming project (outputs of R/20_run_stratum.R and R/41_cross_strata_v2.R).
pkg_dir <- getwd()
loxo_dir <- Sys.getenv("LOXO_NAMING_DIR", "../../nombre_patrones/loxo_naming")
res_file <- file.path(pkg_dir, "data-raw", "res_loxo.rds")

setwd(loxo_dir)
ST <- c("M_60-69","M_70-79","M_80-89","M_90","H_60-69","H_70-79","H_80-89","H_90")
R <- setNames(lapply(ST, function(s) readRDS(file.path("output", s, "results.rds"))), ST)
m <- rbindlist(lapply(R, function(r) as.data.table(r$m)), fill=TRUE)[method %in% c("Fuzzy","Kmeans","LCA")]
info <- rbindlist(lapply(R, function(r) as.data.table(r$info)), fill=TRUE)[method %in% c("Fuzzy","Kmeans","LCA")]
cnt <- mmn_counts(m, cluster="cluster", condition="disease", group="stratum", method="method")
res <- mmnomen(cnt)
p <- as.data.table(as.data.frame(res))
cmp <- merge(p[, .(pattern_id, name_en, name_es, code, spec=specificity)], info[, .(pattern_id, old_en=name_en, old_es=name_es, old_code=code)], by="pattern_id")
cat("patterns:", nrow(cmp), "\n")
cat("name_en identical:", sum(cmp$name_en == cmp$old_en), "\n")
cat("name_es identical:", sum(cmp$name_es == cmp$old_es), "\n")
cat("code identical:", sum(cmp$code == cmp$old_code), "\n")
print(cmp[name_en != old_en | name_es != old_es, .(pattern_id, name_en, old_en, name_es, old_es)])
# families
v <- readRDS("output/cross_strata_v2.rds")
old <- v$patterns[level=="principal", .(pattern_id, MF, macro_name_en)]
new <- as.data.table(res$families$members)[, .(pattern_id, family_code, family_name_en)]
fc <- merge(old, new, by="pattern_id")
cat("\nfamily code identical:", sum(fc$MF==fc$family_code), "/", nrow(fc), "\n")
cat("family name identical:", sum(fc$macro_name_en==fc$family_name_en), "\n")
print(res$families)
print(v$macro_names[order(MF), .(MF, macro_name_en)])
saveRDS(res, res_file)
cmp[, base_en := sub(" \\[.*\\]$", "", name_en)]
cat("\nname_en identical ignoring tracers:", sum(cmp$base_en == cmp$old_en), "/", nrow(cmp), "\n")
pub <- merge(p[, .(pattern_id, name_en, family_name_en)], info[, .(pattern_id, name_published_en)], by = "pattern_id")
cat("published (family) names identical:", sum(pub$family_name_en == pub$name_published_en), "/", nrow(pub), "\n")
print(pub[family_name_en != name_published_en, .(pattern_id, family_name_en, name_published_en)])
