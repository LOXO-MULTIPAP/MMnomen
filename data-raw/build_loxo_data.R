# Builds the LOXO-MULTIPAP datasets shipped with MMnomen (aggregated data only).
# Run from the root of the MMnomen folder; LOXO_NAMING_DIR points to loxo_naming.
suppressMessages(library(data.table))
loxo_dir <- Sys.getenv("LOXO_NAMING_DIR", "../../nombre_patrones/loxo_naming")
ST <- c("M_60-69", "M_70-79", "M_80-89", "M_90", "H_60-69", "H_70-79", "H_80-89", "H_90")
rd <- function(s) readRDS(file.path(loxo_dir, "output", s, "results.rds"))
R <- setNames(lapply(ST, rd), ST)
METH <- c("Fuzzy", "Kmeans", "LCA")
# Spanish source codes: M = mujeres (women), H = hombres (men)
grp <- function(s) { s <- sub("^M_", "W", sub("^H_", "M", s)); sub("90$", "90+", s) }
pid <- function(id) { p <- strsplit(id, "|", fixed = TRUE); vapply(p, function(z) paste(grp(z[1]), z[2], z[3], sep = "|"), "") }

m <- rbindlist(lapply(R, function(r) as.data.table(r$m)), fill = TRUE)[method %in% METH]
loxo_counts <- m[, .(group = grp(stratum), method, cluster = as.character(cluster), condition = disease,
                     N = as.integer(N), n_k = as.integer(n_k), n_d = as.integer(n_d), n_dk = as.integer(n_dk))]
# statistical disclosure control: counts between 1 and 4 are set to 5
small <- loxo_counts$n_dk > 0 & loxo_counts$n_dk < 5
cat("cells recoded from 1-4 to 5:", sum(small), "\n")
loxo_counts[small, n_dk := 5L]
setorder(loxo_counts, group, method, cluster, condition)
loxo_counts <- as.data.frame(loxo_counts)

info <- rbindlist(lapply(R, function(r) as.data.table(r$info)), fill = TRUE)[method %in% METH]
loxo_expert_labels <- as.data.frame(info[, .(pattern_id = pid(pattern_id), label = label_current)][order(pattern_id)])

v <- readRDS(file.path(loxo_dir, "output", "cross_strata_v2.rds"))$validation
v <- v[method_a %in% METH & method_b %in% METH & method_a != method_b]
loxo_overlap <- unique(v[, .(group = grp(stratum), method_a, method_b, a = pid(id_a), b = pid(id_b),
                             n_a = as.integer(n_a), n_b = as.integer(n_b), n_shared = as.integer(n_ab),
                             jaccard = jaccard_persons)])
# keep one row per unordered pair
loxo_overlap <- loxo_overlap[a < b | !paste(b, a) %in% paste(a, b)]
loxo_overlap <- as.data.frame(loxo_overlap[order(group, method_a, method_b, a, b)])
cat("counts:", nrow(loxo_counts), " labels:", nrow(loxo_expert_labels), " overlap pairs:", nrow(loxo_overlap), "\n")
save(loxo_counts, file = "data/loxo_counts.rda", compress = "xz")
save(loxo_expert_labels, file = "data/loxo_expert_labels.rda", compress = "xz")
save(loxo_overlap, file = "data/loxo_overlap.rda", compress = "xz")
