# Builds `loxo_lca_k`, the single-method example of MMnomen (aggregated data only),
# from the outputs of the validation scripts in papernaming/validacion_lca_k/
# (MMLCA with 3 to 5 classes and 20 bootstrap refits in men aged 60-69).
# Run from the root of the MMnomen folder; LOXO_LCA_K_DIR points to validacion_lca_k/output.
out_dir <- Sys.getenv("LOXO_LCA_K_DIR", "../validacion_lca_k/output")
rd <- function(f) read.csv(file.path(out_dir, f), stringsAsFactors = FALSE)

counts <- rd("counts.csv")[c("group", "method", "cluster", "condition", "N", "n_k", "n_d", "n_dk")]
counts$cluster <- as.character(counts$cluster)
small <- counts$n_dk > 0 & counts$n_dk < 5
cat("count cells recoded from 1-4 to 5:", sum(small), "\n"); counts$n_dk[small] <- 5L

overlap <- rd("overlap.csv")
small <- overlap$n_shared > 0 & overlap$n_shared < 5
cat("shared-people cells recoded from 1-4 to 5:", sum(small), "\n")
overlap$n_shared[small] <- 5L
overlap$jaccard <- overlap$n_shared / (overlap$n_a + overlap$n_b - overlap$n_shared)

bootstrap <- rd("bootstrap_replicates.csv")
bootstrap <- data.frame(replicate = bootstrap$replicate, pattern_id = bootstrap$pattern_id,
                        jaccard = bootstrap$jaccard, label = bootstrap$boot_name, stringsAsFactors = FALSE)

fit <- rd("mmlca_fit_metrics.csv")
fit <- data.frame(classes = as.integer(fit$nclass), log_likelihood = fit$log_likelihood, AIC = fit$AIC,
                  BIC = fit$BIC, entropy = fit$Entropy)

loxo_lca_k <- list(counts = counts, overlap = overlap, bootstrap = bootstrap, fit = fit)
save(loxo_lca_k, file = "data/loxo_lca_k.rda", compress = "xz")
