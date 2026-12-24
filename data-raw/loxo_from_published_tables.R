# Names and families of the 80 LOXO-MULTIPAP patterns from the published
# supplementary tables only (Supp. Table 2: signature; Supp. Table 3b: sizes and burden)
suppressMessages({library(readxl); library(MMnomen)})
f <- Sys.getenv("LOXO_TABLES_XLSX", "LOXO_paper_tables_EN_v13.xlsx")   # tables of the companion article
t2 <- as.data.frame(read_excel(f, sheet = "Supp. Table 2", skip = 1)); t2 <- t2[!is.na(t2$Role), ]
t3 <- as.data.frame(read_excel(f, sheet = "Supp. Table 3b", skip = 1)); t3 <- t3[!is.na(t3$Method) & !is.na(t3$Cluster), ]
grp <- function(s) { sx <- ifelse(grepl("^Women", s), "W", "M"); a <- gsub("\u2013", "-", sub(".*aged ([^ ]+) years.*", "\\1", s)); paste0(sx, sub("^\u2265 ?90", "90+", a)) }
meth <- c(FCM = "Fuzzy", KM = "Kmeans", LCA = "LCA")
key <- function(x) gsub("_+", "_", gsub("[^A-Z0-9]+", "_", toupper(x)))
t2$group <- grp(t2$Stratum); t2$method <- meth[t2$Method]; t2$condition <- key(t2$`Disease (SNAC-K)`)
t3$group <- grp(t3$Stratum); t3$method <- meth[t3$Method]
cnt <- mmn_counts_from_signature(t2, t3, cluster = "Cluster", condition = "condition",
                                 prev_k = "Prevalence in pattern (%)", prev_g = "Prevalence in stratum (%)",
                                 n_k = "Individuals (n)", group = "group", method = "method", burden = "Relative burden")
res <- mmnomen(cnt)
p <- res$patterns; pid <- paste(t3$group, t3$method, t3$Cluster, sep = "|"); i <- match(p$pattern_id, pid)
base <- sub(" \\[.*\\]$", "", p$name_en)
cat("specificity:", sum(tolower(p$specificity) == tolower(t3$Specificity[i])), "/ 80\n")
cat("pattern names:", sum(base == t3$`Pattern name (data-driven)`[i]), "/ 80\n")
cat("family of each pattern:", sum(p$family == t3$`Family / singular pattern`[i]), "/ 80\n")
pubfam <- read_excel(f, sheet = "Table 2", skip = 2)[, 1:2]; names(pubfam) <- c("code", "name")
ff <- res$families$families; ff$published <- pubfam$name[match(ff$code, pubfam$code)]
cat("family names:", sum(ff$name_en == ff$published, na.rm = TRUE), "/", nrow(ff), "\n")
print(ff[, c("code", "name_en", "published")], right = FALSE, row.names = FALSE)
d <- p[base != t3$`Pattern name (data-driven)`[i], ]
print(data.frame(pattern = d$pattern_id, mmnomen = sub(" \\[.*\\]$", "", d$name_en), published = t3$`Pattern name (data-driven)`[match(d$pattern_id, pid)]), right = FALSE, row.names = FALSE)
