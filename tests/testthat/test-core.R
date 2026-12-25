make_counts <- function() {
  set.seed(42)
  d <- mmn_dictionary_loxo()
  cond <- c("DIABETES", "HEART_FAILURE", "OBESITY", "HYPERTENSION", "DEMENTIA",
            "PARKINSON_AND_PARKINSONISM", "ASTHMA", "ALLERGY")
  n <- 3000
  X <- matrix(rbinom(n * length(cond), 1, 0.12), n, dimnames = list(NULL, cond))
  cl <- sample(c("A", "B", "C"), n, TRUE, prob = c(0.25, 0.15, 0.6))
  X[cl == "A", 1:4] <- rbinom(sum(cl == "A") * 4, 1, 0.6)
  X[cl == "B", 5:6] <- rbinom(sum(cl == "B") * 2, 1, 0.5)
  list(X = X, cl = cl)
}

test_that("counts from individual data are correct", {
  z <- make_counts()
  cnt <- mmn_counts_from_individual(z$X, z$cl)
  expect_s3_class(cnt, "mmn_counts")
  r <- cnt[cnt$cluster == "A" & cnt$condition == "DIABETES", ]
  expect_equal(r$n_dk, sum(z$X[z$cl == "A", "DIABETES"]))
  expect_equal(r$n_k, sum(z$cl == "A"))
  expect_equal(r$n_d, sum(z$X[, "DIABETES"]))
})

test_that("membership probabilities give expected counts", {
  z <- make_counts()
  P <- model.matrix(~ factor(z$cl) - 1); colnames(P) <- c("A", "B", "C")
  expect_equal(mmn_counts_from_individual(z$X, P)$n_dk,
               mmn_counts_from_individual(z$X, z$cl)$n_dk)
})

test_that("O/E and roles follow the definitions", {
  z <- make_counts()
  sig <- mmn_signature(mmn_counts_from_individual(z$X, z$cl))
  r <- sig[sig$cluster == "A" & sig$condition == "DIABETES", ]
  expect_equal(r$oe, r$prev_k / r$prev_g)
  expect_equal(r$role, "core")
  expect_true(all(sig$role[sig$cluster == "C"] == ""))
})

test_that("grammar uses compounds, specificity and burden", {
  z <- make_counts()
  res <- mmnomen(mmn_counts_from_individual(z$X, z$cl), families = FALSE)
  p <- res$patterns
  expect_match(p$name_en[p$cluster == "A"], "Cardiometabolic")
  expect_equal(p$name_en[p$cluster == "B"], "Neurological")
  expect_match(p$name_en[p$cluster == "C"], "non-specific", ignore.case = TRUE)
  expect_equal(p$specificity[p$cluster == "C"], "non-specific")
})

test_that("names do not depend on row order", {
  z <- make_counts()
  cnt <- mmn_counts_from_individual(z$X, z$cl)
  a <- mmnomen(cnt)$patterns
  cnt2 <- cnt[rev(seq_len(nrow(cnt))), ]; class(cnt2) <- class(cnt)
  b <- mmnomen(cnt2)$patterns
  expect_equal(a$name_en[order(a$pattern_id)], b$name_en[order(b$pattern_id)])
})

test_that("families group the same pattern found by two methods", {
  z <- make_counts()
  cl2 <- z$cl; flip <- sample(length(cl2), 100); cl2[flip] <- "C"
  cnt <- mmn_bind_counts(mmn_counts_from_individual(z$X, z$cl, method = "m1"),
                         mmn_counts_from_individual(z$X, cl2, method = "m2"))
  res <- mmnomen(cnt)
  m <- res$families$members
  fa <- m$family[m$pattern_id == "all|m1|A"]; fb <- m$family[m$pattern_id == "all|m2|A"]
  expect_equal(fa, fb)
  expect_equal(m$family[m$pattern_id == "all|m1|C"], 0L)
})

test_that("labels are read by meaning, not wording", {
  d <- mmn_dictionary_loxo()
  expect_equal(as.vector(mmn_read_label("Cardiometabolic pattern", d)[[1]]), c("MET", "CV"))
  expect_equal(mmn_label_equivalence("Cardiomteabolic pattern", "Metabolic cardiovascular", d), "equivalent")
  expect_equal(mmn_label_equivalence("Cardiometabólico (c1)", "Cardiometabolic pattern", d), "equivalent")
  expect_equal(mmn_label_equivalence("Multisistémico", "Neurodegenerative pattern", d), "uninformative")
  expect_equal(mmn_label_equivalence("Non-specific", "Cardiovascular", d), "different")
  expect_equal(mmn_label_equivalence("Low-burden non-specific", "Non-specific", d), "equivalent")
  expect_equal(mmn_label_equivalence("Non-specific", "Endocrine-metabolic (low specificity)", d), "partial")
})

test_that("audit flags synonymy and homonymy", {
  ov <- data.frame(a = c("p1", "p1"), b = c("p2", "p3"), jaccard = c(0.8, 0.02))
  lab <- c(p1 = "Cardiometabolic", p2 = "Respiratory", p3 = "Cardiometabolic")
  au <- mmn_audit(ov, lab)
  expect_equal(au$flag, c("synonymy", "homonymy"))
})

test_that("overlap computes Jaccard of individuals", {
  o <- mmn_overlap(c(1, 1, 2, 2), c("a", "a", "a", "b"))
  expect_equal(o$jaccard[o$a == "1" & o$b == "a"], 2 / 3)
})

test_that("dictionary validation catches undefined domains", {
  expect_error(mmn_dictionary(data.frame(condition = "x", domain = "ZZZ"),
                              data.frame(domain = "CV", term_en = "C", term_es = "C", abbr = "CV")),
               "undefined domains")
  z <- make_counts()
  X <- cbind(z$X, NEWCOND = 0)
  expect_error(mmn_signature(mmn_counts_from_individual(X, z$cl)), "not in the dictionary")
})

test_that("weighted overlap and crosswalk agree with person-level overlap", {
  a <- c(1, 1, 1, 2, 2); b <- c("x", "x", "y", "y", "y")
  o1 <- mmn_overlap(a, b)
  o2 <- mmn_overlap(c(1, 1, 2), c("x", "y", "y"), weights = c(2, 1, 2))
  expect_equal(o1$jaccard, o2$jaccard)
  cw <- data.frame(n = c(2, 1, 2), M1 = c(1, 1, 2), M2 = c("x", "y", "y"))
  o3 <- mmn_overlap_crosswalk(cw, c("M1", "M2"), n = "n", group = "g")
  expect_equal(o3$jaccard, o1$jaccard)
  expect_equal(o3$a[1], "g|M1|1")
})

test_that("shipped LOXO data reproduce the case study", {
  cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
  res <- mmnomen(cnt)
  expect_equal(nrow(res$patterns), 80)
  expect_equal(nrow(res$families$families), 9)
  lab <- setNames(res$patterns$family_name_en, res$patterns$pattern_id)
  s <- summary(mmn_audit(loxo_overlap, lab))
  expect_equal(c(s$synonymy, s$homonymy), c(2, 0))
  ex <- summary(mmn_audit(loxo_overlap, setNames(loxo_expert_labels$label, loxo_expert_labels$pattern_id)))
  expect_equal(c(ex$synonymy, ex$homonymy), c(28, 16))
})

test_that("simulation returns a cohort with the requested size", {
  cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
  sim <- mmn_simulate(cnt, 500, "W70-79", "LCA", seed = 1)
  expect_equal(nrow(sim$conditions), 500)
  expect_length(sim$cluster, 500)
})

test_that("manual reassignments change membership, never names", {
  cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
  r0 <- mmnomen(cnt)
  m0 <- r0$families$members
  id <- m0$pattern_id[m0$family_code == "PS-03"]
  ov <- data.frame(pattern_id = id, family = "MF04", reason = "clinical review")
  r1 <- mmnomen(cnt, overrides = ov)
  expect_equal(r1$families$families$name_en, r0$families$families$name_en)
  expect_equal(r1$families$families$code, r0$families$families$code)
  p <- r1$patterns[r1$patterns$pattern_id == id, ]
  expect_equal(p$family, "MF04"); expect_equal(p$family_auto, "PS-03")
  expect_false(p$core_member)
  expect_match(p$reassignment, "reassigned from PS-03 to MF04")
  f <- r1$families$families
  expect_equal(f$n_final[f$code == "MF04"], 3); expect_equal(f$n_final[f$code == "PS-03"], 0)
  expect_error(mmnomen(cnt, overrides = data.frame(pattern_id = id, family = "MF99", reason = "x")),
               "Unknown target")
})

test_that("weighted rows give the same counts as expanded individuals", {
  X <- matrix(c(1, 0, 1, 1, 0, 1), 3, dimnames = list(NULL, c("DIABETES", "OBESITY")))
  w <- c(5, 2, 3); cl <- c("A", "B", "A")
  a <- mmn_counts_from_individual(X, cl, weights = w)
  b <- mmn_counts_from_individual(X[rep(1:3, w), ], cl[rep(1:3, w)])
  expect_equal(a$n_dk, b$n_dk); expect_equal(a$N, b$N); expect_equal(a$n_d, b$n_d)
})

test_that("app helpers suggest domains and extend the vocabulary", {
  d <- mmn_dictionary_loxo()
  s <- MMnomen:::.suggest_domains(c("Diabetes mellitus", "Bronchial asthma (adult)", "Hip fracture"), d)
  expect_equal(s$domain, c("MET", "RES", NA))
  d2 <- MMnomen:::.extend_dictionary(d, data.frame(condition = "Hip fracture", domain = "MSK"))
  expect_equal(d2$conditions$domain[d2$conditions$condition == "Hip fracture"], "MSK")
  expect_equal(nrow(d2$conditions), nrow(d$conditions) + 1)
})

test_that("the exported script rebuilds the same names", {
  skip_on_cran()
  tmp <- tempfile(); dir.create(tmp)
  cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
  d <- mmn_dictionary_loxo(); cfg <- mmn_config()
  res <- mmnomen(cnt, d, cfg)
  w <- function(x, f) utils::write.csv(x, file.path(tmp, f), row.names = FALSE)
  x <- as.data.frame(unclass(cnt)); x$pattern_id <- NULL; w(x, "counts.csv")
  w(d$conditions, "dictionary_conditions.csv"); w(d$domains, "dictionary_domains.csv")
  w(d$compounds, "dictionary_compounds.csv"); w(d$label_terms, "dictionary_label_terms.csv")
  writeLines(MMnomen:::.reproduce_script(unclass(cfg), FALSE, FALSE), file.path(tmp, "reproduce.R"))
  e <- new.env(); old <- setwd(tmp); on.exit(setwd(old))
  sys.source("reproduce.R", envir = e)
  expect_equal(e$res$patterns$name_en, res$patterns$name_en)
})

test_that("a signature table with sizes and burden recovers the pattern names", {
  cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
  ref <- mmnomen(cnt, families = FALSE)$patterns
  s <- as.data.frame(unclass(mmn_signature(cnt)))
  sig <- s[s$role != "", c("group", "method", "cluster", "condition", "prev_k", "prev_g")]
  pat <- data.frame(group = ref$group, method = ref$method, cluster = ref$cluster, n_k = ref$n_k, burden = ref$burden)
  c2 <- mmn_counts_from_signature(sig, pat, group = "group", method = "method", burden = "burden", percent = FALSE)
  r2 <- mmnomen(c2, families = FALSE)$patterns
  expect_equal(r2$name_en[match(ref$pattern_id, r2$pattern_id)], ref$name_en)
})

test_that("transitions and stability reproduce the single-method example", {
  cnt <- mmn_counts(loxo_lca_k$counts, group = "group", method = "method")
  res <- mmnomen(cnt)
  lab <- setNames(res$patterns$name_en, res$patterns$pattern_id)
  ov <- loxo_lca_k$overlap[loxo_lca_k$overlap$comparison != "k3 vs loxo", ]
  tr <- mmn_transitions(ov, lab)
  expect_s3_class(tr, "mmn_transitions")
  expect_equal(sum(tr$name == "renamed"), 2)
  expect_true(all(tr$change[tr$a == "M60-69|MMLCA_k3|3"] == "split"))
  st <- mmn_stability(loxo_lca_k$bootstrap, lab)
  expect_equal(st$pct_matched, c(100, 100, 100))
  expect_equal(st$pct_same_name, c(90, 95, 100))
  # the 3-class solution reproduces the original LOXO-MULTIPAP names
  au <- mmn_audit(loxo_lca_k$overlap[loxo_lca_k$overlap$comparison == "k3 vs loxo", ], lab)
  expect_equal(sum(au$zone == "same people" & au$equivalence == "equivalent"), 3)
})

test_that("bootstrap matches of the reference itself give full stability", {
  cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
  sim <- mmn_simulate(cnt, n = 2000, group = "W70-79", method = "LCA", seed = 3)
  m <- mmn_bootstrap_matches(sim$conditions, sim$cluster, cbind(sim$cluster, sim$cluster),
                             group = "W70-79", method = "LCA")
  expect_equal(nrow(m), 2 * length(unique(sim$cluster)))
  expect_true(all(m$jaccard == 1))
  ref <- mmnomen(mmn_counts_from_individual(sim$conditions, sim$cluster, rep("W70-79", 2000),
                                            method = "LCA"), families = FALSE)
  st <- mmn_stability(m, setNames(ref$patterns$name_en, ref$patterns$pattern_id))
  expect_true(all(st$pct_same_name == 100))
})

test_that("expert labels can be compared with the rule-based names", {
  res <- mmnomen(mmn_counts(loxo_counts, group = "group", method = "method"))
  experts <- setNames(loxo_expert_labels$label, loxo_expert_labels$pattern_id)
  cmp <- mmn_compare_labels(res, experts)
  expect_s3_class(cmp, "mmn_label_comparison")
  expect_equal(nrow(cmp), 80)
  ns <- cmp$specificity == "non-specific"
  expect_equal(sum(ns), 23)
  expect_equal(sum(cmp$issue == "clinical label on a non-specific pattern"), 21)
})

test_that("agreement between analysts is measured pattern by pattern", {
  toy <- data.frame(pattern_id = rep(c("p1", "p2"), each = 3), rater = rep(c("A", "B", "C"), 2),
                    label = c("Cardiometabolic", "Cardiovascular and diabetes", "Cardiometabolic",
                              "Respiratory", "Respiratory", "Musculoskeletal"))
  ag <- mmn_rater_agreement(toy)
  expect_equal(ag$by_pattern$all_equivalent, c(TRUE, FALSE))
  expect_equal(nrow(ag$pairs), 6)
  expect_equal(sum(ag$by_rater_pair$patterns), 6)
})

test_that("a crosswalk of combinations gives the same counts and overlap as individual rows", {
  cnt <- mmn_counts(loxo_counts, group = "group", method = "method")
  sim <- mmn_simulate(cnt, n = 3000, group = "W70-79", method = "LCA", seed = 4)
  X <- sim$conditions; key <- apply(X, 1, paste, collapse = "")
  alt <- ifelse(X[, 1] == 1, "1", "2")                 # a second, deterministic "method"
  cw <- unique(data.frame(Combination = key, LCA = sim$cluster, Alt = alt, stringsAsFactors = FALSE))
  cw <- cw[!duplicated(cw$Combination), ]
  keep <- key %in% cw$Combination & paste(key, sim$cluster) %in% paste(cw$Combination, cw$LCA)
  fq <- as.data.frame(table(Combination = key[keep]), stringsAsFactors = FALSE); names(fq)[2] <- "Frequency"
  x <- mmn_from_crosswalk(cw, c("LCA", "Alt"), colnames(X), frequencies = fq, group = "W70-79")
  direct <- mmn_counts_from_individual(X[keep, ], sim$cluster[keep], rep("W70-79", sum(keep)), method = "LCA")
  a <- as.data.frame(unclass(x$counts)); a <- a[a$method == "LCA", ]
  b <- as.data.frame(unclass(direct))
  m <- merge(a, b, by = c("cluster", "condition"))
  expect_equal(m$n_dk.x, m$n_dk.y)
  expect_equal(x$check$people, sum(keep))
  expect_true(all(c("n_shared", "jaccard") %in% names(x$overlap)))
})
