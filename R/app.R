#' Guided interface for naming multimorbidity patterns
#'
#' Opens a local Shiny app that walks through the procedure: load the data,
#' map the study's conditions to a vocabulary, set the rules, review names and
#' families (with recorded reassignments), audit names against shared people,
#' and export the results with an R script that reproduces them without the
#' app. The app runs on your own computer; nothing is uploaded anywhere, and
#' exports contain aggregated counts only.
#'
#' Needs the suggested packages shiny, bslib, DT and zip.
#'
#' @param ... Passed to [shiny::runApp()], e.g. `launch.browser = FALSE` or
#'   `port = 8080`.
#' @return Called for its side effect.
#' @examples
#' if (interactive()) run_app()
#' @export
run_app <- function(...) {
  need <- c("shiny", "bslib", "DT", "zip")
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("run_app() needs: ", paste(miss, collapse = ", "),
                         ". Install with install.packages(c(\"", paste(miss, collapse = "\", \""), "\")).",
                         call. = FALSE)
  shiny::runApp(shiny::shinyApp(.app_ui(), .app_server), ...)
}

# ---------------------------------------------------------------------------
# helpers used by the app (kept outside the server so they can be tested)

# Suggest a domain for conditions missing from a dictionary by approximate
# matching of their names to the dictionary's condition keys and labels.
.suggest_domains <- function(conditions, dict) {
  norm <- function(x) trimws(gsub("[^a-z0-9]+", " ", tolower(x)))
  keys <- c(dict$conditions$condition, dict$conditions$label_en, dict$conditions$label_es)
  dom <- rep(dict$conditions$domain, 3)
  ok <- !is.na(keys) & nzchar(keys); keys <- keys[ok]; dom <- dom[ok]
  kn <- norm(keys)
  out <- lapply(conditions, function(cn) {
    cn_n <- norm(cn)
    # whole-name distance, relative to the longer name
    full <- drop(utils::adist(cn_n, kn)) / pmax(nchar(cn_n), nchar(kn))
    # a dictionary name (5+ letters) found, almost exactly, inside the study's name
    part <- ifelse(nchar(kn) >= 5, drop(utils::adist(kn, cn_n, partial = TRUE)) / nchar(kn), Inf)
    score <- pmin(full, part + 0.05)
    i <- which.min(score)
    if (length(i) && score[i] <= 0.3) data.frame(condition = cn, domain = dom[i], matched = keys[i],
                                                 distance = round(score[i], 2), stringsAsFactors = FALSE)
    else data.frame(condition = cn, domain = NA_character_, matched = NA_character_,
                    distance = NA_real_, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# Dictionary extended with study-specific condition -> domain assignments
.extend_dictionary <- function(dict, extra) {
  extra <- extra[!is.na(extra$domain) & extra$domain != "", , drop = FALSE]
  if (!nrow(extra)) return(dict)
  add <- data.frame(condition = extra$condition, domain = extra$domain,
                    label_en = extra$condition, label_es = extra$condition, stringsAsFactors = FALSE)
  cond <- dict$conditions[intersect(names(dict$conditions), c("condition", "domain", "label_en", "label_es"))]
  mmn_dictionary(rbind(cond, add[names(cond)]), dict$domains, dict$compounds, dict$label_terms,
                 name = paste(dict$name, "+ study mapping"), version = dict$version)
}

# R script that reproduces an export without the app
.reproduce_script <- function(cfg, has_overrides, has_audit) {
  args <- vapply(names(cfg), function(n) paste0(n, " = ", paste(deparse(cfg[[n]]), collapse = "")), "")
  c("# Reproduces the names exported from MMnomen::run_app()",
    paste0("# MMnomen ", utils::packageVersion("MMnomen"), ", exported ", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "library(MMnomen)",
    "counts <- mmn_counts(read.csv(\"counts.csv\"), group = \"group\", method = \"method\")",
    "rd <- function(f) if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else NULL",
    "dict <- mmn_dictionary(rd(\"dictionary_conditions.csv\"), rd(\"dictionary_domains.csv\"),",
    "                       rd(\"dictionary_compounds.csv\"), rd(\"dictionary_label_terms.csv\"))",
    paste0("config <- mmn_config(", paste(args, collapse = ",\n                     "), ")"),
    if (has_overrides) "overrides <- read.csv(\"reassignments.csv\", stringsAsFactors = FALSE)" else "overrides <- NULL",
    "res <- mmnomen(counts, dict, config, overrides = overrides)",
    "res",
    "res$families",
    if (has_audit) c("overlap <- read.csv(\"overlap.csv\", stringsAsFactors = FALSE)",
                     "summary(mmn_audit(overlap, setNames(res$patterns$family_name_en, res$patterns$pattern_id), dict))")
    else NULL)
}

# ---------------------------------------------------------------------------

.app_ui <- function() {
  s <- shiny::tags
  num <- function(id, label, value, step) shiny::numericInput(id, label, value, step = step, width = "100%")
  bslib::page_navbar(
    id = "main",
    title = "MMnomen",
    fillable = FALSE,
    header = shiny::tags$style(shiny::HTML(
      "#explain, #audit_sum { font-size: 12px; white-space: pre; overflow-x: auto; max-height: 640px; }")),
    theme = bslib::bs_theme(version = 5, preset = "shiny"),
    window_title = "MMnomen \u00b7 naming multimorbidity patterns",
    bslib::nav_panel("1 Data",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 340,
          shiny::radioButtons("src", "Source", c(
            "Example: LOXO-MULTIPAP (aggregated)" = "demo",
            "Aggregated counts (CSV)" = "agg",
            "One row per person or per combination (CSV)" = "ind")),
          shiny::conditionalPanel("input.src != 'demo'",
            shiny::fileInput("file", "CSV file", accept = ".csv"),
            shiny::selectInput("sep", "Separator", c("Comma" = ",", "Semicolon" = ";", "Tab" = "\t"))),
          shiny::conditionalPanel("input.src == 'agg'",
            s$p(class = "small text-muted", "Columns: pattern, condition, N, n_k, n_d, n_dk; optionally group and method."),
            shiny::uiOutput("agg_cols")),
          shiny::conditionalPanel("input.src == 'ind'",
            s$p(class = "small text-muted", "0/1 columns for conditions, one column per clustering method with the pattern of each row; optionally a group column and a column with the number of people per row."),
            shiny::uiOutput("ind_cols")),
          shiny::actionButton("load", "Use these data", class = "btn-primary")),
        bslib::card(bslib::card_header("Data in use"), shiny::uiOutput("data_summary"),
                    DT::DTOutput("data_preview")))),
    bslib::nav_panel("2 Vocabulary",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 340,
          shiny::radioButtons("dict_src", "Vocabulary", c(
            "LOXO clinical domains (56 conditions, 14 domains)" = "clinical",
            "ICD-10 chapters" = "icd10_chapters",
            "My own (CSV files)" = "custom")),
          shiny::conditionalPanel("input.dict_src == 'custom'",
            shiny::fileInput("dict_cond", "Conditions: condition, domain [, label_en, label_es]", accept = ".csv"),
            shiny::fileInput("dict_dom", "Domains: domain, term_en, term_es, abbr", accept = ".csv"),
            shiny::fileInput("dict_cmp", "Compounds (optional): domains, term_en, term_es, abbr", accept = ".csv")),
          s$p(class = "small text-muted", "Conditions of your data that the vocabulary does not cover are listed on the right, with a suggested domain when a close name exists. Every assignment is exported with the results.")),
        bslib::card(bslib::card_header("Mapping of your conditions"), shiny::uiOutput("map_summary"),
                    shiny::uiOutput("map_ui")),
        bslib::card(bslib::card_header("Vocabulary in use"), DT::DTOutput("dict_tbl")))),
    bslib::nav_panel("3 Rules",
      bslib::layout_columns(col_widths = c(4, 4, 4),
        bslib::card(bslib::card_header("Signature conditions"),
          num("oe_core", "Core: minimum O/E", 2, 0.1), num("prev_core", "Core: minimum prevalence", 0.05, 0.01),
          num("oe_weak", "Secondary: minimum O/E", 1.5, 0.1), num("prev_weak", "Secondary: minimum prevalence", 0.10, 0.01),
          num("ci_level", "Confidence level", 0.95, 0.01)),
        bslib::card(bslib::card_header("Names"),
          num("cum_mass", "Domains named: cumulative weight", 0.75, 0.05), num("max_domains", "Maximum domains in a name", 3, 1),
          num("multi_hill", "Multisystem: minimum Hill number", 4, 0.5),
          num("burden_hi", "High burden: ratio \u2265", 1.5, 0.1), num("burden_lo", "Low burden: ratio \u2264", 0.8, 0.05)),
        bslib::card(bslib::card_header("Families"),
          num("fam_cos", "Minimum cosine similarity", 0.5, 0.05), num("core_silhouette", "Core member: minimum silhouette", 0.25, 0.05),
          s$p(class = "small text-muted", "Change a rule rather than individual results whenever you can: a rule applies to every pattern."),
          shiny::actionButton("run", "Name the patterns", class = "btn-primary btn-lg")))),
    bslib::nav_panel("4 Names",
      bslib::layout_columns(col_widths = c(7, 5),
        bslib::card(bslib::card_header("Patterns (select a row to see how its name was built)"), DT::DTOutput("names_tbl")),
        bslib::card(bslib::card_header("How the name was built"), shiny::verbatimTextOutput("explain")))),
    bslib::nav_panel("5 Families",
      bslib::card(bslib::card_header("Families"), DT::DTOutput("fam_tbl")),
      bslib::card(bslib::card_header("Reassign a pattern (exceptions only; codes and names stay rule-based)"),
        bslib::layout_columns(col_widths = c(4, 2, 4, 2),
          shiny::selectInput("ov_pattern", "Pattern", NULL), shiny::selectInput("ov_family", "To family", NULL),
          shiny::textInput("ov_reason", "Reason (required)"),
          s$div(style = "margin-top: 32px", shiny::actionButton("ov_add", "Reassign"))),
        DT::DTOutput("ov_tbl"), shiny::actionButton("ov_clear", "Remove all reassignments", class = "btn-sm"))),
    bslib::nav_panel("6 Audit",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 340,
          shiny::radioButtons("ov_src", "People shared by patterns",
                              c("From the data loaded (two or more methods)" = "data", "Upload overlap CSV" = "file")),
          shiny::conditionalPanel("input.ov_src == 'file'",
            shiny::fileInput("ov_file", "Columns a, b, jaccard (pattern ids as group|method|cluster)", accept = ".csv")),
          shiny::radioButtons("lab_src", "Names to audit", c("MMnomen family names" = "family",
                              "MMnomen pattern names" = "pattern", "My labels (CSV: pattern_id, label)" = "file")),
          shiny::conditionalPanel("input.lab_src == 'file'", shiny::fileInput("lab_file", NULL, accept = ".csv")),
          num("same", "Same people: Jaccard \u2265", 0.5, 0.05), num("distinct", "Distinct people: Jaccard <", 0.1, 0.05)),
        bslib::card(bslib::card_header("Do names follow the people?"), shiny::verbatimTextOutput("audit_sum"),
                    DT::DTOutput("audit_tbl")))),
    bslib::nav_panel("7 Export",
      bslib::card(bslib::card_header("Export"),
        s$p("A zip file with the names, families, signatures, vocabulary, rules, reassignments and audit, plus ",
            s$code("reproduce.R"), ", which rebuilds the same results with MMnomen functions, without the app. ",
            "Counts are aggregated; no row per person is exported."),
        shiny::downloadButton("export", "Download results (.zip)", class = "btn-primary"))),
    bslib::nav_spacer(),
    bslib::nav_item(s$span(class = "small text-muted", paste("MMnomen", utils::packageVersion("MMnomen"))))
  )
}

.app_server <- function(input, output, session) {
  rv <- shiny::reactiveValues(counts = NULL, overlap = NULL, res = NULL, overrides = NULL, mapping = NULL)
  csv <- function(f) utils::read.csv(f$datapath, sep = input$sep, stringsAsFactors = FALSE, check.names = FALSE)
  raw <- shiny::reactive({ shiny::req(input$file); csv(input$file) })

  output$agg_cols <- shiny::renderUI({
    shiny::req(input$src == "agg"); nm <- names(raw()); g <- function(x) if (x %in% nm) x else nm[1]
    shiny::tagList(
      shiny::selectInput("c_cluster", "Pattern", nm, g("cluster")), shiny::selectInput("c_condition", "Condition", nm, g("condition")),
      shiny::selectInput("c_N", "N", nm, g("N")), shiny::selectInput("c_nk", "n_k", nm, g("n_k")),
      shiny::selectInput("c_nd", "n_d", nm, g("n_d")), shiny::selectInput("c_ndk", "n_dk", nm, g("n_dk")),
      shiny::selectInput("c_group", "Group (optional)", c("(none)", nm), if ("group" %in% nm) "group" else "(none)"),
      shiny::selectInput("c_method", "Method (optional)", c("(none)", nm), if ("method" %in% nm) "method" else "(none)"))
  })
  output$ind_cols <- shiny::renderUI({
    shiny::req(input$src == "ind"); nm <- names(raw())
    bin <- nm[vapply(raw(), function(v) all(v %in% c(0, 1, NA)), logical(1))]
    shiny::tagList(
      shiny::selectizeInput("i_methods", "Pattern column(s), one per method", setdiff(nm, bin), multiple = TRUE),
      shiny::selectInput("i_group", "Group (optional)", c("(none)", setdiff(nm, bin))),
      shiny::selectInput("i_weight", "People per row (optional)", c("(none)", setdiff(nm, bin))),
      shiny::selectizeInput("i_cond", "Condition columns (0/1)", bin, bin, multiple = TRUE))
  })

  shiny::observeEvent(input$load, {
    out <- tryCatch({
      if (input$src == "demo") {
        env <- new.env(); utils::data("loxo_counts", "loxo_overlap", package = "MMnomen", envir = env)
        list(counts = mmn_counts(env$loxo_counts, group = "group", method = "method"), overlap = env$loxo_overlap)
      } else if (input$src == "agg") {
        x <- raw(); opt <- function(v) if (identical(v, "(none)")) NULL else v
        list(counts = mmn_counts(x, cluster = input$c_cluster, condition = input$c_condition, N = input$c_N,
                                 n_k = input$c_nk, n_d = input$c_nd, n_dk = input$c_ndk,
                                 group = opt(input$c_group), method = opt(input$c_method)), overlap = NULL)
      } else {
        x <- raw(); shiny::req(length(input$i_methods) > 0, length(input$i_cond) > 0)
        g <- if (input$i_group == "(none)") NULL else x[[input$i_group]]
        w <- if (input$i_weight == "(none)") NULL else x[[input$i_weight]]
        X <- as.matrix(x[input$i_cond])
        cl <- lapply(input$i_methods, function(m) mmn_counts_from_individual(X, x[[m]], g, method = m, weights = w))
        ov <- NULL
        if (length(input$i_methods) > 1) {
          gg <- if (is.null(g)) rep("all", nrow(x)) else as.character(g)
          cw <- data.frame(x[input$i_methods], grp = gg, check.names = FALSE)
          if (!is.null(w)) cw$n_people <- w
          ov <- mmn_overlap_crosswalk(cw, input$i_methods, n = if (is.null(w)) NULL else "n_people", group = "grp")
        }
        list(counts = do.call(mmn_bind_counts, cl), overlap = ov)
      }
    }, error = function(e) { shiny::showNotification(conditionMessage(e), type = "error", duration = 10); NULL })
    if (is.null(out)) return()
    rv$counts <- out$counts; rv$overlap <- out$overlap; rv$res <- NULL; rv$overrides <- NULL
    shiny::showNotification("Data loaded. Next: check the vocabulary.", type = "message")
  })

  output$data_summary <- shiny::renderUI({
    if (is.null(rv$counts)) return(shiny::tags$p(class = "text-muted", "No data yet: choose a source and press \u201cUse these data\u201d."))
    x <- rv$counts
    shiny::tags$p(sprintf("%d patterns, %d conditions, %d group(s), %d method(s)%s.",
                          length(unique(x$pattern_id)), length(unique(x$condition)), length(unique(x$group)),
                          length(unique(x$method)),
                          if (is.null(rv$overlap)) "; no overlap between methods for the audit" else
                            sprintf("; %d pattern pairs with shared people for the audit", nrow(rv$overlap))))
  })
  output$data_preview <- DT::renderDT({
    shiny::req(rv$counts)
    DT::datatable(utils::head(as.data.frame(unclass(rv$counts)), 500), rownames = FALSE,
                  options = list(pageLength = 8, scrollX = TRUE))
  })

  base_dict <- shiny::reactive({
    if (input$dict_src != "custom") return(mmn_dictionary_loxo(input$dict_src))
    shiny::req(input$dict_cond, input$dict_dom)
    rd <- function(f) utils::read.csv(f$datapath, stringsAsFactors = FALSE)
    tryCatch(mmn_dictionary(rd(input$dict_cond), rd(input$dict_dom),
                            if (is.null(input$dict_cmp)) NULL else rd(input$dict_cmp),
                            mmn_dictionary_loxo()$label_terms, name = "custom"),
             error = function(e) { shiny::showNotification(conditionMessage(e), type = "error"); NULL })
  })
  unmapped <- shiny::reactive({ shiny::req(rv$counts, base_dict()); mmn_unmapped(base_dict(), rv$counts$condition) })

  output$map_summary <- shiny::renderUI({
    shiny::req(rv$counts, base_dict()); u <- unmapped(); n <- length(unique(rv$counts$condition))
    shiny::tags$p(if (!length(u)) sprintf("All %d conditions are covered by the vocabulary.", n)
                  else sprintf("%d of %d conditions are not in the vocabulary. Assign a domain to each, or leave it empty to drop the condition.", length(u), n))
  })
  output$map_ui <- shiny::renderUI({
    u <- unmapped(); if (!length(u)) return(NULL)
    sg <- .suggest_domains(u, base_dict()); doms <- base_dict()$domains
    ch <- c("(drop)" = "", stats::setNames(doms$domain, paste(doms$domain, "\u2013", doms$term_en)))
    shiny::tagList(lapply(seq_along(u), function(i)
      bslib::layout_columns(col_widths = c(5, 4, 3),
        shiny::tags$div(style = "padding-top: 8px", shiny::tags$b(u[i])),
        shiny::selectInput(paste0("map_", i), NULL, ch, if (is.na(sg$domain[i])) "" else sg$domain[i]),
        shiny::tags$div(class = "small text-muted", style = "padding-top: 8px",
                        if (is.na(sg$matched[i])) "no close name" else paste("suggested from", sg$matched[i])))))
  })
  dict <- shiny::reactive({
    d <- base_dict(); u <- unmapped(); if (!length(u)) return(d)
    dom <- vapply(seq_along(u), function(i) { v <- input[[paste0("map_", i)]]; if (is.null(v)) "" else v }, "")
    rv$mapping <- data.frame(condition = u, domain = dom, stringsAsFactors = FALSE)
    .extend_dictionary(d, rv$mapping)
  })

  output$dict_tbl <- DT::renderDT({
    d <- dict(); shiny::req(d)
    x <- merge(d$conditions[c("condition", "label_en", "domain")], d$domains[c("domain", "term_en")], by = "domain")
    x <- x[order(x$domain, x$condition), c("domain", "term_en", "condition", "label_en")]
    if (!is.null(rv$counts)) x$in_your_data <- ifelse(x$condition %in% rv$counts$condition, "yes", "")
    DT::datatable(x, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })

  cfg <- shiny::reactive(mmn_config(
    oe_core = input$oe_core, prev_core = input$prev_core, oe_weak = input$oe_weak, prev_weak = input$prev_weak,
    ci_level = input$ci_level, cum_mass = input$cum_mass, max_domains = input$max_domains,
    multi_hill = input$multi_hill, burden_hi = input$burden_hi, burden_lo = input$burden_lo,
    fam_cos = input$fam_cos, core_silhouette = input$core_silhouette))

  run_naming <- function() {
    shiny::req(rv$counts)
    rv$res <- tryCatch(
      shiny::withProgress(message = "Naming patterns", {
        suppressWarnings(mmnomen(rv$counts, dict(), cfg(), overrides = rv$overrides, unmapped = "drop"))
      }),
      error = function(e) { shiny::showNotification(conditionMessage(e), type = "error", duration = 10); NULL })
  }
  shiny::observeEvent(input$run, {
    run_naming()
    if (!is.null(rv$res)) bslib::nav_select("main", "4 Names", session)
  })

  pat_tbl <- shiny::reactive({
    shiny::req(rv$res); p <- rv$res$patterns
    data.frame(pattern = p$pattern_id, share = round(100 * p$share, 1), specificity = p$specificity,
               name = p$name_en, family = p$family, family_name = p$family_name_en, stringsAsFactors = FALSE)
  })
  output$names_tbl <- DT::renderDT(DT::datatable(pat_tbl(), rownames = FALSE, selection = "single",
    colnames = c("Pattern", "% of group", "Specificity", "Name", "Family", "Family name"),
    options = list(pageLength = 12, scrollX = TRUE)))
  output$explain <- shiny::renderText({
    shiny::req(rv$res); i <- input$names_tbl_rows_selected
    if (!length(i)) return("Select a pattern in the table.")
    paste(utils::capture.output(mmn_explain(rv$res, pat_tbl()$pattern[i])), collapse = "\n")
  })

  output$fam_tbl <- DT::renderDT({
    shiny::req(rv$res); f <- rv$res$families$families
    cols <- intersect(c("code", "tier", "n_patterns", "n_final", "n_groups", "n_methods", "name_en", "signature"), names(f))
    DT::datatable(f[cols], rownames = FALSE, options = list(dom = "t", pageLength = 50, scrollX = TRUE))
  })
  shiny::observe({
    shiny::req(rv$res)
    shiny::updateSelectInput(session, "ov_pattern", choices = rv$res$patterns$pattern_id)
    shiny::updateSelectInput(session, "ov_family", choices = rv$res$families$families$code)
  })
  shiny::observeEvent(input$ov_add, {
    if (!nzchar(trimws(input$ov_reason))) {
      shiny::showNotification("Give a reason: it is kept with the results.", type = "warning"); return()
    }
    new <- data.frame(pattern_id = input$ov_pattern, family = input$ov_family, reason = input$ov_reason,
                      stringsAsFactors = FALSE)
    old <- rv$overrides
    rv$overrides <- rbind(if (!is.null(old)) old[old$pattern_id != new$pattern_id, , drop = FALSE], new)
    run_naming()
  })
  shiny::observeEvent(input$ov_clear, { rv$overrides <- NULL; run_naming() })
  output$ov_tbl <- DT::renderDT({
    shiny::req(rv$res); m <- rv$res$families$members; m <- m[!is.na(m$reassignment), , drop = FALSE]
    DT::datatable(m[c("pattern_id", "family_code_auto", "family_code", "reassignment")], rownames = FALSE,
                  colnames = c("Pattern", "Rule-based family", "Final family", "Reassignment"),
                  options = list(dom = "t"))
  })

  audit <- shiny::reactive({
    shiny::req(rv$res)
    ov <- if (input$ov_src == "file") { shiny::req(input$ov_file); utils::read.csv(input$ov_file$datapath, stringsAsFactors = FALSE) } else rv$overlap
    shiny::validate(shiny::need(!is.null(ov), "No overlap between methods: load individual data with two or more pattern columns, or upload an overlap file."))
    p <- rv$res$patterns
    lab <- switch(input$lab_src,
      family = stats::setNames(p$family_name_en, p$pattern_id),
      pattern = stats::setNames(sub(" \\[.*\\]$", "", p$name_en), p$pattern_id),
      file = { shiny::req(input$lab_file); l <- utils::read.csv(input$lab_file$datapath, stringsAsFactors = FALSE)
               stats::setNames(l$label, l$pattern_id) })
    tryCatch(mmn_audit(ov, lab, dict(), same = input$same, distinct = input$distinct),
             error = function(e) shiny::validate(shiny::need(FALSE, conditionMessage(e))))
  })
  output$audit_sum <- shiny::renderText(paste(utils::capture.output(print(summary(audit()))), collapse = "\n"))
  output$audit_tbl <- DT::renderDT({
    a <- as.data.frame(unclass(audit()))
    a$jaccard <- round(a$jaccard, 3)
    DT::datatable(a[c("a", "b", "jaccard", "zone", "label_a", "label_b", "equivalence", "flag")], rownames = FALSE,
                  options = list(pageLength = 10, scrollX = TRUE))
  })

  output$export <- shiny::downloadHandler(
    filename = function() paste0("mmnomen_results_", format(Sys.Date()), ".zip"),
    content = function(file) {
      shiny::req(rv$res); res <- rv$res; d <- dict()
      tmp <- file.path(tempdir(), paste0("mmnomen_", as.integer(Sys.time())))
      dir.create(tmp, showWarnings = FALSE)
      w <- function(x, f) utils::write.csv(x, file.path(tmp, f), row.names = FALSE)
      cnt <- as.data.frame(unclass(rv$counts)); cnt$pattern_id <- NULL
      w(cnt[cnt$condition %in% d$conditions$condition, ], "counts.csv")
      w(as.data.frame(unclass(res$patterns)), "names.csv")
      w(res$families$families, "families.csv")
      w(as.data.frame(unclass(res$signature)), "signatures.csv")
      w(d$conditions, "dictionary_conditions.csv"); w(d$domains, "dictionary_domains.csv")
      w(d$compounds, "dictionary_compounds.csv")
      if (!is.null(d$label_terms)) w(d$label_terms, "dictionary_label_terms.csv")
      if (!is.null(rv$mapping)) w(rv$mapping, "study_mapping.csv")
      if (!is.null(rv$overrides)) w(rv$overrides, "reassignments.csv")
      has_audit <- !is.null(rv$overlap) || (input$ov_src == "file" && !is.null(input$ov_file))
      if (has_audit) {
        ov <- if (input$ov_src == "file") utils::read.csv(input$ov_file$datapath, stringsAsFactors = FALSE) else rv$overlap
        w(ov, "overlap.csv")
        a <- try(audit(), silent = TRUE); if (!inherits(a, "try-error")) w(as.data.frame(unclass(a)), "audit_pairs.csv")
      }
      writeLines(.reproduce_script(unclass(cfg()), !is.null(rv$overrides), has_audit), file.path(tmp, "reproduce.R"))
      zip::zipr(file, list.files(tmp, full.names = TRUE))
    })
}
