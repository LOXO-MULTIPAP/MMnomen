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
  old <- options(shiny.maxRequestSize = 1024^3); on.exit(options(old))   # crosswalks can be large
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
.reproduce_script <- function(cfg, has_overrides, has_audit, labels = "pattern") {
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
                     switch(labels,
                       pattern = "lab <- setNames(res$patterns$name_en, res$patterns$pattern_id)",
                       family = "lab <- setNames(res$patterns$family_name_en, res$patterns$pattern_id)",
                       file = c("l <- read.csv(\"audited_labels.csv\", stringsAsFactors = FALSE)",
                                "lab <- setNames(l$label, l$pattern_id)")),
                     "summary(mmn_audit(overlap, lab, dict))")
    else NULL)
}

# Definitions shown when hovering over a term in the app (see also
# Supplementary Table S1 of the article).
.app_glossary <- function() list(
  src = "MMnomen needs four counts per pattern and condition to name patterns, and the people patterns share to audit names. Counts per pattern and condition give the first. Rows per person, or per combination of conditions with its number of people, and one column per method with the pattern assigned, give both.",
  dict_src = "The vocabulary maps each condition to one clinical domain and gives the terms used in names. It is an input: use the case-study vocabulary or your own.",
  oe_core = "O/E = prevalence of the condition in the pattern / prevalence in its reference population. A core condition has O/E at least this value, prevalence at least the core minimum, and a lower confidence limit above 1.",
  prev_core = "Minimum share of the pattern's people with the condition for it to be a core condition (0.05 = 5%).",
  oe_weak = "A secondary condition has O/E between this value and the core minimum, prevalence at least the secondary minimum, and a lower confidence limit above 1.",
  prev_weak = "Minimum prevalence in the pattern for a secondary condition (0.10 = 10%).",
  ci_level = "Confidence level of the interval of O/E, exp(log O/E \u00b1 z / \u221an_dk). Its lower limit must exceed 1.",
  cum_mass = "Each signature condition adds its log2 O/E to its domain. Domains are named from the heaviest down until their share of the total weight reaches this value.",
  max_domains = "Maximum number of domains (or compound terms) in a name.",
  multi_hill = "Hill number = effective number of domains over which the weight is spread. When it reaches this value the name adds 'multisystem': the pattern draws on more domains than a name can list.",
  burden_hi = "Relative burden = mean number of conditions in the pattern / in its reference population. At or above this value the name starts with 'High-burden'.",
  burden_lo = "At or below this relative burden the name starts with 'Low-burden'.",
  fam_cos = "Patterns are compared by the cosine of their signature profiles: which conditions are elevated and in what proportion, not how large the ratios are. Families are formed by average-linkage clustering cut at this similarity.",
  core_silhouette = "Silhouette = how much better a pattern fits its family than the nearest other family (\u22121 to 1). Members at or above this value are core members, and only core members shape the family name.",
  ov_src = "People shared by two patterns of different methods in the same group, summarised by the Jaccard index: people in both / people in either.",
  lab_src = "Pattern names are built one pattern at a time, as experts label them: the fair comparison with expert labels. Family names give one name to similar patterns across methods and groups. Your labels are those loaded in tab 6.",
  same = "Pairs sharing at least this Jaccard index describe the same people and should carry equivalent names; when they do not, the pair is a synonymy.",
  distinct = "Pairs below this Jaccard index describe different people and should carry different names; when their names are equivalent, the pair is a homonymy.",
  group = "Reference population in which the clustering was run (e.g. a sex\u2013age group). Expected values refer to it.",
  method = "Clustering method that produced the pattern.",
  cluster = "Number of the cluster within its method and group.",
  condition = "Chronic condition, as named in the data.",
  N = "People in the reference population.",
  n_k = "People in the pattern.",
  n_d = "People with the condition in the reference population.",
  n_dk = "People with the condition in the pattern.",
  pattern_id = "Identifier of the pattern: group|method|cluster.",
  domain = "Clinical domain of the vocabulary.",
  term_en = "Term used for the domain in names.",
  label_en = "Short label of the condition.",
  in_your_data = "Whether the condition appears in the data loaded.",
  share = "Share of the reference population in the pattern (%).",
  specificity = "Specific: at least one core condition. Low specificity: secondary conditions only. Non-specific: no condition clearly over-represented.",
  name = "Name built by the grammar for this pattern alone. Tracers in brackets are added only when two patterns of the same group get the same name.",
  family = "Family number. Family 0 holds the non-specific patterns.",
  family_name = "Name of the family, built with the same grammar from the centroid of its core members.",
  code = "Family code: MF00, MF01... for families found in several groups or methods; PS-01... for singular patterns.",
  tier = "Common: in every group and method. Partial: in at least two groups or methods. Singular: one pattern.",
  n_patterns = "Patterns in the family under the rules.",
  n_final = "Patterns in the family after reassignments.",
  n_groups = "Reference populations in which the family appears.",
  n_methods = "Methods in which the family appears.",
  signature = "Conditions that define the family, by relevance.",
  a = "First pattern of the pair.", b = "Second pattern of the pair.",
  jaccard = "People in both patterns / people in either (0 = nobody shared, 1 = the same people).",
  zone = "Same people (Jaccard \u2265 upper threshold), distinct people (< lower threshold) or intermediate (not judged).",
  label_a = "Name of the first pattern.", label_b = "Name of the second pattern.",
  equivalence = "Comparison of the domains the two names refer to: equivalent, partial (some domain shared), different (none shared) or uninformative (a name with no domain).",
  flag = "Synonymy: same people, names not equivalent. Homonymy: different people, equivalent names.",
  nested = "Tick when the patterns are solutions of one method with different numbers of classes (e.g. LCA with 3, 4 and 5 classes, loaded as methods LCA_k3, LCA_k4...). The audit then shows what happens to each class when classes are added. Use pattern names: classes into which a class splits often share its family name.",
  name_a = "Name of the class in the solution with fewer classes.",
  name_b = "Name of the class that receives its people.",
  n_shared = "People in both classes.",
  share_of_a = "Share of the people of the first class that go to this class.",
  change = "Kept: the main destination holds the same people (Jaccard \u2265 upper threshold). Split: its people divide between two or more classes. Dispersed: neither.",
  lab_input = "Labels given by hand to the patterns, one per pattern, or one per pattern and analyst (column rater). They are compared with the rule-based names, audited against the people patterns share (tab 7) and, with several analysts, compared with each other.",
  label = "Label given by the analyst, as written.",
  label_domains = "Clinical domains read in the label by the reading rules of the vocabulary. If a reading is wrong, the rules can be changed.",
  signature_domains = "Domains of the conditions over-represented in the pattern (its signature).",
  lead_domain = "Domain with most weight in the signature.",
  issue = "Main difference between the label and the data: a clinical label on a non-specific pattern; a non-specific label on a pattern with a signature; a label with no domain; a label that omits the leading domain; or a label that names domains outside the signature.",
  rater_a = "First analyst of the pair.", rater_b = "Second analyst of the pair.",
  cw_order = "Which condition each position of the key stands for. LOXO-MULTIPAP keys follow the alphabetical order of the condition names (without prostate diseases in women, whose keys have one position less). Check the prevalences in the Data tab against your own tables.",
  tr_name = "For a kept class: same name, or renamed (same people, different name: a synonymy)."
)

# A label followed by an (i) icon that shows its definition on hover
.tip <- function(label, key) {
  txt <- .app_glossary()[[key]]
  if (is.null(txt)) return(label)
  shiny::tags$span(label, " ", bslib::tooltip(
    shiny::tags$span(class = "text-primary", style = "cursor: help;", "\u24d8"), txt, placement = "right"))
}

# A DT table whose column headers show their definition on hover
.dt <- function(x, colnames = names(x), keys = names(x), ...) {
  g <- .app_glossary()
  th <- lapply(seq_along(colnames), function(i) {
    t <- g[[keys[i]]]
    if (is.null(t)) shiny::tags$th(colnames[i])
    else shiny::tags$th(title = t, style = "cursor: help; text-decoration: underline dotted;", colnames[i])
  })
  DT::datatable(x, rownames = FALSE, container = shiny::tags$table(class = "display",
                shiny::tags$thead(shiny::tags$tr(th))), ...)
}

# ---------------------------------------------------------------------------

.app_ui <- function() {
  s <- shiny::tags
  num <- function(id, label, value, step) shiny::numericInput(id, .tip(label, id), value, step = step, width = "100%")
  bslib::page_navbar(
    id = "main",
    title = "MMnomen",
    fillable = FALSE,
    header = shiny::tagList(
      shiny::tags$style(shiny::HTML(
        "#explain, #audit_sum { font-size: 12px; white-space: pre; overflow-x: auto; max-height: 640px; }")),
      s$div(style = "display: flex; gap: 14px; align-items: center; padding: 8px 16px; border-bottom: 1px solid #e5e5e5;",
            shiny::actionButton("run", "Name the patterns", class = "btn-primary btn-sm"),
            shiny::uiOutput("status_text", inline = TRUE))),
    theme = bslib::bs_theme(version = 5, preset = "shiny"),
    window_title = "MMnomen \u00b7 naming multimorbidity patterns",
    bslib::nav_panel("1 Data",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 340,
          shiny::radioButtons("src", .tip("What table do you have?", "src"), c(
            "Example: LOXO-MULTIPAP, three methods" = "demo",
            "Example: one method, 3 to 5 latent classes" = "demo_k",
            "Counts per pattern and condition" = "agg",
            "One row per person, or per combination of conditions" = "ind")),
          shiny::conditionalPanel("input.src == 'agg' || input.src == 'ind'",
            shiny::fileInput("file", "CSV file", accept = ".csv"),
            shiny::selectInput("sep", "Separator", c("Comma" = ",", "Semicolon" = ";", "Tab" = "\t"))),
          shiny::conditionalPanel("input.src == 'agg'",
            s$p(class = "small text-muted", "Columns: pattern, condition, N, n_k, n_d, n_dk; optionally group and method. ",
                "Enough to name the patterns; the audit also needs the people patterns share."),
            shiny::uiOutput("agg_cols")),
          shiny::conditionalPanel("input.src == 'ind'",
            s$p(class = "small text-muted", "Conditions as 0/1 columns, or as one key of 0s and 1s (\u201c0100\u20261\u201d) per combination; ",
                "one column per method with the pattern of each row; and, for combinations, the number of people with each, ",
                "here or in a separate frequency file. The format is detected. Everything stays on your computer."),
            shiny::uiOutput("ind_cols"),
            shiny::conditionalPanel("output.has_key",
              shiny::fileInput("fq_file", "Frequencies CSV (key and number of people), if not in the file above", accept = ".csv"),
              shiny::uiOutput("fq_cols"),
              shiny::radioButtons("cw_order", .tip("Condition of each position of the key", "cw_order"),
                                  c("Alphabetical order of the vocabulary's conditions" = "alpha", "Upload the order (CSV, one column)" = "file")),
              shiny::conditionalPanel("input.cw_order == 'file'", shiny::fileInput("cw_order_file", NULL, accept = ".csv")),
              shiny::textInput("cw_group", .tip("Group of these data", "group"), "all"))),
          shiny::actionButton("load", "Use these data", class = "btn-primary")),
        bslib::card(bslib::card_header("Data in use"), shiny::uiOutput("data_summary"),
                    DT::DTOutput("data_preview")))),
    bslib::nav_panel("2 Vocabulary",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 340,
          shiny::radioButtons("dict_src", .tip("Vocabulary", "dict_src"), c(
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
          s$p(class = "small", "Hover over \u24d8 for the definition of each rule. After changing a rule, press ",
              s$b("Name the patterns"), " at the top of the page.")))),
    bslib::nav_panel("4 Names",
      bslib::layout_columns(col_widths = c(7, 5),
        bslib::card(bslib::card_header("Patterns (select a row to see how its name was built)"), shiny::uiOutput("names_note"), DT::DTOutput("names_tbl")),
        bslib::card(bslib::card_header("How the name was built"), shiny::verbatimTextOutput("explain")))),
    bslib::nav_panel("5 Families",
      bslib::card(bslib::card_header("Families"), shiny::uiOutput("fam_note"), DT::DTOutput("fam_tbl")),
      bslib::card(bslib::card_header("Reassign a pattern (exceptions only; codes and names stay rule-based)"),
        bslib::layout_columns(col_widths = c(4, 2, 4, 2),
          shiny::selectInput("ov_pattern", "Pattern", NULL), shiny::selectInput("ov_family", "To family", NULL),
          shiny::textInput("ov_reason", "Reason (required)"),
          s$div(style = "margin-top: 32px", shiny::actionButton("ov_add", "Reassign"))),
        DT::DTOutput("ov_tbl"), shiny::actionButton("ov_clear", "Remove all reassignments", class = "btn-sm"))),
    bslib::nav_panel("6 Your labels",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 340,
          shiny::radioButtons("lab_in", .tip("Labels given by hand", "lab_input"),
                              c("Example: LOXO-MULTIPAP expert labels" = "demo",
                                "Upload CSV: pattern_id, label [, rater]" = "file")),
          shiny::conditionalPanel("input.lab_in == 'file'", shiny::fileInput("lab_file", NULL, accept = ".csv")),
          shiny::downloadButton("lab_template", "Template with your pattern ids", class = "btn-sm"),
          shiny::uiOutput("rater_ui"),
          s$p(class = "small text-muted", "You do not need to use the rule-based names: MMnomen can check your own labels. ",
              "Each label is read into the clinical domains it refers to; check the reading in the column ", s$em("label_domains"), ".")),
        bslib::card(bslib::card_header("Your labels next to the rule-based names"), shiny::uiOutput("lab_note"),
                    shiny::verbatimTextOutput("lab_sum"), DT::DTOutput("lab_tbl")),
        shiny::conditionalPanel("output.has_raters",
          bslib::card(bslib::card_header("Agreement between analysts"),
            s$p(class = "small", "Two labels agree when they refer to largely the same clinical domains, whatever the wording or language."),
            shiny::verbatimTextOutput("agree_sum"), DT::DTOutput("agree_tbl"))))),
    bslib::nav_panel("7 Audit",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 340,
          shiny::radioButtons("ov_src", .tip("People shared by patterns", "ov_src"),
                              c("From the data loaded (two or more methods)" = "data", "Upload overlap CSV" = "file")),
          shiny::conditionalPanel("input.ov_src == 'file'",
            shiny::fileInput("ov_file", "Columns a, b, jaccard (pattern ids as group|method|cluster)", accept = ".csv")),
          shiny::radioButtons("lab_src", .tip("Names to audit", "lab_src"), c("MMnomen pattern names" = "pattern",
                              "MMnomen family names" = "family", "Your labels (tab 6)" = "file")),
          num("same", "Same people: Jaccard \u2265", 0.5, 0.05), num("distinct", "Distinct people: Jaccard <", 0.1, 0.05),
          shiny::checkboxInput("nested", .tip("Solutions of one method with different numbers of classes", "nested"), FALSE)),
        bslib::card(bslib::card_header("How to read the audit"),
          s$p("Each pair is two patterns found by different methods in the same group. ",
              s$b("Jaccard"), " = people in both patterns / people in either. Pairs are sorted into zones:"),
          s$ul(s$li(s$b("Same people"), " (Jaccard \u2265 upper threshold): their names should be equivalent. If not, the pair is a ",
                    s$b("synonymy"), ": readers would think they are different groups."),
               s$li(s$b("Distinct people"), " (Jaccard < lower threshold): their names should differ. If they are equivalent, the pair is a ",
                    s$b("homonymy"), ": readers would think they are the same group."),
               s$li(s$b("Intermediate"), ": not judged.")),
          s$p("Names are compared by the clinical domains they refer to, so wording and language do not matter. ",
              "In the summary, rows are zones and columns compare the names: synonymies are the ", s$em("same people"),
              " row outside the ", s$em("equivalent"), " column; homonymies are the ", s$em("equivalent"),
              " cell of the ", s$em("distinct people"), " row.")),
        shiny::conditionalPanel("input.nested",
          bslib::card(bslib::card_header("What happens to each class when classes are added"),
            s$p(class = "small", "For each class of the solution with fewer classes, the classes that receive at least 10% of its people. ",
                s$b("Kept"), ": its main destination holds the same people. ", s$b("Split"), ": its people divide between two or more classes. ",
                "A kept class whose name changes is ", s$b("renamed"), " (a synonymy). Pattern names are used: classes into which a class splits ",
                "often share its family name."),
            DT::DTOutput("trans_tbl"))),
        bslib::card(bslib::card_header("Do names follow the people?"), shiny::uiOutput("audit_note"),
                    shiny::verbatimTextOutput("audit_sum"), DT::DTOutput("audit_tbl")))),
    bslib::nav_panel("8 Export",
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
  rv <- shiny::reactiveValues(counts = NULL, overlap = NULL, res = NULL, overrides = NULL, mapping = NULL, last = NULL)
  csv <- function(f) utils::read.csv(f$datapath, sep = input$sep, stringsAsFactors = FALSE, check.names = FALSE)
  raw <- shiny::reactive({ shiny::req(input$file); csv(input$file) })
  ind_chr <- shiny::reactive({ shiny::req(input$file)
    utils::read.csv(input$file$datapath, sep = input$sep, colClasses = "character", stringsAsFactors = FALSE, check.names = FALSE) })
  key_cols <- shiny::reactive({
    x <- ind_chr(); names(x)[vapply(x, function(v) all(grepl("^[01]{2,}$", utils::head(v[!is.na(v)], 200))), logical(1))] })
  output$has_key <- shiny::reactive(identical(input$src, "ind") && isTRUE(tryCatch(length(key_cols()) > 0, error = function(e) FALSE)))
  shiny::outputOptions(output, "has_key", suspendWhenHidden = FALSE)
  fq_raw <- shiny::reactive({ if (is.null(input$fq_file)) return(NULL)
    utils::read.csv(input$fq_file$datapath, colClasses = "character", stringsAsFactors = FALSE, check.names = FALSE) })
  output$fq_cols <- shiny::renderUI({
    fq <- fq_raw(); if (is.null(fq)) return(NULL)
    shiny::selectInput("fq_n", "People per combination (frequency file)", names(fq),
                       if ("Frequency" %in% names(fq)) "Frequency" else names(fq)[2])
  })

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
    shiny::req(input$src == "ind"); x <- ind_chr(); nm <- names(x); kc <- key_cols()
    if (length(kc)) {
      oth <- setdiff(nm, kc)
      return(shiny::tagList(
        shiny::tags$p(class = "small", shiny::tags$b("Combinations with a key detected.")),
        shiny::selectInput("cw_key", "Key column", kc),
        shiny::selectizeInput("i_methods", "Pattern column(s), one per method", oth,
                              intersect(c("Fuzzy_c_means", "K_means", "LCA", "Fuzzy", "Kmeans"), oth), multiple = TRUE),
        shiny::selectInput("i_weight", "People per combination (column of this file)", c("(in a frequency file)", oth),
                           intersect(c("Frequency", "n", "N"), oth)[1])))
    }
    bin <- nm[vapply(x, function(v) all(v %in% c("0", "1", NA, "")), logical(1))]
    shiny::tagList(
      shiny::selectizeInput("i_methods", "Pattern column(s), one per method", setdiff(nm, bin), setdiff(nm, bin), multiple = TRUE),
      shiny::selectInput("i_group", "Group (optional)", c("(none)", setdiff(nm, bin))),
      shiny::selectInput("i_weight", "People per row (optional)", c("(none)", setdiff(nm, bin))),
      shiny::selectizeInput("i_cond", "Condition columns (0/1)", bin, bin, multiple = TRUE))
  })

  shiny::observeEvent(input$load, {
    out <- tryCatch({
      if (input$src == "demo") {
        env <- new.env(); utils::data("loxo_counts", "loxo_overlap", package = "MMnomen", envir = env)
        list(counts = mmn_counts(env$loxo_counts, group = "group", method = "method"), overlap = env$loxo_overlap)
      } else if (input$src == "demo_k") {
        env <- new.env(); utils::data("loxo_lca_k", package = "MMnomen", envir = env)
        list(counts = mmn_counts(env$loxo_lca_k$counts, group = "group", method = "method"),
             overlap = env$loxo_lca_k$overlap)
      } else if (input$src == "agg") {
        x <- raw(); opt <- function(v) if (identical(v, "(none)")) NULL else v
        list(counts = mmn_counts(x, cluster = input$c_cluster, condition = input$c_condition, N = input$c_N,
                                 n_k = input$c_nk, n_d = input$c_nd, n_dk = input$c_ndk,
                                 group = opt(input$c_group), method = opt(input$c_method)), overlap = NULL)
      } else if (length(key_cols())) {
        shiny::req(input$cw_key, length(input$i_methods) > 0)
        cond <- if (identical(input$cw_order, "file")) { shiny::req(input$cw_order_file)
                  as.character(utils::read.csv(input$cw_order_file$datapath, stringsAsFactors = FALSE)[[1]]) }
                else sort(base_dict()$conditions$condition)
        cw <- ind_chr(); fq <- fq_raw()
        L <- nchar(cw[[input$cw_key]][1])
        if (identical(input$cw_order, "alpha") && L == length(cond) - 1 && "PROSTATE_DISEASES" %in% cond) cond <- setdiff(cond, "PROSTATE_DISEASES")
        use_fq <- is.null(input$i_weight) || input$i_weight == "(in a frequency file)"
        if (use_fq) { shiny::validate(shiny::need(!is.null(fq), "Upload the frequency file, or choose the column with the number of people."))
                      nn <- input$fq_n; fq[[nn]] <- as.numeric(fq[[nn]]) }
        else { nn <- input$i_weight; cw[[nn]] <- as.numeric(cw[[nn]]); fq <- NULL }
        x <- mmn_from_crosswalk(cw, input$i_methods, cond, frequencies = fq, key = input$cw_key, n = nn, group = input$cw_group)
        shiny::showNotification(sprintf("Combinations: %s, people: %s%s.", format(x$check$combinations, big.mark = ","),
                                        format(x$check$people, big.mark = ","),
                                        if (x$check$combinations_without_frequency) sprintf("; %d combinations without frequency dropped",
                                                                                           x$check$combinations_without_frequency) else ""),
                                type = "message", duration = 10)
        list(counts = x$counts, overlap = x$overlap)
      } else {
        x <- ind_chr(); shiny::req(length(input$i_methods) > 0, length(input$i_cond) > 0)
        g <- if (input$i_group == "(none)") NULL else x[[input$i_group]]
        w <- if (input$i_weight == "(none)") NULL else as.numeric(x[[input$i_weight]])
        X <- as.matrix(x[input$i_cond]); storage.mode(X) <- "double"; X[is.na(X)] <- 0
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
    shiny::updateCheckboxInput(session, "nested", value = input$src == "demo_k")
    if (input$src == "demo_k") shiny::updateRadioButtons(session, "lab_src", selected = "pattern")
    run_naming()
    shiny::showNotification(paste("Data loaded and patterns named with the current vocabulary and rules.",
                                  "Review the vocabulary (tab 2) and rules (tab 3); after any change, press Name the patterns."),
                            type = "message", duration = 8)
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
    .dt(utils::head(as.data.frame(unclass(rv$counts)), 500), options = list(pageLength = 8, scrollX = TRUE))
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
    .dt(x, options = list(pageLength = 10, scrollX = TRUE))
  })

  cfg <- shiny::reactive(mmn_config(
    oe_core = input$oe_core, prev_core = input$prev_core, oe_weak = input$oe_weak, prev_weak = input$prev_weak,
    ci_level = input$ci_level, cum_mass = input$cum_mass, max_domains = input$max_domains,
    multi_hill = input$multi_hill, burden_hi = input$burden_hi, burden_lo = input$burden_lo,
    fam_cos = input$fam_cos, core_silhouette = input$core_silhouette))

  run_inputs <- shiny::reactive(list(cfg(), dict()$conditions, dict()$domains, rv$overrides))
  run_naming <- function() {
    if (is.null(rv$counts)) {
      shiny::showNotification("Load data first (tab 1).", type = "warning"); return(invisible())
    }
    rv$last <- shiny::isolate(run_inputs())
    rv$res <- tryCatch(
      shiny::withProgress(message = "Naming patterns", {
        suppressWarnings(mmnomen(rv$counts, dict(), cfg(), overrides = rv$overrides, unmapped = "drop"))
      }),
      error = function(e) { shiny::showNotification(conditionMessage(e), type = "error", duration = 10); NULL })
  }
  shiny::observeEvent(input$run, {
    run_naming()
    if (!is.null(rv$res)) {
      shiny::showNotification("Patterns named with the current vocabulary and rules.", type = "message")
      if (input$main %in% c("1 Data", "2 Vocabulary", "3 Rules")) bslib::nav_select("main", "4 Names", session)
    }
  })

  output$status_text <- shiny::renderUI({
    s <- shiny::tags
    if (is.null(rv$counts)) return(s$span(class = "text-muted", "Step 1: choose a source in tab 1 and press \u201cUse these data\u201d."))
    if (is.null(rv$res)) return(s$span(class = "text-warning", "Data loaded but not named: press \u201cName the patterns\u201d."))
    if (!identical(rv$last, run_inputs()))
      return(s$span(style = "color: #b35c00; font-weight: 600;",
                    "The vocabulary or rules changed since the last run: press \u201cName the patterns\u201d to update the results."))
    p <- rv$res$patterns
    s$span(style = "color: #2e7d32;", sprintf("Results up to date: %d patterns, %d families.",
                                              nrow(p), nrow(rv$res$families$families)))
  })
  empty_note <- function() shiny::renderUI(if (is.null(rv$res)) shiny::tags$p(class = "text-muted",
    "No results yet. Load data in tab 1 (patterns are named automatically), or press \u201cName the patterns\u201d at the top."))
  output$names_note <- empty_note(); output$fam_note <- empty_note(); output$audit_note <- empty_note()

  pat_tbl <- shiny::reactive({
    shiny::req(rv$res); p <- rv$res$patterns
    data.frame(pattern = p$pattern_id, share = round(100 * p$share, 1), specificity = p$specificity,
               name = p$name_en, family = p$family, family_name = p$family_name_en, stringsAsFactors = FALSE)
  })
  output$names_tbl <- DT::renderDT(.dt(pat_tbl(), selection = "single",
    colnames = c("Pattern", "% of group", "Specificity", "Name", "Family", "Family name"),
    keys = c("pattern_id", "share", "specificity", "name", "family", "family_name"),
    options = list(pageLength = 12, scrollX = TRUE)))
  output$explain <- shiny::renderText({
    shiny::req(rv$res); i <- input$names_tbl_rows_selected
    if (!length(i)) return("Select a pattern in the table.")
    paste(utils::capture.output(mmn_explain(rv$res, pat_tbl()$pattern[i])), collapse = "\n")
  })

  output$fam_tbl <- DT::renderDT({
    shiny::req(rv$res); f <- rv$res$families$families
    cols <- intersect(c("code", "tier", "n_patterns", "n_final", "n_groups", "n_methods", "name_en", "signature"), names(f))
    .dt(f[cols], keys = sub("^name_en$", "family_name", cols), options = list(dom = "t", pageLength = 50, scrollX = TRUE))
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

  user_labels <- shiny::reactive({
    if (identical(input$lab_in, "file")) {
      shiny::req(input$lab_file)
      l <- utils::read.csv(input$lab_file$datapath, stringsAsFactors = FALSE)
    } else {
      env <- new.env(); utils::data("loxo_expert_labels", package = "MMnomen", envir = env); l <- env$loxo_expert_labels
    }
    shiny::validate(shiny::need(all(c("pattern_id", "label") %in% names(l)), "The file needs columns pattern_id and label (and optionally rater)."))
    if (!"rater" %in% names(l)) l$rater <- "labels"
    l$rater <- as.character(l$rater); l[!is.na(l$label) & nzchar(l$label), c("pattern_id", "rater", "label")]
  })
  output$rater_ui <- shiny::renderUI({
    r <- tryCatch(unique(user_labels()$rater), error = function(e) character(0))
    if (length(r) > 1) shiny::selectInput("rater", "Analyst to compare and audit", r)
  })
  user_labels_one <- shiny::reactive({
    l <- user_labels(); r <- unique(l$rater)
    l[l$rater == if (length(r) > 1 && !is.null(input$rater) && input$rater %in% r) input$rater else r[1], ]
  })
  lab_cmp <- shiny::reactive({
    shiny::req(rv$res); l <- user_labels_one()
    tryCatch(suppressWarnings(mmn_compare_labels(rv$res, stats::setNames(l$label, l$pattern_id), dict())),
             error = function(e) shiny::validate(shiny::need(FALSE, conditionMessage(e))))
  })
  output$lab_note <- shiny::renderUI({
    if (is.null(rv$res)) return(shiny::tags$p(class = "text-muted", "No names yet: load data in tab 1 first."))
    if (identical(input$lab_in, "demo") && !identical(input$src, "demo"))
      shiny::tags$p(class = "text-warning", "The example labels belong to the LOXO-MULTIPAP example data (tab 1).")
  })
  output$lab_sum <- shiny::renderText({
    x <- lab_cmp(); tb <- table(x$issue[nzchar(x$issue)])
    paste(c(sprintf("Labels equivalent to the rule-based name: %d of %d", sum(x$equivalence == "equivalent"), nrow(x)),
            if (length(tb)) c("Differences:", sprintf("  %s: %d", names(tb), as.vector(tb)))), collapse = "\n")
  })
  output$lab_tbl <- DT::renderDT({
    x <- as.data.frame(unclass(lab_cmp()), stringsAsFactors = FALSE)
    cols <- c("pattern_id", "label", "label_domains", "name", "specificity", "signature_domains", "equivalence", "issue")
    .dt(x[cols], colnames = c("Pattern", "Your label", "Domains read in it", "Rule-based name", "Specificity",
                              "Signature domains", "Equivalence", "Issue"),
        keys = c("pattern_id", "label", "label_domains", "name", "specificity", "signature_domains", "equivalence", "issue"),
        options = list(pageLength = 10, scrollX = TRUE))
  })
  agreement <- shiny::reactive({
    l <- user_labels(); shiny::req(length(unique(l$rater)) > 1)
    mmn_rater_agreement(l, dict())
  })
  output$has_raters <- shiny::reactive(isTRUE(tryCatch(length(unique(user_labels()$rater)) > 1, error = function(e) FALSE)))
  shiny::outputOptions(output, "has_raters", suspendWhenHidden = FALSE)
  output$agree_sum <- shiny::renderText(paste(utils::capture.output(print(agreement())), collapse = "\n"))
  output$agree_tbl <- DT::renderDT(.dt(agreement()$pairs, keys = c("pattern_id", "rater_a", "rater_b", "label_a", "label_b", "equivalence"),
                                       options = list(pageLength = 10, scrollX = TRUE)))
  output$lab_template <- shiny::downloadHandler(
    filename = function() "labels_template.csv",
    content = function(file) {
      ids <- if (!is.null(rv$res)) rv$res$patterns$pattern_id else character(0)
      utils::write.csv(data.frame(pattern_id = ids, rater = rep("A", length(ids)), label = rep("", length(ids))),
                       file, row.names = FALSE)
    })

  audit <- shiny::reactive({
    shiny::req(rv$res)
    ov <- if (input$ov_src == "file") { shiny::req(input$ov_file); utils::read.csv(input$ov_file$datapath, stringsAsFactors = FALSE) } else rv$overlap
    shiny::validate(shiny::need(!is.null(ov), "No overlap between methods: load individual data with two or more pattern columns, or upload an overlap file."))
    p <- rv$res$patterns
    lab <- switch(input$lab_src,
      family = stats::setNames(p$family_name_en, p$pattern_id),
      pattern = stats::setNames(p$name_en, p$pattern_id),
      file = { l <- user_labels_one(); stats::setNames(l$label, l$pattern_id) })
    tryCatch(mmn_audit(ov, lab, dict(), same = input$same, distinct = input$distinct),
             error = function(e) shiny::validate(shiny::need(FALSE, conditionMessage(e))))
  })
  output$audit_sum <- shiny::renderText(paste(utils::capture.output(print(summary(audit()))), collapse = "\n"))
  output$audit_tbl <- DT::renderDT({
    a <- as.data.frame(unclass(audit()))
    a$jaccard <- round(a$jaccard, 3)
    .dt(a[c("a", "b", "jaccard", "zone", "label_a", "label_b", "equivalence", "flag")],
        options = list(pageLength = 10, scrollX = TRUE))
  })

  transitions <- shiny::reactive({
    shiny::req(rv$res, isTRUE(input$nested))
    ov <- if (input$ov_src == "file") { shiny::req(input$ov_file); utils::read.csv(input$ov_file$datapath, stringsAsFactors = FALSE) } else rv$overlap
    shiny::validate(shiny::need(!is.null(ov) && all(c("n_a", "n_b", "n_shared") %in% names(ov)),
                                "Transitions need n_a, n_b and n_shared in the overlap table."))
    # orient every pair so that `a` belongs to the solution with fewer classes
    p <- rv$res$patterns; k <- tapply(p$cluster, paste(p$group, p$method), function(x) length(unique(x)))
    ka <- k[paste(p$group, p$method)[match(ov$a, p$pattern_id)]]; kb <- k[paste(p$group, p$method)[match(ov$b, p$pattern_id)]]
    sw <- !is.na(ka) & !is.na(kb) & ka > kb
    if (any(sw)) { tmp <- ov$a[sw]; ov$a[sw] <- ov$b[sw]; ov$b[sw] <- tmp
                   tmp <- ov$n_a[sw]; ov$n_a[sw] <- ov$n_b[sw]; ov$n_b[sw] <- tmp }
    mmn_transitions(ov, stats::setNames(p$name_en, p$pattern_id), dict(), same = input$same)
  })
  output$trans_tbl <- DT::renderDT({
    tr <- as.data.frame(unclass(transitions()), stringsAsFactors = FALSE)
    tr$share_of_a <- round(100 * tr$share_of_a); tr$jaccard <- round(tr$jaccard, 2)
    tr$name_a <- .untrace(tr$name_a); tr$name_b <- .untrace(tr$name_b)
    cols <- c(intersect("comparison", names(tr)), "a", "name_a", "b", "name_b", "share_of_a", "jaccard", "change", "name")
    .dt(tr[cols], colnames = sub("^share_of_a$", "% of a", cols), keys = sub("^name$", "tr_name", cols),
        options = list(pageLength = 15, scrollX = TRUE))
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
        if (isTRUE(input$nested)) {
          tr <- try(transitions(), silent = TRUE)
          if (!inherits(tr, "try-error")) w(as.data.frame(unclass(tr)), "transitions.csv")
        }
        ul <- try(user_labels(), silent = TRUE)
        if (!inherits(ul, "try-error") && !is.null(ul)) {
          w(ul, "your_labels.csv")
          cmp <- try(lab_cmp(), silent = TRUE); if (!inherits(cmp, "try-error")) w(as.data.frame(unclass(cmp)), "labels_vs_rules.csv")
          if (input$lab_src == "file") w(user_labels_one(), "audited_labels.csv")
        }
      }
      writeLines(.reproduce_script(unclass(cfg()), !is.null(rv$overrides), has_audit, input$lab_src), file.path(tmp, "reproduce.R"))
      zip::zipr(file, list.files(tmp, full.names = TRUE))
    })
}
