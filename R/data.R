types <- list(
  binary = list(cols = c("events_e", "n_e", "events_c", "n_c"), measures = c("RR", "OR", "RD")),
  continuous = list(cols = c("mean_e", "sd_e", "n_e", "mean_c", "sd_c", "n_c"), measures = c("MD", "SMD", "ROM")),
  rate = list(cols = c("events_e", "time_e", "events_c", "time_c"), measures = "IRR"),
  generic = list(cols = c("estimate", "lower", "upper"), measures = c("HR", "RR", "OR", "IRR", "MD", "SMD", "RD")),
  proportion = list(cols = c("events", "n"), measures = c("PLOGIT", "PRAW")),
  correlation = list(cols = c("r", "n"), measures = "ZCOR"),
  mean = list(cols = c("mean", "sd", "n"), measures = "MRAW")
)
measure_names <- c(RR = "Risk Ratio", OR = "Odds Ratio", RD = "Risk Difference",
  MD = "Mean Difference", SMD = "Standardised Mean Difference", ROM = "Ratio of Means",
  IRR = "Incidence Rate Ratio", HR = "Hazard Ratio", PLOGIT = "Proportion (logit)",
  PRAW = "Proportion (untransformed)", ZCOR = "Correlation", MRAW = "Mean")
ratio_measures <- c("RR", "OR", "ROM", "IRR", "HR")
single_arm <- c("PLOGIT", "PRAW", "ZCOR", "MRAW")
number_cols <- unique(unlist(lapply(types, `[[`, "cols")))

aliases <- list(
  outcome = "endpoint", study = c("trial", "studlab", "author"),
  pop = c("population", "subgroup", "group"), measure = c("effect_measure", "sm"),
  events_e = c("ed", "event_e", "events_intervention", "events_treatment", "events_doac"),
  n_e = c("nd", "ne", "total_e", "total_intervention", "total_treatment", "total_doac"),
  events_c = c("ec", "event_c", "events_control"),
  n_c = c("nc", "total_c", "total_control"),
  mean_e = "mean_intervention", sd_e = "sd_intervention",
  mean_c = "mean_control", sd_c = "sd_control",
  time_e = c("time_intervention", "person_years_e"), time_c = c("time_control", "person_years_c"),
  estimate = c("est", "effect"), lower = c("ci_lower", "lcl"), upper = c("ci_upper", "ucl"),
  events = "event", n = "total", r = c("cor", "correlation"), mean = character(), sd = character()
)

#' Read study data from a spreadsheet
#'
#' One row per study per outcome. The type of data is recognised, separately for
#' each outcome, from the columns that are filled in; see [example_file()] for a
#' workbook with one sheet per type. All sheets of an Excel file are combined;
#' a sheet without an `outcome` column uses its sheet name. Sheets without a
#' `study` column are skipped. Extra columns are kept as covariates for
#' [meta_regression()].
#'
#' @param path An `.xlsx`, `.xls`, `.csv` or tab-separated `.txt`/`.tsv` file.
#' @return A data frame with standardised column names.
#' @examples
#' read_trials(example_file())
#' @export
read_trials <- function(path) {
  ext <- tolower(sub(".*\\.", "", path))
  if (ext %in% c("xlsx", "xls")) {
    sheets <- readxl::excel_sheets(path)
    parts <- lapply(sheets, function(s) as.data.frame(readxl::read_excel(path, s, .name_repair = "minimal")))
    keep <- vapply(parts, function(x) any(clean_names(names(x)) %in% c("study", aliases$study)), NA)
    if (!any(keep)) stop("No sheet has a 'study' column.", call. = FALSE)
    return(bind_rows(Map(standardise, parts[keep], sheets[keep])))
  }
  d <- switch(ext,
    csv = utils::read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    txt = , tsv = utils::read.delim(path, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    stop("Unsupported file type '.", ext, "'. Use .xlsx, .xls, .csv, .tsv or .txt.", call. = FALSE))
  standardise(d)
}

#' Path to the example workbook
#' @return Path of an Excel file with one sheet per data type. All data are invented.
#' @examples
#' example_file()
#' @export
example_file <- function() {
  system.file("extdata", "example_data.xlsx", package = "trialforest", mustWork = TRUE)
}

clean_names <- function(x) gsub("[ .-]+", "_", tolower(trimws(x)))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
filled <- function(x) !is.na(x) & trimws(as.character(x)) != ""

bind_rows <- function(parts) {
  all <- unique(unlist(lapply(parts, names)))
  parts <- lapply(parts, function(p) {
    p[setdiff(all, names(p))] <- NA
    p <- p[all]
    # Columns may be numeric in one sheet and text in another
    p[] <- lapply(p, function(v) if (is.numeric(v) || all(is.na(v))) v else as.character(v))
    p
  })
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

standardise <- function(d, default_outcome = "Outcome") {
  d <- d[filled(names(d))]
  key <- clean_names(names(d))
  names(d) <- key
  for (nm in names(aliases)) {
    hit <- which(key %in% c(nm, aliases[[nm]]))
    if (length(hit) > 1) stop("More than one column matches '", nm, "': ",
                              paste(key[hit], collapse = ", "), call. = FALSE)
    names(d)[hit] <- nm
  }
  if (is.null(d$study)) stop("Missing column: study", call. = FALSE)
  if (is.null(d$outcome)) d$outcome <- rep(default_outcome, nrow(d))
  for (v in intersect(c("outcome", "study", "pop", "measure"), names(d))) {
    d[[v]] <- trimws(as.character(d[[v]]))
    d[[v]][is.na(d[[v]])] <- ""
  }
  known <- intersect(number_cols, names(d))
  empty <- d$study == "" & !Reduce(`|`, lapply(d[known], filled), rep(FALSE, nrow(d)))
  d <- d[!empty, , drop = FALSE]
  d$outcome[d$outcome == ""] <- default_outcome
  rownames(d) <- NULL
  d
}

# Types whose columns are all present and in use for this outcome
matching_types <- function(s) {
  used <- names(s)[vapply(s, function(v) any(filled(v)), NA)]
  names(types)[vapply(types, function(t) all(t$cols %in% used), NA)]
}

#' Effect measures available for an outcome
#' @param data Data from [read_trials()].
#' @param outcome Outcome name; may be omitted if there is only one.
#' @return A character vector of measure codes, the default first.
#' @examples
#' available_measures(read_trials(example_file()), "Hospital stay (days)")
#' @export
available_measures <- function(data, outcome = NULL) {
  s <- one_outcome(standardise(data), outcome)
  tt <- matching_types(s)
  if (!length(tt)) return(character())
  ms <- unique(unlist(lapply(types[tt], `[[`, "measures"), use.names = FALSE))
  if ("generic" %in% tt && !is.null(s$measure)) {
    given <- unique(toupper(s$measure[s$measure != ""]))
    if (length(given) == 1 && given %in% ms) {
      # Reported estimates have one fixed measure
      ms <- if (length(tt) == 1) given else unique(c(ms[ms %in% unlist(lapply(types[setdiff(tt, "generic")], `[[`, "measures"))], given))
    }
  }
  ms
}

type_for <- function(s, measure) {
  tt <- matching_types(s)
  tt[vapply(types[tt], function(t) measure %in% t$measures, NA)][1]
}

one_outcome <- function(d, outcome) {
  if (is.null(outcome)) {
    outcome <- unique(d$outcome)
    if (length(outcome) != 1) stop("Choose one outcome: ", paste(outcome, collapse = "; "), call. = FALSE)
  }
  d <- d[d$outcome == outcome, , drop = FALSE]
  if (!nrow(d)) stop("No rows for outcome '", outcome, "'.", call. = FALSE)
  rownames(d) <- NULL
  d
}

#' Check study data before analysis
#'
#' @param data Data from [read_trials()], or a data frame with the same columns.
#' @return A data frame with columns `level` (`"error"`, `"warning"` or
#'   `"note"`), `outcome`, `study` and `message`. Errors stop the analysis.
#' @examples
#' check_trials(read_trials(example_file()))
#' @export
check_trials <- function(data) {
  d <- standardise(data)
  out <- list(data.frame(level = character(), outcome = character(), study = character(), message = character()))
  add <- function(level, outcome, study, message)
    out[[length(out) + 1]] <<- data.frame(level, outcome, study, message)
  if (!nrow(d)) add("error", "", "", "There are no data rows.")
  for (o in unique(d$outcome)) {
    s <- d[d$outcome == o, , drop = FALSE]
    if (nchar(o) > 42) add("warning", o, "", "Outcome name is longer than 42 characters and may overlap the arm headings: shorten it.")
    ms <- available_measures(s)
    if (!length(ms)) {
      add("error", o, "", "The columns do not match any supported data type. See the data guide.")
      next
    }
    type <- type_for(s, ms[1])
    cols <- types[[type]]$cols
    for (z in unique(s$study[duplicated(s$study)])) add("error", o, z, "This study appears more than once for this outcome.")
    has_pop <- !is.null(s$pop) && any(s$pop != "")
    if (type == "generic" && !is.null(s$measure) && length(unique(toupper(s$measure[s$measure != ""]))) > 1)
      add("error", o, "", "Different effect measures cannot be pooled together.")
    informative <- rep(TRUE, nrow(s))
    for (i in seq_len(nrow(s))) {
      e <- function(msg, level = "error") add(level, o, s$study[i], msg)
      if (s$study[i] == "") e("A row has no study name.")
      if (has_pop && s$pop[i] == "") e("No subgroup given, although other rows have one.")
      x <- stats::setNames(vapply(cols, function(v) num(s[[v]][i]), 0), cols)
      if (any(!is.finite(x))) { e(paste("Missing or non-numeric value in:", paste(cols[!is.finite(x)], collapse = ", "))); informative[i] <- FALSE; next }
      whole <- x[grepl("^(events|n)(_|$)", cols)]
      if (any(whole < 0 | whole != round(whole))) { e("Counts must be whole numbers of 0 or more."); next }
      totals <- x[grepl("^(n|time)(_|$)", cols)]
      if (any(totals <= 0)) { e("Totals must be above 0."); next }
      if (type == "binary") {
        if (x["events_e"] > x["n_e"]) e(sprintf("Intervention events (%g) exceed the total (%g).", x["events_e"], x["n_e"]))
        if (x["events_c"] > x["n_c"]) e(sprintf("Control events (%g) exceed the total (%g).", x["events_c"], x["n_c"]))
      }
      if (type %in% c("binary", "rate")) {
        ev <- x[c("events_e", "events_c")]
        if (all(ev == 0)) {
          informative[i] <- FALSE
          e("No events in either arm: shown in the plot but not pooled for ratio measures.", "note")
        } else if (any(ev == 0)) e("No events in one arm: a continuity correction applies.", "note")
      }
      if (type == "proportion" && x["events"] > x["n"]) e("Events exceed the total.")
      if (type %in% c("continuous", "mean")) {
        if (any(x[grepl("^sd", cols)] <= 0)) e("Standard deviations must be above 0.")
        if (any(totals < 2)) e("Each group needs at least 2 participants.")
      }
      if (type == "correlation" && (abs(x["r"]) >= 1 || x["n"] < 4)) e("r must lie between -1 and 1, with at least 4 participants.")
      if (type == "generic") {
        if (!(x["lower"] < x["upper"] && x["estimate"] >= x["lower"] && x["estimate"] <= x["upper"])) {
          e("The estimate must lie inside its confidence interval."); next
        }
        if (ms[1] %in% ratio_measures) {
          if (any(x <= 0)) { e("Ratio measures must be above 0 (enter them untransformed, not as logs)."); next }
          x <- log(x)
        }
        off <- abs(x["estimate"] - (x["lower"] + x["upper"]) / 2) / (x["upper"] - x["lower"])
        if (off > 0.08) e("The confidence interval is not centred on the estimate: check for a typing error.", "warning")
      }
    }
    if (type == "continuous") {
      sds <- cbind(num(s$sd_e), num(s$sd_c)); md <- stats::median(sds, na.rm = TRUE)
      for (i in which(apply(sds < md / 4, 1, any)))
        add("warning", o, s$study[i], "Standard deviation is far smaller than in the other studies: check it is not a standard error, or a different unit.")
    }
    k <- sum(informative)
    if (k == 0) add("error", o, "", "No study has any events or usable data, so nothing can be pooled.")
    if (k %in% 1:2) add("warning", o, "", sprintf("Only %d informative study/studies: no prediction interval is shown.", k))
    if (has_pop) for (p in setdiff(unique(s$pop), "")) {
      kp <- sum(informative[s$pop == p])
      if (kp < 3) add("warning", o, "", sprintf("Subgroup '%s' has %d informative study/studies: its pooled estimate and heterogeneity are imprecise.", p, kp))
    }
  }
  if (!is.null(d$pop)) for (z in unique(d$study)) {
    if (length(setdiff(unique(d$pop[d$study == z]), "")) > 1)
      add("warning", "", z, "This study is in different subgroups for different outcomes.")
  }
  out <- do.call(rbind, out)
  out <- out[order(match(out$level, c("error", "warning", "note"))), ]
  rownames(out) <- NULL
  out
}

prepare <- function(data, outcome) {
  s <- one_outcome(standardise(data), outcome)
  chk <- check_trials(s)
  bad <- chk[chk$level == "error", ]
  if (nrow(bad)) stop("Please correct the data first:\n",
    paste0("- ", ifelse(bad$study == "", "", paste0(bad$study, ": ")), bad$message, collapse = "\n"), call. = FALSE)
  if (!is.null(s$pop) && all(s$pop == "")) s$pop <- NULL
  s
}
