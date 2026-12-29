code <- function(x) paste(trimws(deparse(x, width.cutoff = 500L), "left"), collapse = " ")
code_call <- function(cl) {
  a <- as.list(cl)[-1]
  nm <- names(a); nm[is.na(nm)] <- ""
  paste0(as.character(cl[[1]]), "(\n", paste0("  ", ifelse(nm == "", "", paste0(nm, " = ")), vapply(a, code, ""), collapse = ",\n"), ")")
}

#' Stand-alone R script that reproduces the analysis and forest plot
#'
#' The script needs only the 'meta' package, so readers can re-run the analysis
#' without installing this one.
#'
#' @inheritParams draw_forest
#' @param file Name of the PNG file the script will write.
#' @return A character string.
#' @examples
#' m <- fit_trials(read_trials(example_file()), "Major bleeding")
#' cat(r_script(m))
#' @export
r_script <- function(m, style = forest_style(), file = "forest_plot.png") {
  i <- info(m); d <- i$d
  keep <- setdiff(names(d), c("pe", "pc"))
  cols <- vapply(keep, function(v) paste0("  ", code(as.name(v)), " = ", code(if (is.factor(d[[v]])) as.character(d[[v]]) else d[[v]])), "")
  extra <- m$k >= 3
  paste(c(
    paste0("# ", gsub("[\r\n]+", " ", m$title)),
    paste0("# Written by trialforest ", utils::packageVersion("trialforest"), " (R ", getRversion(), ", meta ", utils::packageVersion("meta"), ")"),
    "library(meta)", 'if (packageVersion("meta") >= "9.0-0") settings.meta(layout = "meta8")  # keeps this plot style in newer versions', "",
    paste0("d <- data.frame(check.names = FALSE,\n", paste(cols, collapse = ",\n"), ")"),
    if (!is.null(d$pop)) "d$pop <- factor(d$pop, levels = unique(d$pop))",
    if (i$type == "binary") c('d$pe <- sprintf("%.1f", 100 * d$events_e / d$n_e)', 'd$pc <- sprintf("%.1f", 100 * d$events_c / d$n_c)'),
    "", paste0("m <- ", code_call(i$call)), "print(m)", "",
    paste0("png(", code(file), ", width = 12.5, height = 0.24 * ", plot_lines(m), ' + 0.6, units = "in", res = 300)'),
    code_call(as.call(c(as.name("forest"), quote(m), forest_args(m, style)))),
    "invisible(dev.off())",
    if (extra) c("", "# Further checks",
      if (!is.null(d$pop)) "m0 <- update(m, subgroup = NULL)" else "m0 <- m",
      paste0('print(metainf(m0, pooled = "', if (i$options$model == "common") "common" else "random", '"))   # leave-one-out'),
      "print(metabias(m0, method.bias = \"Egger\", k.min = 3))   # unreliable with fewer than 10 studies"),
    ""), collapse = "\n")
}

safe_name <- function(x) {
  x <- gsub("^_+|_+$", "", gsub("[^[:alnum:]]+", "_", x))
  x <- substr(ifelse(x == "", "outcome", x), 1, 60)
  # Case-insensitive file systems would overwrite names that differ only in case
  dup <- stats::ave(seq_along(x), tolower(x), FUN = seq_along)
  ifelse(dup > 1, paste0(x, "_", dup), x)
}

#' Export every outcome at once
#'
#' For each outcome, writes the forest plot, a stand-alone R script, a methods
#' paragraph and, with `extras`, funnel, leave-one-out and cumulative plots.
#' Also writes `results.csv` (main analysis, leave-one-out and model
#' comparison) and `data_checks.csv`.
#'
#' @inheritParams fit_trials
#' @param dir Output folder, created if needed.
#' @param style Settings from [forest_style()].
#' @param measures Named vector of measures for particular outcomes, such as
#'   `c("Major bleeding" = "OR")`. Others use `options$measure` if available
#'   for that outcome, and otherwise the default.
#' @param higher_is_better Names of outcomes for which higher is better.
#' @param formats Any of `"png"`, `"pdf"` and `"tiff"`.
#' @param extras Also save the additional plots?
#' @return The paths written, invisibly.
#' @examples
#' d <- read_trials(example_file())
#' export_all(d[d$outcome == "Major bleeding", ], file.path(tempdir(), "plots"))
#' @export
export_all <- function(data, dir, options = ma_options(), style = forest_style(), measures = NULL,
                       higher_is_better = character(), formats = "png", extras = TRUE) {
  d <- standardise(data)
  outcomes <- unique(d$outcome)
  unknown <- setdiff(c(names(measures), higher_is_better), outcomes)
  if (length(unknown)) stop("Unknown outcome(s): ", paste(unknown, collapse = "; "), call. = FALSE)
  # Fit everything first, so a data error leaves no half-written folder
  fits <- lapply(outcomes, function(o) {
    op <- options; ms <- available_measures(d, o)
    if (o %in% names(measures)) op$measure <- measures[[o]]
    else if (!isTRUE(op$measure %in% ms)) op["measure"] <- list(NULL)
    if (op$pooling == "Peto" && !identical(op$measure, "OR")) op$pooling <- "Inverse"
    fit_trials(d, o, op)
  })
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  base <- safe_name(outcomes)
  files <- character(); res <- list()
  put <- function(text, name) {
    f <- file.path(dir, name)
    writeLines(enc2utf8(text), f, useBytes = TRUE)
    files <<- c(files, f)
  }
  for (i in seq_along(outcomes)) {
    m <- fits[[i]]; st <- style
    if (outcomes[i] %in% higher_is_better) st$higher_is_better <- TRUE
    if (st$sort == "year" && !"year" %in% names(info(m)$d)) st$sort <- "name"
    if (is.numeric(st$axis) && length(unique(vapply(fits, `[[`, "", "sm"))) > 1) st$axis <- "house"
    kinds <- c("forest", if (extras && m$k >= 3) c("funnel", "leave_one_out", "cumulative"))
    for (k in kinds) for (f in formats)
      files <- c(files, save_plot(m, file.path(dir, paste0(base[i], if (k != "forest") paste0("_", k), ".", f)), k, st))
    put(r_script(m, st, paste0(base[i], ".png")), paste0(base[i], ".R"))
    put(methods_text(m), paste0(base[i], "_methods.txt"))
    res[[i]] <- rbind(compare_models(m), leave_one_out(m)[-1, ])
  }
  tables <- list(results.csv = do.call(rbind, res), data_checks.csv = check_trials(d))
  for (n in names(tables)) {
    utils::write.csv(tables[[n]], file.path(dir, n), row.names = FALSE, na = "")
    files <- c(files, file.path(dir, n))
  }
  invisible(files)
}

#' @rdname export_all
#' @param file Path of the zip file to write.
#' @param ... Passed from `export_zip()` to `export_all()`.
#' @export
export_zip <- function(data, file, ...) {
  dir <- tempfile("forest")
  on.exit(unlink(dir, recursive = TRUE))
  export_all(data, dir, ...)
  zip::zip(file, list.files(dir), root = dir)
  invisible(file)
}

#' Start the point-and-click application
#' @param ... Passed to [shiny::runApp()].
#' @return Called for its side effect.
#' @examples
#' if (interactive()) run_app()
#' @export
run_app <- function(...) {
  shiny::runApp(system.file("app", package = "trialforest", mustWork = TRUE), ...)
}
