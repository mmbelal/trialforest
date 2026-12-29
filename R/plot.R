#' Style settings for the plots
#'
#' The defaults are the package's house style ("format C").
#'
#' @param intervention,control Arm names used in headings and axis labels.
#' @param square,diamond,favors_intervention,favors_control Colours.
#' @param axis `"house"` (0.05 to 20 for ratio measures, automatic otherwise),
#'   `"auto"`, or two numbers giving the limits.
#' @param higher_is_better Set to `TRUE` when more events, or a higher value, is
#'   desirable; this swaps the two "Favors" labels.
#' @param sort Order within subgroups: `"name"`, `"data"` (as in the file),
#'   `"effect"`, `"weight"` or `"year"` (needs a `year` column).
#' @param show_tau2 Show the between-study variance under the plot?
#' @return A list of settings.
#' @examples
#' forest_style(intervention = "Edoxaban", control = "Placebo")
#' @export
forest_style <- function(intervention = "DOAC", control = "Control",
                         square = "#1F5A9A", diamond = "#B22222",
                         favors_intervention = "#228B22", favors_control = "#8B1A1A",
                         axis = "house", higher_is_better = FALSE,
                         sort = c("name", "data", "effect", "weight", "year"), show_tau2 = FALSE) {
  if (is.numeric(axis)) {
    if (length(axis) != 2 || !all(is.finite(axis)) || axis[1] >= axis[2]) stop("'axis' limits must be two increasing numbers.", call. = FALSE)
  } else axis <- match.arg(axis, c("house", "auto"))
  list(intervention = intervention, control = control, square = square, diamond = diamond,
       favors_intervention = favors_intervention, favors_control = favors_control, axis = axis,
       higher_is_better = isTRUE(higher_is_better), sort = match.arg(sort), show_tau2 = isTRUE(show_tau2))
}

# "Control" becomes "Favors control"; acronyms such as DOAC keep their capitals
favors <- function(style) {
  arm <- c(style$intervention, style$control)
  low <- grepl("^[A-Z][a-z]", arm)
  arm[low] <- paste0(tolower(substr(arm[low], 1, 1)), substring(arm[low], 2))
  paste("Favors", arm)
}

short_names <- c(PLOGIT = "Proportion", PRAW = "Proportion", ZCOR = "r", MRAW = "Mean")

plot_axis <- function(m, style) {
  ratio <- m$sm %in% ratio_measures
  ax <- style$axis
  nice <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100)
  if (identical(ax, "house") && ratio) return(list(xlim = c(0.05, 20), at = c(0.05, 0.2, 1, 5, 20)))
  if (is.numeric(ax)) {
    if (ratio && (ax[1] <= 0 || ax[1] >= 1 || ax[2] <= 1)) stop("For ratio measures the axis limits must be positive and on either side of 1.", call. = FALSE)
    at <- if (ratio) sort(unique(c(ax, nice[nice > ax[1] * 1.3 & nice < ax[2] / 1.3]))) else { p <- pretty(ax); p[p >= ax[1] & p <= ax[2]] }
    if (ratio && length(at) > 7) at <- unique(c(ax[1], at[at %in% c(0.1, 1, 10)], ax[2]))
    return(list(xlim = ax, at = at))
  }
  x <- back(m, c(m$lower, m$upper, if (isTRUE(m$prediction)) c(m$lower.predict, m$upper.predict))); x <- x[is.finite(x)]
  if (ratio) {
    # Symmetric around 1, wide enough for all but extreme intervals
    reach <- min(max(exp(abs(log(x)))), 100)
    hi <- c(2, 5, 10, 20, 50, 100); hi <- hi[hi >= reach * 0.999][1]
    at <- switch(as.character(hi), `2` = c(0.5, 1, 2), `5` = c(0.2, 0.5, 1, 2, 5), `10` = c(0.1, 0.5, 1, 2, 10),
                 `20` = c(0.05, 0.2, 1, 5, 20), `50` = c(0.02, 0.1, 1, 10, 50), c(0.01, 0.1, 1, 10, 100))
    return(list(xlim = c(1 / hi, hi), at = at))
  }
  if (!m$sm %in% single_arm) { r <- max(abs(x)); at <- pretty(c(-r, r), 4) }
  else if (m$sm == "ZCOR") at <- pretty(c(min(0, x), max(0, x)), 4)
  else if (m$sm == "MRAW") at <- pretty(x, 4)
  else at <- pretty(c(0, min(100, max(x))), 4)
  list(xlim = range(at), at = at)
}

n_dec <- function(x) {
  x <- x[is.finite(x)]
  for (k in 0:1) if (all(abs(x - round(x, k)) < 1e-8)) return(k)
  2
}

look <- function(m, style) {
  ax <- plot_axis(m, style)
  two <- !m$sm %in% single_arm
  a <- list(smlab = paste0(m$title, "\n", if (m$sm %in% c("PLOGIT", "PRAW")) "Proportion (%)" else measure_names[[m$sm]]),
            col.square = style$square, col.square.lines = style$square,
            xlim = ax$xlim, at = ax$at, fontsize = 10, spacing = 1.1, squaresize = 0.7)
  if (two) {
    fav <- favors(style); col <- c(style$favors_intervention, style$favors_control)
    if (style$higher_is_better) { fav <- rev(fav); col <- rev(col) }
    a <- c(a, list(label.left = fav[1], label.right = fav[2], col.label.left = col[1], col.label.right = col[2]))
  }
  a
}

forest_args <- function(m, style) {
  i <- info(m); o <- i$options; d <- i$d
  short <- switch(m$sm, PLOGIT = , PRAW = "%", ZCOR = "r", MRAW = "Mean", m$sm)
  left <- switch(i$type,
    binary = list(c("studlab", "event.e", "n.e", "pe", "event.c", "n.c", "pc"), c("Study", "Events", "Total", "%", "Events", "Total", "%")),
    continuous = list(c("studlab", "mean.e", "sd.e", "n.e", "mean.c", "sd.c", "n.c"), c("Study", "Mean", "SD", "Total", "Mean", "SD", "Total")),
    rate = list(c("studlab", "event.e", "time.e", "event.c", "time.c"), c("Study", "Events", "Time", "Events", "Time")),
    generic = list("studlab", "Study"),
    proportion = list(c("studlab", "event", "n"), c("Study", "Events", "Total")),
    correlation = list(c("studlab", "n"), c("Study", "Total")),
    mean = list(c("studlab", "mean", "sd", "n"), c("Study", "Mean", "SD", "Total")))
  rnd <- o$model != "common"; com <- o$model != "random"
  a <- list(leftcols = left[[1]], leftlabs = left[[2]], main = "")
  if (i$type %in% c("binary", "continuous", "rate")) a <- c(a, list(label.e = style$intervention, label.c = style$control))
  if (i$type %in% c("continuous", "mean")) {
    a$digits.mean <- n_dec(unlist(d[intersect(c("mean_e", "mean_c", "mean"), names(d))]))
    a$digits.sd <- n_dec(unlist(d[intersect(c("sd_e", "sd_c", "sd"), names(d))]))
  }
  a <- c(a, list(rightcols = c("effect.ci", if (com) "w.common", if (rnd) "w.random"),
    rightlabs = c(paste(short, "[95% CI]"), if (com && rnd) c("Weight (common)", "Weight (random)") else "Weight")),
    look(m, style), list(common = com, random = rnd, prediction = isTRUE(m$prediction)))
  if (rnd) a <- c(a, list(text.random = "Random effects model", col.diamond.random = style$diamond, col.diamond.lines.random = style$diamond))
  if (com) a <- c(a, list(text.common = "Common effect model", col.diamond.common = style$diamond, col.diamond.lines.common = style$diamond))
  test <- !m$sm %in% single_arm
  if (rnd) a$test.overall.random <- test
  if (com) a$test.overall.common <- test
  a <- c(a, list(print.tau2 = style$show_tau2, print.I2 = TRUE, print.Q = TRUE, print.pval.Q = TRUE,
    col.inside = "black", colgap.forest.left = "6mm", col.predict = "grey55", col.predict.lines = "grey35"))
  if (!is.null(d$pop)) {
    a <- c(a, list(print.subgroup.name = FALSE, subgroup.hetstat = TRUE, col.subgroup = "black"))
    if (rnd) a <- c(a, list(random.subgroup = TRUE, test.subgroup.random = TRUE, text.random.w = if (com) "Subtotal (random)" else "Subtotal"))
    if (com) a <- c(a, list(common.subgroup = TRUE, test.subgroup.common = TRUE, text.common.w = if (rnd) "Subtotal (common)" else "Subtotal"))
  }
  # Widens the left side so the heterogeneity text cannot run under the axis
  if (i$type != "binary") a <- c(a, list(calcwidth.hetstat = TRUE, calcwidth.tests = TRUE))
  if (m$sm == "RD") a$digits <- 3
  srt <- style$sort
  if (srt == "year" && !"year" %in% names(d)) stop("Sorting by year needs a 'year' column.", call. = FALSE)
  a$sortvar <- switch(srt, name = quote(m$studlab), effect = quote(m$TE),
    weight = if (rnd) quote(-m$w.random) else quote(-m$w.common), year = quote(as.numeric(d$year)))
  a
}

plot_lines <- function(m) {
  g <- length(m$subgroup.levels)
  length(m$studlab) + 3 * g + 11 + if (info(m)$options$model == "both") 3 + 2 * g else 0
}
plot_height <- function(m) 0.24 * plot_lines(m) + 0.6

#' Draw or save a forest plot
#'
#' `draw_forest()` draws on the current graphics device. `save_forest()` writes
#' a file 12.5 inches wide whose height follows the number of rows.
#'
#' @param m A model from [fit_trials()].
#' @param style Settings from [forest_style()].
#' @return `draw_forest()` returns `NULL` invisibly; `save_forest()` returns the
#'   file path invisibly.
#' @examples
#' m <- fit_trials(read_trials(example_file()), "Stroke or systemic embolism")
#' f <- save_forest(m, tempfile(fileext = ".png"))
#' @export
draw_forest <- function(m, style = forest_style()) {
  arm <- c(style$intervention, style$control)
  if (!m$sm %in% single_arm && any(nchar(arm) > 16))
    warning("Arm names longer than 16 characters may overlap in the heading: ", paste(arm[nchar(arm) > 16], collapse = "; "), call. = FALSE)
  f <- function(m, d) NULL
  body(f) <- as.call(c(as.name("forest"), quote(m), forest_args(m, style)))
  environment(f) <- asNamespace("meta")
  with_meta8(f(m, info(m)$d))
  invisible(NULL)
}

#' @rdname draw_forest
#' @param file Output path ending in `.png`, `.pdf` or `.tiff`.
#' @param dpi Resolution for PNG and TIFF files.
#' @export
save_forest <- function(m, file, style = forest_style(), dpi = 300) save_plot(m, file, "forest", style, dpi)

open_device <- function(file, w, h, dpi) {
  switch(tolower(sub(".*\\.", "", file)),
    png = grDevices::png(file, width = w, height = h, units = "in", res = dpi),
    pdf = grDevices::pdf(file, width = w, height = h),
    tif = , tiff = grDevices::tiff(file, width = w, height = h, units = "in", res = dpi, compression = "lzw"),
    stop("Use a .png, .pdf or .tiff file name.", call. = FALSE))
}

#' Save any of the available plots
#'
#' @inheritParams draw_forest
#' @param file Output path ending in `.png`, `.pdf` or `.tiff`.
#' @param kind `"forest"`; `"funnel"` (contour-enhanced); `"leave_one_out"`;
#'   `"cumulative"` (by `year` if present, else in file order); `"baujat"`
#'   (which studies drive heterogeneity); `"labbe"` (binary data); `"drapery"`
#'   (p-value curves); or `"bubble"` (meta-regression).
#' @param dpi Resolution for PNG and TIFF files.
#' @param covariate Covariate for the bubble plot.
#' @return The file path, invisibly.
#' @examples
#' m <- fit_trials(read_trials(example_file()), "Major bleeding")
#' save_plot(m, tempfile(fileext = ".png"), "funnel")
#' @export
save_plot <- function(m, file, kind = c("forest", "funnel", "leave_one_out", "cumulative", "baujat", "labbe", "drapery", "bubble"),
                      style = forest_style(), dpi = 300, covariate = NULL) {
  kind <- match.arg(kind)
  if (kind == "labbe" && info(m)$type != "binary") stop("The L'Abbe plot needs event counts in two arms.", call. = FALSE)
  if (kind != "forest" && m$k < 2) stop("This plot needs at least 2 studies.", call. = FALSE)
  if (kind == "bubble") mr <- meta_regression(m, covariate)$model
  forest_like <- kind %in% c("forest", "leave_one_out", "cumulative")
  h <- if (kind == "forest") plot_height(m) else if (forest_like) 0.24 * (length(m$studlab) + 9) + 0.6 else 6
  open_device(file, if (kind == "forest") 12.5 else if (forest_like) 10 else 7.5, h, dpi)
  on.exit(grDevices::dev.off())
  if (kind == "forest") { draw_forest(m, style); return(invisible(file)) }
  # Studies that are not pooled (no events) would break or clutter these plots
  m0 <- if (kind != "bubble") refit(m, pooled_rows(m), model = if (info(m)$options$model == "common") "common" else "random")
  pooled <- if (info(m)$options$model == "common") "common" else "random"
  # Funnel and drapery plots keep transformed scales
  eff <- switch(m$sm, PLOGIT = "Logit-transformed proportion", ZCOR = "Fisher's z", measure_names[[m$sm]])
  with_meta8(switch(kind,
    funnel = {
      cc <- c("grey75", "grey87", "grey95")
      if (m$sm %in% single_arm) meta::funnel(m0, col = style$square, bg = style$square, pch = 21, xlab = eff)
      else {
        meta::funnel(m0, contour.levels = c(0.9, 0.95, 0.99), col.contour = cc, col = style$square, bg = style$square, pch = 21, xlab = eff)
        graphics::legend("topright", c("p > 0.10", "0.05 to 0.10", "0.01 to 0.05", "p < 0.01"),
                         fill = c("white", cc), bg = "white", cex = 0.8)
      }
      graphics::title(m$title, font.main = 2, cex.main = 1.1)
    },
    leave_one_out = , cumulative = {
      m0 <- refit(m, pooled_rows(m), model = pooled, prediction = FALSE)
      yr <- info(m0)$d$year
      x <- if (kind == "leave_one_out") meta::metainf(m0, pooled = pooled)
           else if (is.null(yr) || anyNA(num(yr))) meta::metacum(m0, pooled = pooled)
           else meta::metacum(m0, pooled = pooled, sortvar = num(yr))
      # meta 9.0 can stop on p-values below 0.0001 here. This plot does not show them, so they are raised to 0.0001.
      for (p in intersect(c("pval", "pval.pooled"), names(x))) x[[p]] <- pmax(x[[p]], 1e-4)
      a <- look(m0, style)
      if (m$sm %in% c("PLOGIT", "PRAW")) {
        # These plots have no percentage scale, so show proportions
        a$xlim <- a$xlim / 100; a$at <- a$at / 100
        a$smlab <- sub("Proportion (%)", "Proportion", a$smlab, fixed = TRUE)
      }
      if (m$sm %in% c("PLOGIT", "PRAW", "RD")) a$digits <- 3
      a$squaresize <- 0.5
      a$col.square <- a$col.square.lines <- NULL
      do.call(meta::forest, c(list(x), a, list(main = "", leftcols = "studlab", leftlabs = "Study", rightcols = c("effect", "ci"), rightlabs = c(if (m$sm %in% names(short_names)) short_names[[m$sm]] else m$sm, "95% CI"),
        col.bg = style$square, col.border = style$square, col.diamond = style$diamond, col.diamond.lines = style$diamond, col = style$square)))
    },
    baujat = { meta::baujat(m0, col = style$square, bg = style$square, pch = 21); graphics::title(m$title, cex.main = 1.1) },
    labbe = { meta::labbe(m0, xlab = paste("Event rate:", style$control), ylab = paste("Event rate:", style$intervention),
                          col = style$square, bg = "#1F5A9A80", studlab = FALSE)
              graphics::title(m$title, cex.main = 1.1) },
    drapery = { meta::drapery(m0, type = "pval", legend = FALSE); graphics::title(m$title, cex.main = 1.1) },
    bubble = { z <- info(mr$.meta$x)$d[[covariate]]
      lim <- if (is.numeric(z)) range(z) + c(-0.25, 0.05) * diff(range(z))
      meta::bubble(mr, studlab = TRUE, cex.studlab = 0.7, xlim = lim, offset = 0.8,
                            ylab = if (m$sm %in% c("PLOGIT", "PRAW")) "Proportion (%)" else measure_names[[m$sm]], col.line = style$diamond, bg = "#1F5A9A80", col = style$square,
                            xlab = covariate); graphics::title(m$title, cex.main = 1.1) }))
  invisible(file)
}
