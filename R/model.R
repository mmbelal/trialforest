#' Analysis settings
#'
#' The defaults are the package's house analysis: random effects, inverse
#' variance, REML, Wald intervals, and 0.5 added only to studies with a zero.
#'
#' @param measure Effect measure code (see [available_measures()]); `NULL` uses
#'   the default for the data type.
#' @param model `"random"`, `"common"` (also called fixed) or `"both"`.
#' @param pooling For binary data: `"Inverse"`, `"MH"` (Mantel-Haenszel) or
#'   `"Peto"` (odds ratios only).
#' @param tau Between-study variance estimator: `"REML"`, `"DL"`
#'   (DerSimonian-Laird), `"PM"` (Paule-Mandel), `"ML"`, `"SJ"`, `"HE"`, `"HS"` or `"EB"`.
#' @param ci `"Wald"` or `"HK"` (Hartung-Knapp) for random-effects intervals.
#' @param prediction Show a prediction interval when at least 3 studies are pooled?
#' @param correction Continuity correction: `"only0"` (0.5 for studies with a
#'   zero), `"all"` (0.5 for every study if any has a zero), `"TACC"`
#'   (treatment-arm correction, binary data) or `"none"` (such studies are shown
#'   but not pooled by inverse variance).
#' @return A list of settings.
#' @examples
#' ma_options(measure = "OR", tau = "DL", ci = "HK")
#' @export
ma_options <- function(measure = NULL, model = c("random", "common", "both"),
                       pooling = c("Inverse", "MH", "Peto"),
                       tau = c("REML", "DL", "PM", "ML", "SJ", "HE", "HS", "EB"),
                       ci = c("Wald", "HK"), prediction = TRUE,
                       correction = c("only0", "all", "TACC", "none")) {
  list(measure = measure, model = match.arg(model), pooling = match.arg(pooling),
       tau = match.arg(tau), ci = match.arg(ci), prediction = isTRUE(prediction),
       correction = match.arg(correction))
}

#' Fit a meta-analysis for one outcome
#'
#' @param data Data from [read_trials()].
#' @param outcome Outcome to analyse. May be omitted if there is only one.
#' @param options Settings from [ma_options()].
#' @param subgroups Use the `pop` column as subgroups if it is filled in?
#' @return A fitted object from the 'meta' package.
#' @examples
#' d <- read_trials(example_file())
#' fit_trials(d, "Stroke or systemic embolism")
#' fit_trials(d, "Hospital stay (days)", ma_options(measure = "SMD"))
#' @export
fit_trials <- function(data, outcome = NULL, options = ma_options(), subgroups = TRUE) {
  s <- prepare(data, outcome)
  if (!subgroups) s$pop <- NULL
  ms <- available_measures(s)
  if (is.null(options$measure)) options$measure <- ms[1]
  if (!options$measure %in% ms) stop("Measure ", options$measure, " is not available for these data. Choose from: ",
                                     paste(ms, collapse = ", "), call. = FALSE)
  fit_one(s, options)
}

fit_one <- function(s, o) {
  type <- type_for(s, o$measure)
  cols <- types[[type]]$cols
  if (o$pooling == "Peto" && !(type == "binary" && o$measure == "OR"))
    stop("The Peto method applies only to odds ratios from event counts.", call. = FALSE)
  s[cols] <- lapply(s[cols], num)
  extra <- setdiff(names(s), c("outcome", "study", "pop", "measure", number_cols))
  extra <- extra[vapply(s[extra], function(v) any(filled(v)), NA)]
  for (v in extra) if (!anyNA(num(s[[v]][filled(s[[v]])]))) s[[v]] <- num(s[[v]])
  d <- s[c("study", cols, if (!is.null(s$pop)) "pop", extra)]
  if (!is.null(d$pop)) d$pop <- factor(d$pop, levels = unique(d$pop))
  if (type == "binary") {
    d$pe <- sprintf("%.1f", 100 * d$events_e / d$n_e)
    d$pc <- sprintf("%.1f", 100 * d$events_c / d$n_c)
  }
  a <- c(model_args(type, o), list(studlab = quote(study), data = quote(d), sm = o$measure,
    common = o$model != "random", random = o$model != "common",
    method.tau = o$tau, method.random.ci = if (o$ci == "HK") "HK" else "classic",
    method.predict = "V", prediction = FALSE, title = s$outcome[1]))
  if (!is.null(d$pop)) a$subgroup <- quote(pop)
  fun <- a$fun; a$fun <- NULL
  # The number of pooled studies decides whether a prediction interval is shown
  m <- run_call(fun, a, d)
  if (o$prediction && o$model != "common" && m$k >= 3) {
    a$prediction <- TRUE
    m <- run_call(fun, a, d)
  }
  attr(m, "ma") <- list(s = s, d = d, options = o, type = type, call = as.call(c(as.name(fun), a)))
  m
}

run_call <- function(fun, args, d) {
  f <- function(d) NULL
  body(f) <- as.call(c(as.name(fun), args))
  environment(f) <- asNamespace("meta")
  f(d)
}

model_args <- function(type, o) {
  incr <- switch(o$correction,
    only0 = list(incr = 0.5, method.incr = "only0"), all = list(incr = 0.5, method.incr = "if0all"),
    TACC = if (type == "binary") list(incr = "TACC", method.incr = "only0") else list(incr = 0.5, method.incr = "only0"),
    none = list(incr = 0))
  if (o$correction == "none" && o$pooling == "Inverse") incr$exclude <- switch(o$measure,
    RR = , IRR = quote(events_e == 0 | events_c == 0),
    OR = quote(events_e == 0 | events_c == 0 | events_e == n_e | events_c == n_c),
    PLOGIT = quote(events == 0 | events == n))
  # metainc() would otherwise pool studies with no events in either arm
  if (type == "rate" && is.null(incr$exclude)) incr$exclude <- quote(events_e == 0 & events_c == 0)
  lg <- o$measure %in% ratio_measures
  switch(type,
    binary = c(list(fun = "metabin", event.e = quote(events_e), n.e = quote(n_e),
      event.c = quote(events_c), n.c = quote(n_c), method = o$pooling),
      if (o$pooling == "MH") list(MH.exact = FALSE), incr), # meta 9 changed this default
    continuous = list(fun = "metacont", n.e = quote(n_e), mean.e = quote(mean_e), sd.e = quote(sd_e),
      n.c = quote(n_c), mean.c = quote(mean_c), sd.c = quote(sd_c)),
    rate = c(list(fun = "metainc", event.e = quote(events_e), time.e = quote(time_e),
      event.c = quote(events_c), time.c = quote(time_c), method = "Inverse"), incr),
    generic = list(fun = "metagen",
      TE = if (lg) quote(log(estimate)) else quote(estimate),
      seTE = if (lg) quote((log(upper) - log(lower)) / (2 * qnorm(0.975)))
             else quote((upper - lower) / (2 * qnorm(0.975)))),
    proportion = c(list(fun = "metaprop", event = quote(events), n = quote(n), method = "Inverse", pscale = 100), incr),
    correlation = list(fun = "metacor", cor = quote(r), n = quote(n)),
    mean = list(fun = "metamean", n = quote(n), mean = quote(mean), sd = quote(sd)))
}

# Version 9 of meta changed its default plot layout and some defaults. These helpers keep results and plots the same.
meta9 <- function() utils::packageVersion("meta") >= "9.0-0"
with_meta8 <- function(expr) {
  if (meta9()) {
    old <- meta::settings.meta(layout = "meta8")
    on.exit(meta::settings.meta(old))
  }
  force(expr)
}

info <- function(m) attr(m, "ma")
refit <- function(m, s = info(m)$s, ..., subgroups = FALSE) {
  if (!subgroups) s$pop <- NULL
  fit_one(s, utils::modifyList(info(m)$options, list(...)))
}
pooled_rows <- function(m) info(m)$s[!is.na(m$TE) & is.finite(m$seTE) & !(if (is.null(m$exclude)) FALSE else m$exclude), ]
back <- function(m, x) switch(m$sm, PLOGIT = 100 * stats::plogis(x), PRAW = 100 * x, ZCOR = tanh(x),
                              if (m$sm %in% ratio_measures) exp(x) else x)

summary_row <- function(m, analysis) {
  w <- if (info(m)$options$model == "common") "common" else "random"
  g <- function(n) m[[paste0(n, ".", w)]][1]
  pi <- if (isTRUE(m$prediction)) back(m, c(m$lower.predict[1], m$upper.predict[1])) else c(NA, NA)
  data.frame(outcome = m$title, analysis = analysis, measure = m$sm, studies = m$k,
    estimate = back(m, g("TE")), lower = back(m, g("lower")), upper = back(m, g("upper")),
    p = if (m$sm %in% single_arm[-3]) NA else g("pval"), pi_lower = pi[1], pi_upper = pi[2],
    i2 = 100 * m$I2[1], tau2 = m$tau2[1], row.names = NULL)
}
try_row <- function(expr, analysis) {
  m <- tryCatch(suppressWarnings(expr), error = function(e) NULL)
  if (is.null(m) || !m$k) NULL else summary_row(m, analysis)
}

#' Compare the result across analysis choices
#'
#' Refits the model with other measures, pooling methods, variance estimators
#' and interval methods. The main analysis should be chosen before seeing this
#' table; the other rows show how robust it is.
#'
#' @param m A model from [fit_trials()].
#' @return A data frame with one row per analysis, the main analysis first.
#' @examples
#' compare_models(fit_trials(read_trials(example_file()), "Major bleeding"))
#' @export
compare_models <- function(m) {
  i <- info(m); o <- i$options
  rows <- list(summary_row(m, "Main analysis"))
  add <- function(label, ...) {
    n <- utils::modifyList(o, list(...))
    if (!identical(n, o)) rows[[length(rows) + 1]] <<- try_row(refit(m, ...), label)
  }
  for (ms in setdiff(types[[i$type]]$measures, o$measure)) if (i$type != "generic") add(measure_names[[ms]], measure = ms, pooling = "Inverse")
  add("Common effect", model = "common")
  if (i$type == "binary") {
    add("Common effect, Mantel-Haenszel", model = "common", pooling = "MH")
    add("Common effect, Peto odds ratio", model = "common", pooling = "Peto", measure = "OR")
    if (any(xor(i$d$events_e == 0, i$d$events_c == 0))) for (z in c("TACC", "none")) add(c(TACC = "Treatment-arm continuity correction", none = "No continuity correction")[[z]], correction = z)
  }
  for (t in c("REML", "DL", "PM", "SJ")) for (c in c("Wald", "HK"))
    add(paste0("Random effects, ", t, ", ", if (c == "HK") "Hartung-Knapp" else "Wald"), model = "random", tau = t, ci = c)
  do.call(rbind, rows)
}

#' Leave-one-out analysis
#' @inheritParams compare_models
#' @return A data frame with one row per omitted study.
#' @examples
#' leave_one_out(fit_trials(read_trials(example_file()), "Major bleeding"))
#' @export
leave_one_out <- function(m) {
  s <- info(m)$s
  used <- pooled_rows(m)$study
  rows <- list(summary_row(m, "All studies"))
  if (length(used) > 1) rows <- c(rows, lapply(used, function(z) try_row(refit(m, s[s$study != z, ]), paste("Without", z))))
  do.call(rbind, rows)
}

#' Small-study effects (publication bias)
#'
#' @inheritParams compare_models
#' @param method `"Egger"`, `"Begg"`, `"Harbord"` or `"Peters"` (the last two
#'   for binary data).
#' @return A list with the test `p` value, the number of studies `k`, a
#'   trim-and-fill result `trimfill` and a plain-language `note`.
#' @examples
#' small_study_effects(fit_trials(read_trials(example_file()), "Major bleeding"))$note
#' @export
small_study_effects <- function(m, method = c("Egger", "Begg", "Harbord", "Peters")) {
  method <- match.arg(method)
  if (method %in% c("Harbord", "Peters") && info(m)$type != "binary")
    stop(method, "'s test needs event counts in two arms.", call. = FALSE)
  m0 <- refit(m, pooled_rows(m))
  if (m0$k < 3) return(list(p = NA, k = m0$k, trimfill = NULL, note = "At least 3 studies are needed."))
  p <- meta::metabias(m0, method.bias = method, k.min = 3)$pval
  tf <- tryCatch(meta::trimfill(m0), error = function(e) NULL)
  row <- NULL
  if (!is.null(tf)) {
    attr(tf, "ma") <- info(m0)
    row <- summary_row(tf, paste0("Trim and fill (", tf$k0, " studies added)"))
  }
  list(p = unname(p), k = m0$k, trimfill = row, note = paste0(
    method, "'s test: ", fmt_p(p), " (", m0$k, " studies).",
    if (m0$k < 10) " With fewer than 10 studies this test has little power and should not be used to rule out bias."))
}

#' Meta-regression on one covariate
#' @inheritParams compare_models
#' @param covariate Name of an extra column in the data, such as `year`.
#' @return A list with the coefficient `table`, the fitted `model` and a `note`.
#' @examples
#' m <- fit_trials(read_trials(example_file()), "Major bleeding")
#' meta_regression(m, "mean_age")$table
#' @export
meta_regression <- function(m, covariate) {
  if (!covariate %in% covariates(m)) stop("'", covariate, "' is not a covariate in these data.", call. = FALSE)
  # Regression uses a random-effects model whatever the main analysis
  s <- pooled_rows(m)
  s <- s[filled(s[[covariate]]), ]
  if (!anyNA(num(s[[covariate]]))) s[[covariate]] <- num(s[[covariate]])
  m0 <- refit(m, s, model = "random")
  used <- !is.na(m0$TE) & is.finite(m0$seTE)
  if (length(unique(s[[covariate]][used])) < 2) stop("The covariate has the same value in every study.", call. = FALSE)
  if (sum(used) < 3) stop("At least 3 studies are needed.", call. = FALSE)
  hk <- info(m)$options$ci == "HK"
  ci <- if (meta9()) list(method.random.ci = if (hk) "HK" else "classic") else list(hakn = hk)
  mr <- do.call(meta::metareg, c(list(m0, stats::as.formula(paste0("~ `", covariate, "`"))), ci))
  f <- if (m$sm %in% ratio_measures) exp else identity
  tab <- data.frame(term = gsub("`", "", rownames(mr$beta)), coefficient = f(as.vector(mr$beta)),
    lower = f(mr$ci.lb), upper = f(mr$ci.ub), p = mr$pval, row.names = NULL)
  tab$term[tab$term == "intrcpt"] <- "Intercept"
  list(table = tab, model = mr, note = paste0(
    if (m$sm %in% ratio_measures) paste0("Coefficients are ratios of ", m$sm, "s per 1-unit increase (or versus the reference category). ")
    else if (m$sm %in% c("PLOGIT", "ZCOR")) "Coefficients are on the transformed scale (logit or Fisher's z). "
    else "Coefficients are changes per 1-unit increase (or versus the reference category). ",
    sum(used), " studies.",
    if (sum(used) < 10) " Fewer than 10 studies: treat this as exploratory only."))
}
covariates <- function(m) setdiff(names(info(m)$d), c("study", "pop", "pe", "pc", number_cols))

#' Absolute effect per 1000 patients
#'
#' Applies the pooled RR or OR to a control-group risk.
#' @inheritParams compare_models
#' @param risk Control-group risk between 0 and 1. By default, all control
#'   events divided by all control patients.
#' @return A one-row data frame of events per 1000, or `NULL` if not applicable.
#' @examples
#' absolute_effect(fit_trials(read_trials(example_file()), "Major bleeding"))
#' @export
absolute_effect <- function(m, risk = NULL) {
  i <- info(m)
  if (i$type != "binary" || !m$sm %in% c("RR", "OR")) return(NULL)
  if (is.null(risk)) risk <- sum(i$d$events_c) / sum(i$d$n_c)
  if (!is.finite(risk) || risk <= 0 || risk >= 1) stop("'risk' must lie between 0 and 1.", call. = FALSE)
  r <- summary_row(m, "")
  x <- unlist(r[c("estimate", "lower", "upper")])
  new <- if (m$sm == "RR") pmin(risk * x, 1) else risk * x / (1 - risk + risk * x)
  dif <- 1000 * (new - risk)
  data.frame(control_per_1000 = 1000 * risk, intervention_per_1000 = 1000 * new[[1]],
             difference = dif[[1]], lower = dif[[2]], upper = dif[[3]])
}

fmt_p <- function(p) if (is.na(p)) "p not available" else if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)

#' Methods paragraph describing the analysis
#' @inheritParams compare_models
#' @return A character string to edit for your manuscript.
#' @examples
#' cat(methods_text(fit_trials(read_trials(example_file()), "Major bleeding")))
#' @export
methods_text <- function(m) {
  i <- info(m); o <- i$options; d <- i$d
  tau <- c(REML = "restricted maximum likelihood", DL = "the DerSimonian-Laird method", PM = "the Paule-Mandel method",
    ML = "maximum likelihood", SJ = "the Sidik-Jonkman method", HE = "the Hedges-Olkin method",
    HS = "the Hunter-Schmidt method", EB = "the empirical Bayes method")[[o$tau]]
  what <- c(RR = "risk ratios", OR = "odds ratios", RD = "risk differences", MD = "mean differences",
    SMD = "standardised mean differences (Hedges' g)", ROM = "ratios of means", IRR = "incidence rate ratios",
    HR = "hazard ratios", PLOGIT = "logit-transformed proportions", PRAW = "untransformed proportions",
    ZCOR = "Fisher's z-transformed correlations", MRAW = "means")[[m$sm]]
  pool <- c(Inverse = "inverse-variance", MH = "Mantel-Haenszel", Peto = "Peto")[[if (i$type == "binary") o$pooling else "Inverse"]]
  ev <- switch(i$type, binary = , rate = cbind(d$events_e, d$events_c), proportion = cbind(d$events, d$n - d$events))
  corr <- NULL
  if (!is.null(ev)) {
    zero <- rowSums(ev == 0)
    both <- i$type != "proportion" & zero == 2
    if (any(zero > 0 & !both) && o$pooling != "Peto") corr <- c(
      only0 = "A continuity correction of 0.5 was added only to studies with a zero count. ",
      all = "A continuity correction of 0.5 was added to all studies when any had a zero count. ",
      TACC = "A treatment-arm continuity correction was used for studies with a zero count. ",
      none = "No continuity correction was used; studies with a zero count that made the estimate undefined were not pooled. ")[[if (o$correction == "TACC" && i$type != "binary") "only0" else o$correction]]
    if (any(both) && m$sm %in% ratio_measures)
      corr <- paste0(corr, "Studies with no events in either arm were displayed but did not contribute to the pooled estimate. ")
  }
  paste0("We pooled ", what, " with 95% confidence intervals using ", pool, " ",
    c(random = "random-effects", common = "common-effect", both = "common-effect and random-effects")[[o$model]], " models. ",
    if (i$type == "generic") "Standard errors were derived from the reported 95% confidence intervals. ",
    "Between-study variance was estimated by ", tau,
    if (o$model != "common") paste0(", and ", if (o$ci == "HK") "Hartung-Knapp" else "Wald-type", " confidence intervals were calculated for random-effects estimates"), ". ",
    corr, "Heterogeneity was assessed with Cochran's Q and I\u00b2. ",
    if (isTRUE(m$prediction)) "A 95% prediction interval was calculated. ",
    if (!is.null(d$pop)) "Subgroups were compared with a test for subgroup differences. ",
    "Analyses used R version ", getRversion(), " with the meta package (version ", utils::packageVersion("meta"),
    "; Balduzzi et al., 2019), and figures were produced with trialforest (version ", utils::packageVersion("trialforest"), "; Belal and Mohamed, 2026).")
}
