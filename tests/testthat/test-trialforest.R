ex <- read_trials(example_file())
stroke <- ex[ex$outcome == "Stroke or systemic embolism", ]
fit <- function(o, ...) fit_trials(ex, o, ma_options(...))
png_file <- function() tempfile(fileext = ".png")

test_that("the example workbook covers every data type without errors", {
  expect_false("error" %in% check_trials(ex)$level)
  got <- vapply(unique(ex$outcome), function(o) available_measures(ex, o)[1], "")
  expect_setequal(got, c("RR", "MD", "IRR", "HR", "PLOGIT", "ZCOR", "MRAW"))
})

test_that("pooled results agree with the metafor package", {
  skip_if_not_installed("metafor")
  outcome <- c(RR = "Major bleeding", OR = "Major bleeding", MD = "Hospital stay (days)", SMD = "Hospital stay (days)",
    ROM = "Hospital stay (days)", IRR = "Hospital admissions", HR = "All-cause death", PLOGIT = "Prevalence of AF",
    PRAW = "Prevalence of AF", ZCOR = "AF burden and LA size", MRAW = "CHA2DS2-VASc score")
  for (ms in names(outcome)) for (tau in c("REML", "DL", "PM", "SJ")) for (ci in c("Wald", "HK")) {
    m <- fit(outcome[[ms]], measure = ms, tau = tau, ci = ci)
    d <- attr(m, "ma")$d
    if (!is.null(d$events_c)) d <- d[d$events_e + d$events_c > 0, ]
    es <- switch(ms,
      RR = , OR = metafor::escalc(ms, ai = events_e, n1i = n_e, ci = events_c, n2i = n_c, data = d, add = 0.5, to = "only0"),
      MD = , ROM = metafor::escalc(ms, m1i = mean_e, sd1i = sd_e, n1i = n_e, m2i = mean_c, sd2i = sd_c, n2i = n_c, data = d),
      SMD = metafor::escalc("SMD", m1i = mean_e, sd1i = sd_e, n1i = n_e, m2i = mean_c, sd2i = sd_c, n2i = n_c, data = d),
      IRR = metafor::escalc("IRR", x1i = events_e, t1i = time_e, x2i = events_c, t2i = time_c, data = d),
      HR = data.frame(yi = log(d$estimate), vi = (log(d$upper / d$lower) / (2 * qnorm(0.975)))^2),
      PLOGIT = metafor::escalc("PLO", xi = events, ni = n, data = d),
      PRAW = metafor::escalc("PR", xi = events, ni = n, data = d),
      ZCOR = metafor::escalc("ZCOR", ri = r, ni = n, data = d),
      MRAW = metafor::escalc("MN", mi = mean, sdi = sd, ni = n, data = d))
    r <- metafor::rma(yi, vi, data = es, method = tau, test = if (ci == "HK") "knha" else "z",
                      control = list(maxiter = 1000))
    # The two packages use slightly different variance formulas for the SMD
    tol <- if (ms == "SMD") 0.02 else 1e-3
    expect_equal(c(m$TE.random, m$lower.random, m$upper.random), c(as.numeric(r$beta), r$ci.lb, r$ci.ub),
                 tolerance = tol, info = paste(ms, tau, ci))
  }
})

test_that("Mantel-Haenszel and Peto agree with metafor", {
  skip_if_not_installed("metafor")
  d <- stroke[stroke$events_e > 0 & stroke$events_c > 0, ]
  m <- fit_trials(d, options = ma_options("OR", "common", "MH"))
  r <- metafor::rma.mh(ai = d$events_e, n1i = d$n_e, ci = d$events_c, n2i = d$n_c, measure = "OR")
  expect_equal(m$TE.common, as.numeric(r$beta), tolerance = 1e-6)
  m <- fit_trials(d, options = ma_options("OR", "common", "Peto"))
  r <- metafor::rma.peto(ai = d$events_e, n1i = d$n_e, ci = d$events_c, n2i = d$n_c)
  expect_equal(m$TE.common, as.numeric(r$beta), tolerance = 1e-6)
  expect_error(fit_trials(d, options = ma_options("RR", pooling = "Peto")), "odds ratios")
})

test_that("zero-event rules are applied", {
  m <- fit_trials(stroke)
  at <- function(z) m$studlab == paste("Hypothetical trial", z)
  expect_equal(m$TE[at("E")], log((3.5 / 421) / (0.5 / 416)), tolerance = 1e-3)
  expect_equal(m$w.random[at("G")], 0)
  expect_equal(m$TE[at("A")], log((9 / 600) / (12 / 610)))
  expect_equal(m$k, 6)
  expect_equal(fit_trials(stroke, options = ma_options(correction = "none"))$k, 5)
})

test_that("prediction interval needs three informative studies", {
  expect_true(fit_trials(stroke)$prediction)
  expect_false(fit_trials(stroke[c(1, 2, 7), ])$prediction)
  expect_false(fit_trials(stroke, options = ma_options(model = "common"))$prediction)
})

test_that("bad data are caught", {
  err <- function(d) { x <- check_trials(d); x$message[x$level == "error"] }
  chg <- function(d, col, v, i = 1) { d[[col]][i] <- v; d }
  expect_match(err(chg(stroke, "events_e", 9999)), "exceed", all = FALSE)
  expect_error(fit_trials(chg(stroke, "events_e", 9999)), "exceed")
  expect_match(err(chg(stroke, "n_e", NA)), "Missing", all = FALSE)
  expect_match(err(chg(stroke, "events_e", 1.5)), "whole", all = FALSE)
  expect_match(err(chg(stroke, "events_e", -1)), "whole", all = FALSE)
  expect_match(err(chg(stroke, "n_c", "x")), "non-numeric", all = FALSE)
  expect_match(err(rbind(stroke, stroke[1, ])), "more than once", all = FALSE)
  expect_match(err(chg(stroke, "pop", "")), "No subgroup", all = FALSE)
  z <- stroke; z$events_e <- 0; z$events_c <- 0
  expect_match(err(z), "nothing can be pooled", all = FALSE)
  expect_match(err(stroke[0, ]), "no data", all = FALSE)
  expect_match(err(stroke[c("study", "events_e")]), "do not match", all = FALSE)
  hr <- ex[ex$outcome == "All-cause death", ]
  expect_match(err(chg(hr, "lower", 0.9)), "inside", all = FALSE)
  expect_match(err(chg(hr, "lower", -0.2)), "above 0", all = FALSE)
  expect_match(err(chg(hr, "measure", "OR")), "Different effect", all = FALSE)
  expect_match(check_trials(chg(hr, "upper", 3))$message, "not centred", all = FALSE)
  los <- ex[ex$outcome == "Hospital stay (days)", ]
  expect_match(check_trials(chg(los, "sd_e", 0.2))$message, "standard error", all = FALSE)
  expect_match(err(chg(los, "sd_e", 0)), "above 0", all = FALSE)
})

test_that("older and friendly column names work", {
  d <- data.frame(Trial = c("A", "B", NA), `Events intervention` = c(3, 5, NA), ND = c(50, 60, NA),
                  ec = c(6, 9, NA), `Total control` = c(50, 61, NA), check.names = FALSE)
  m <- fit_trials(d)
  expect_equal(m$k, 2)
  expect_true(file.exists(save_forest(m, png_file(), dpi = 50)))
})

test_that("every plot draws for every data type and model", {
  for (o in unique(ex$outcome)) for (mod in c("random", "common", "both")) {
    m <- fit(o, model = mod)
    kinds <- c("forest", "funnel", "leave_one_out", "cumulative", "baujat", "drapery",
               if (attr(m, "ma")$type == "binary") "labbe")
    for (k in kinds) expect_true(file.exists(save_plot(m, png_file(), k, dpi = 40)), info = paste(o, mod, k))
    expect_gt(nrow(compare_models(m)), 3)
    expect_equal(nrow(leave_one_out(m)), m$k + 1)
    expect_match(methods_text(m), "^We pooled")
  }
  for (a in list("auto", c(0.2, 5))) expect_true(file.exists(save_forest(fit("Major bleeding"), png_file(), forest_style(axis = a), dpi = 40)))
  for (s in c("data", "effect", "weight", "year")) expect_true(file.exists(save_forest(fit("Major bleeding"), png_file(), forest_style(sort = s), dpi = 40)))
})

test_that("small-study tests, regression and absolute effects work", {
  m <- fit("Prevalence of AF")
  expect_true(is.finite(small_study_effects(m)$p))
  expect_error(small_study_effects(m, "Harbord"), "two arms")
  expect_match(small_study_effects(fit("Major bleeding"))$note, "fewer than 10")
  r <- meta_regression(m, "mean_age")
  d <- attr(m, "ma")$d
  es <- metafor::escalc("PLO", xi = events, ni = n, data = d)
  chk <- metafor::rma(yi, vi, mods = ~ mean_age, data = es)
  expect_equal(r$table$coefficient, as.vector(chk$beta), tolerance = 1e-4)
  expect_true(file.exists(save_plot(m, png_file(), "bubble", covariate = "mean_age", dpi = 40)))
  expect_true(file.exists(save_plot(fit("Major bleeding"), png_file(), "bubble", covariate = "year", dpi = 40)))
  expect_error(meta_regression(m, "nope"), "not a covariate")
  a <- absolute_effect(fit("Major bleeding"), risk = 0.02)
  expect_equal(a$intervention_per_1000, 20 * exp(fit("Major bleeding")$TE.random))
  expect_null(absolute_effect(m))
})

test_that("exported scripts draw exactly the same figure", {
  skip_on_cran()
  cases <- c(lapply(unique(ex$outcome), function(o) list(fit(o), forest_style())),
    list(list(fit("Major bleeding", measure = "OR", model = "both", pooling = "MH", ci = "HK"),
              forest_style("Drug \"X\"", "Placebo", higher_is_better = TRUE, sort = "weight", axis = "auto")),
         list(fit("Major bleeding", correction = "TACC"), forest_style(sort = "year", show_tau2 = TRUE))))
  for (v in cases) {
    dir <- tempfile(); dir.create(dir)
    f1 <- save_forest(v[[1]], file.path(dir, "pkg.png"), v[[2]])
    old <- setwd(dir)
    capture.output(suppressWarnings(suppressMessages(
      source(textConnection(r_script(v[[1]], v[[2]], "script.png")), local = new.env()))))
    setwd(old)
    expect_identical(unname(tools::md5sum(f1)), unname(tools::md5sum(file.path(dir, "script.png"))), info = v[[1]]$title)
  }
})

test_that("export covers every outcome", {
  dir <- tempfile()
  f <- export_all(ex, dir, higher_is_better = "Major bleeding", measures = c("Major bleeding" = "OR"))
  expect_true(all(file.exists(f)))
  r <- utils::read.csv(file.path(dir, "results.csv"))
  expect_setequal(unique(r$outcome), unique(ex$outcome))
  expect_equal(r$measure[r$outcome == "Major bleeding"][1], "OR")
  expect_error(export_all(ex, dir, higher_is_better = "Typo"), "Unknown")
  expect_equal(trialforest:::safe_name(c("A/B", "a b", "%")), c("A_B", "a_b_2", "outcome"))
})

test_that("labels follow the house style", {
  expect_equal(trialforest:::favors(forest_style()), c("Favors DOAC", "Favors control"))
  expect_warning(save_forest(fit_trials(stroke), png_file(), forest_style(control = "No oral anticoagulation"), dpi = 50), "overlap")
})

test_that("the app starts and draws", {
  app <- system.file("app", package = "trialforest")
  shiny::testServer(app, {
    session$setInputs(outcome = "Major bleeding", measure = "RR", model = "random", pooling = "Inverse", tau = "REML",
      ci = "Wald", pi = TRUE, sub = TRUE, corr = "only0", int = "DOAC", ctl = "Control", good = FALSE,
      sort = "name", axis = "house", tau2 = FALSE)
    expect_equal(fit()$k, 6)
    expect_match(output$compare, "Main analysis")
    expect_match(output$code, "metabin")
  })
})

test_that("rate studies with no events in either arm are not pooled", {
  d <- ex[ex$outcome == "Hospital admissions", ]
  z <- d[1, ]; z$study <- "Zero"; z$events_e <- 0; z$events_c <- 0
  m <- fit_trials(rbind(d, z)); m0 <- fit_trials(d)
  expect_equal(m$k, m0$k)
  expect_equal(m$TE.random, m0$TE.random)
  expect_equal(nrow(leave_one_out(m)), m$k + 1)
})
