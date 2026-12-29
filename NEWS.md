# trialforest 1.0.0

* First public release. The calculations are the same as in 0.4.3.

# trialforest 0.4.3

* Works with version 9 of the R package meta, which changed its default forest plot layout and its handling of zero events in Mantel-Haenszel analyses. Plots, pooled results and exported R scripts are the same with meta 8 and meta 9.
* Fixed: leave-one-out and cumulative plots could stop with an error in meta 9.

# trialforest 0.4.2

* Web page: invented examples now give way to empty tables once you open or type your own data; the Example button brings them back on any page.
* Web page: the PRISMA page starts empty, lists the numbers still missing, and shows the example-data banner when its example is loaded. The banner also appears on the GRADE, All outcomes and Check my data pages.

# trialforest 0.4.1

* Web page: PRISMA flow diagram redrawn in the coloured PRISMA 2020 layout, with counts for each database and register.
* Web page: a reason for every GRADE downgrade or upgrade, shown as lettered notes under the summary of findings table and kept when it is copied to Word or saved.

# trialforest 0.4.0

* Web page: Cochrane settings in one click (REML; Hartung-Knapp only when the estimated between-study variance is above zero with more than two studies; matching I² and prediction interval).
* Web page: confidence intervals for the between-study variance (Q-profile) and I², in a Heterogeneity tab and optionally under the forest plot.
* Web page: exact random-effects models for rare events (GLMM) for odds ratios, incidence rate ratios and proportions, with no continuity correction.
* Web page: diagnostic accuracy by subgroup or test, and against a continuous covariate, with subtotals, grouped SROC plots and likelihood-ratio tests.
* R package: no changes to the calculations.

# trialforest 0.3.0

* Web page: network, diagnostic accuracy, multilevel, dose-response, Bayesian and trial sequential analysis; trim and fill; meta-regression with several covariates; risk-of-bias plots; PRISMA flow diagram; summary of findings; converters; project files; plot style panel (marker and pooled shapes, colours, fonts, sizes, spacing, columns; Belal, RevMan 5, JAMA, BMJ and meta layouts).
* Web page: new design with a home screen, side menu, separate Data and Results views, a drawn result banner, picture buttons for plot styles, three colour themes and automatic recognition of the analysis type from column names.
* Web page: Excel templates for every analysis and one workbook that loads a whole review; automatic calculation of means, SDs and events from medians, SEs, intervals and percentages; checks across outcomes; leaving studies out; subgroups by any column; outlier and risk-of-bias sensitivity analyses; risk-of-bias lights on forest plots; all-outcomes figure; guided GRADE ratings; one download of all results.
* R package: no changes to the calculations.

# trialforest 0.2.1

* Fixed: incidence-rate studies with no events in either arm are no longer pooled.

# trialforest 0.2.0

* Seven data types and twelve effect measures; common-effect, Mantel-Haenszel and Peto models; eight variance estimators.
* Model comparison, publication bias, meta-regression, cumulative and influence plots, absolute effects.
* Column names are now `events_e, n_e, events_c, n_c`; the old `ed, nd, ec, nc` still work.

# trialforest 0.1.0

* First version: house-style forest plots, data checks, sensitivity analyses, batch export and a Shiny app.
