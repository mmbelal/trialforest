# trialforest

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25790529.svg)](https://doi.org/10.5281/zenodo.25790529)

**[Open Trialforest in your browser](https://mmbelal.github.io/trialforest/)** (nothing to install)

One spreadsheet of study data in; a consistent set of meta-analyses and forest plots out, each with the R code and methods paragraph that go with it.

There are two versions:

- **Web page** (`docs/`): runs in the browser, nothing to install. Data stays on the user's device. Covers pairwise, single-group, network, diagnostic accuracy, multilevel, dose-response, Bayesian and trial sequential analysis, plus Excel templates, data checks, risk-of-bias plots, guided GRADE ratings, a PRISMA flow diagram, data converters and a single download of all results.
- **R package**: pairwise and single-group analysis only. It also has drapery plots and PDF or TIFF files.

## Plot styles

The default is the **Belal style**: event percentages per arm, blue study squares, red pooled diamonds and coloured "Favors" labels. The web page also offers layouts modelled on RevMan 5, JAMA, BMJ and the default of the R package meta, and every shape, colour and column can be changed. These layouts are independent recreations and are not endorsed by Cochrane, JAMA or BMJ.

## Install the R package

```r
install.packages("remotes")
remotes::install_github("mmbelal/trialforest")
```

## Use the app

```r
trialforest::run_app()
```

## Use from R

```r
library(trialforest)
d <- read_trials("my_data.xlsx")
check_trials(d)
m <- fit_trials(d, "Major bleeding", ma_options(measure = "OR", ci = "HK"))
save_forest(m, "bleeding.png")
compare_models(m); leave_one_out(m); small_study_effects(m)
meta_regression(m, "mean_age")
save_plot(m, "funnel.png", "funnel")
export_all(d, "figures")          # every outcome
```

## Data layout

One row per study per outcome. The data type is recognised from the columns. `example_file()` gives a workbook with one sheet per type (all data invented).

| Data | Columns | Measures |
|---|---|---|
| Event counts | `events_e, n_e, events_c, n_c` | RR, OR, RD |
| Means | `mean_e, sd_e, n_e, mean_c, sd_c, n_c` | MD, SMD, ROM |
| Rates | `events_e, time_e, events_c, time_c` | IRR |
| Reported estimates | `estimate, lower, upper` (95% CI), `measure` | HR, RR, OR, IRR, MD, SMD, RD |
| Proportions | `events, n` | logit or untransformed |
| Correlations | `r, n` | Fisher's z |
| Single means | `mean, sd, n` | mean |

Optional: `outcome`, `pop` (subgroup), `year` (cumulative plot), and any other column for meta-regression.

## Not covered

Individual-participant-data, component network, survival-curve and genetic meta-analysis.

## Statistical methods

Defaults: inverse variance, random effects with REML, Wald intervals, 0.5 added only to studies with a zero count, and a prediction interval with at least 3 pooled studies. All models are fitted by the [meta](https://CRAN.R-project.org/package=meta) package; the tests compare results with [metafor](https://CRAN.R-project.org/package=metafor).

## How the web page is checked

The web page has its own calculation code (`docs/engine.js`). `tools/` holds the scripts that compare it with the R package on random datasets: run `Rscript tools/gen.R 1`, then `node tools/check.js` from the repository folder. For the other analysis types, run `Rscript tools/gen2.R 1 20` and `node tools/check2.js` (needs the R packages netmeta, metafor and gsDesign). For the Cochrane rule, heterogeneity intervals, rare-event models and diagnostic comparisons, run `Rscript tools/gen3.R 1 30` and `node tools/check3.js` (needs meta, metafor, lme4 and BiasedUrn). When heterogeneity is close to zero, the standard errors of metafor's rare-event model can fail; the comparison then uses its fixed-effect version. Differences of about 0.1% can appear because the two use different convergence limits.

## Authors

- Mohamed Mohamed Belal, Faculty of Medicine, Alexandria University, Alexandria, Egypt ([ORCID](https://orcid.org/0000-0002-8688-0349)), maintainer
- Hadir Mustafa Mohamed, Faculty of Medicine, Alexandria University, Alexandria, Egypt ([ORCID](https://orcid.org/0009-0007-5201-2993))

## Citation

Belal MM, Mohamed HM. trialforest: consistent, reproducible forest plots and meta-analyses. Version 1.0.0. Zenodo; 2026. https://doi.org/10.5281/zenodo.25790529

Please also cite `meta`: Balduzzi S, Rücker G, Schwarzer G. How to perform a meta-analysis with R: a practical tutorial. Evid Based Ment Health. 2019;22:153-160.

## Use of AI

The code and documentation were written with Claude (Anthropic), from a plot style and analysis specification supplied by the authors.

## Licence

GPL-3. See `LICENSE.md`.
