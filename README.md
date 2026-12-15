# MicrobiomeCurves

<!-- badges: start -->
[![quick-tests](https://github.com/FarahpourLab/MicrobiomeCurves/actions/workflows/quick-tests.yaml/badge.svg)](https://github.com/FarahpourLab/MicrobiomeCurves/actions/workflows/quick-tests.yaml)
<!-- badges: end -->

<p align="justify">
MicrobiomeCurves is an R package that uses functional principal component analysis (FPCA) to impute missing samples in longitudinal microbiome data. A trajectory records one subject's values for one taxon over time. Each missing sample is imputed from the subject's own time points and the trajectories of other subjects.
</p>

<p align="justify">
For each taxon, the package fits an FPCA model to the subjects' centred log-ratio (CLR) trajectories and gives every imputed value a 95% prediction interval. The workflow vignette explains the method in detail.
</p>

![Missing samples, the fitted trajectory with its interval, and the completed table](man/figures/README-overview.png)

## Installation

MicrobiomeCurves requires R 4.5.0 or later.

```r
if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes")

remotes::install_github("FarahpourLab/MicrobiomeCurves",
                        build_vignettes = TRUE)
```

## Usage

<p align="justify">
The code below loads MicrobiomeCurves and retrieves its bundled data with <code>mc_demo_data()</code>. The data contain species-level CLR abundances from infants with cystic fibrosis in the BONUS cohort (<a href="https://doi.org/10.1038/s41591-019-0714-x">Hayden et al. 2020, <i>Nature Medicine</i> 26, 215-221</a>), with a random subset of samples removed to leave values to impute. The function returns an abundance table with taxa in rows and samples in columns, plus metadata with one row per sample naming its subject and time point.
</p>

```r
library(MicrobiomeCurves)

demo <- mc_demo_data(n_taxa = 3, n_subjects = 10)

head(demo$metadata[, c("sample", "subject", "time")], 3)
#>    sample subject time
#> 1 LIB_001    B005    0
#> 2 LIB_002    B005    1
#> 3 LIB_003    B005    2
```

`mc_run()` takes the abundance table and the sample metadata. Its main arguments are listed below.

- `sample_col`, `subject_col` and `time_col` name the metadata columns holding the sample names, the subjects and the time points. Only the order of the time points enters the model.
- `abundance_type` defaults to `"clr"`, which matches the CLR values in the bundled data. Use `"raw"` for counts or relative abundances. Raw values are transformed to CLR after zeros are replaced, as set by `pseudocount`.
- `C` determines which subjects inform the FPCA model used to impute a missing value. The default and fastest setting, `C = 1`, uses a single model fitted to all subjects' trajectories to impute every missing value for a taxon. With a whole number above 1, the package forms that many clusters of subjects with similar trajectories for the taxon and fits the model within the cluster of the subject with the missing value. If that cluster contains a single subject, the fit uses all available trajectories. The slowest setting, `C = NULL`, takes the same approach after comparing cluster counts from 2 to 8 for each taxon and choosing the one that best separates the clusters.
- `group_col` names a metadata column holding conditions, such as treatment arms, and imputes each condition separately.
- `out_dir` names a directory for the result files described in the vignette. By default, nothing is written to disk.
- `use_outliers = TRUE` removes the trajectories that lie furthest from the others before the fit. The default is `FALSE`.
- `min_observed` is the smallest number of measured time points a subject needs, 2 by default. A subject with fewer stops the run with an error that names it.

To impute the missing samples, call `mc_run()` with these arguments.

```r
run <- mc_run(
    demo$abundance, demo$metadata,
    sample_col     = "sample",
    subject_col    = "subject",
    time_col       = "time",
    abundance_type = "clr",
    pseudocount    = "auto",
    C              = 1,
    group_col      = NULL,
    out_dir        = NULL,
    use_outliers   = FALSE,
    min_observed   = 2
)
#> Design: 3 taxa, 50 samples, 10 subjects, 7 time points.
#>   time points, in order: 0, 1, 2, 3, 4, 5, 6
#>   missing: 20 of 70 subject-timepoints (28.6%).
#>     20 with no sample at all: B005 at 4, B029 at 0, B029 at 1, B029 at 4, B029 at 5, B029 at 6... (14 more)
#> Detected 20 missing sample(s) across 10 subject(s) and 7 time point(s).
#> Creating 20 empty column(s) for absent samples.
#> Fitting FPCA model over 3 taxa ...
#>   20/60 cell(s) imputed
#>   40/60 cell(s) imputed
#> Done: 60 of 60 cell(s) imputed.
```

## Output

<p align="justify">
<code>run$completed</code> holds every measured and imputed value on the CLR scale, with one row per taxon in the order of <code>demo$abundance</code> and the caller's sample names.
</p>

<p align="justify">
<code>run$metadata</code> keeps the caller's metadata columns and has one row per sample, including those created during imputation. Each new row gives the subject and time point and is marked as imputed. Inspect the first three rows marked this way.
</p>

```r
head(run$metadata[run$metadata$imputed, c("sample", "subject", "time", "imputed")], 3)
#>    sample subject time imputed
#> 51 B005_4    B005    4    TRUE
#> 52 B122_2    B122    2    TRUE
#> 53 B122_5    B122    5    TRUE
```

<p align="justify">
<code>mc_uncertainty()</code> returns each imputed value for a taxon with its standard error and the lower and upper limits of its 95% prediction interval. Request the first taxon, <i>Bifidobacterium breve</i>.
</p>

```r
head(mc_uncertainty(run, rownames(demo$abundance)[1]), 3)
#>   subject time time_label  imputed      lower    upper       se
#> 1    B005    4          4 2.945243 -0.9053681 6.795855 1.964598
#> 2    B122    2          2 1.392245 -3.5065135 6.291003 2.499367
#> 3    B122    5          5 1.728378 -2.5342824 5.991038 2.174827
```

## Downstream analysis

<p align="justify">
Pass <code>run$completed</code> as the abundance table and <code>run$metadata</code> as its sample metadata to these functions, with <code>sample_col = "sample"</code>, <code>subject_col = "subject"</code>, <code>time_col = "time"</code> and <code>taxon_col = "taxon"</code>.
</p>

- `mc_cluster()` clusters subjects by their completed trajectories, to look for similar patterns of response to an intervention.
- `mc_trends()` tests whether a taxon changes over time.
- `mc_compare()` tests whether that change differs between conditions, named by the column given in `group_col`.
- `mc_trend_plot()` draws the fitted trend from the result of `mc_trends()` or `mc_compare()`.

## Documentation

<p align="justify">
After the first run, open the workflow vignette for details on preparing inputs and what happens when you change the settings.
</p>

```r
vignette("MicrobiomeCurves-workflow", package = "MicrobiomeCurves")
```

## Getting help

Report bugs and ask questions on the [GitHub issue tracker](https://github.com/FarahpourLab/MicrobiomeCurves/issues).

## Citation

Retrieve the package citation from R.

```r
citation("MicrobiomeCurves")
```

## License

MicrobiomeCurves is licensed under GPL-3.
