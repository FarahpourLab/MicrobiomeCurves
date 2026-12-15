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

<p align="justify">
The figure traces three steps from missing samples to a completed table through the Issue, Method and Output panels. <b>Issue</b> marks missing samples in a grid of subjects by time points and pairs a subject's actual trajectory with the line drawn across a missing time point. The flat line makes the trajectory look stable and obscures the change. <b>Method</b> shows one subject's measured values as blue dots, the other subjects' trajectories in grey and the imputed sample as a yellow dot within a blue prediction band. The imputed value follows the subject's measurements and the shape shared by the other subjects, with the band showing the uncertainty of that value. <b>Output</b> shows the grid with every missing sample imputed. Below it, clustering subjects by trajectory pattern shows one way to use the completed data in downstream analyses.
</p>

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
The bundled shotgun metagenomic data give CLR abundances at species level for 64 infants with cystic fibrosis from the BONUS cohort (<a href="https://doi.org/10.1038/s41591-019-0714-x">Hayden et al. 2020, <i>Nature Medicine</i> 26, 215-221</a>). The seven time points at ages 3, 4, 5, 6, 8, 10 and 12 months are numbered 0 to 6. A missing-at-random mask removed 30% of the samples before bundling, leaving time points with missing values to impute.
</p>

<p align="justify">
<code>mc_demo_data()</code> returns an abundance table with taxa in rows and samples in columns, plus sample metadata with one row per sample naming its subject and time point. The arguments <code>n_subjects</code> and <code>n_taxa</code> set how many subjects and taxa to return. The call below takes the first 10 infants and the three taxa that vary most among their samples, <i>Bifidobacterium breve</i>, <i>Bifidobacterium longum</i> and <i>Veillonella atypica</i>. This keeps the run to a few seconds. Load the data and inspect the first three metadata rows.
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

Pass the abundance table and sample metadata to `mc_run()`. Its main arguments are listed below.

- `sample_col`, `subject_col` and `time_col` name the metadata columns holding the sample names, the subjects and the time points. Only the order of the time points enters the model. The output keeps the time point values you gave.
- `abundance_type` defaults to `"clr"`, which matches the CLR values in the bundled data. Use `"raw"` for counts or relative abundances. Raw values are transformed to CLR after zeros are replaced, as set by `pseudocount`.
- `C` sets the number of clusters of subjects for each taxon. The default, `C = 1`, puts all subjects in one cluster and is the fastest setting. With `C = NULL`, the package takes longer because it chooses the number for each taxon and fits the model within the cluster containing the subject with the missing sample.
- `group_col` names a metadata column holding conditions, such as treatment arms, and imputes each condition separately.
- `out_dir` names a directory for the result files described in the vignette. By default, nothing is written to disk.
- `use_outliers = TRUE` removes the trajectories that lie furthest from the others before the fit. The default is `FALSE`.
- `min_observed` is the smallest number of measured time points a subject needs, 2 by default. A subject with fewer stops the run with an error that names it.

The run below uses the default settings and names the three metadata columns.

```r
run <- mc_run(
    demo$abundance, demo$metadata,
    sample_col  = "sample",
    subject_col = "subject",
    time_col    = "time"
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
<code>run$completed</code> holds every measured and imputed value on the CLR scale, with one row per taxon in the order of <code>demo$abundance</code> and the caller's sample names. The run creates a column only when a subject has no sample at a time point. For infant B005, <code>LIB_004</code> and <code>LIB_005</code> are the samples at time points 3 and 5. The run names the column it creates for time point 4 <code>B005_4</code> from the subject and time point. Inspect these three columns.
</p>

```r
run$completed[, c("LIB_004", "LIB_005", "B005_4")]
#>      LIB_004  LIB_005   B005_4
#> 1  8.3500923 7.074724 2.945243
#> 2 -0.2042848 8.654539 1.801062
#> 3  1.9904648 6.236074 2.345317
```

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
