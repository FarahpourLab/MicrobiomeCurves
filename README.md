# MicrobiomeCurves

<!-- badges: start -->
[![check-bioc](https://github.com/FarahpourLab/MicrobiomeCurves/actions/workflows/check-bioc.yaml/badge.svg)](https://github.com/FarahpourLab/MicrobiomeCurves/actions/workflows/check-bioc.yaml)
<!-- badges: end -->

<p align="justify">
MicrobiomeCurves is an R package that uses functional principal component analysis (FPCA) to impute missing samples in longitudinal microbiome data. A trajectory records one subject's values for one taxon over time. Each missing sample is imputed from the subject's own time points and the trajectories of other subjects.
</p>

<p align="justify">
For each taxon, the package fits an FPCA model to the subjects' centred log-ratio (CLR) trajectories and gives every imputed value a 95% prediction interval. The workflow vignette explains the method in detail.
</p>

![Missing samples, the fitted trajectory with its interval, and the completed table](man/figures/README-overview.png)

<p align="justify">
The figure traces three steps from missing samples to a completed table through the Issue, Method and Output panels. <b>Issue</b> marks missing samples in a grid of subjects by time points and pairs a subject's actual trajectory with the one drawn across a missing time point. <b>Method</b> shows one subject's result alongside the other subjects' trajectories in grey, with a yellow dot for the imputed sample and a blue band for its prediction interval. <b>Output</b> places the grid with every missing sample imputed above a downstream analysis of the completed data that clusters subjects by trajectory pattern.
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
The data contain counts for four taxa across six subjects at time points 0, 7 and 14. The code removes the row for SUB03 at time point 14 to leave a missing sample for the package to impute. The other subjects have samples at all three time points. Create the inputs in R.
</p>

```r
library(MicrobiomeCurves)

taxa <- c(
    "Bacteroides", "Faecalibacterium", "Bifidobacterium", "Akkermansia"
)
subjects <- paste0("SUB", sprintf("%02d", 1:6))
days <- c(0, 7, 14)

# One row per sample, naming its subject and its time point. Any column
# names will do. You name them in the call to mc_run().
meta <- expand.grid(
    SubjectID = subjects, Day = days,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
)
meta <- meta[order(meta$SubjectID, meta$Day), ]
meta$SampleID <- sprintf("S%03d", seq_len(nrow(meta)))
meta <- meta[, c("SampleID", "SubjectID", "Day")]
rownames(meta) <- NULL

# SUB03 missed the day 14 collection. That sample does not exist.
meta <- meta[!(meta$SubjectID == "SUB03" & meta$Day == 14), ]

# A taxa by samples matrix. Taxa in the row names, one column per sample,
# named however the sequencing run named it. Raw counts here.
set.seed(1)
counts <- matrix(
    rpois(length(taxa) * nrow(meta), lambda = c(420, 200, 80, 35)),
    nrow = length(taxa),
    dimnames = list(taxa, meta$SampleID)
)
```

Inspect the abundance table and metadata.

```r
counts[, 1:5]
#>                  S001 S002 S003 S004 S005
#> Bacteroides       407  388  413  411  432
#> Faecalibacterium  218  206  188  199  212
#> Bifidobacterium    91   86   74   88   86
#> Akkermansia        37   38   33   39   35

head(meta)
#>   SampleID SubjectID Day
#> 1     S001     SUB01   0
#> 2     S002     SUB01   7
#> 3     S003     SUB01  14
#> 4     S004     SUB02   0
#> 5     S005     SUB02   7
#> 6     S006     SUB02  14
```

<p align="justify">
Six subjects at three time points would give 18 samples. There are 17 samples because SUB03 has no sample at time point 14. The missing sample accounts for one value per taxon, or four imputed values. Pass both tables to <code>mc_run()</code>. Its main arguments are these.
</p>

- `sample_col`, `subject_col` and `time_col` name the metadata columns holding the sample names, the subjects and the time points. The model uses only the order of the time points, and 0, 7 and 14 give the same fit as 0, 1 and 2. The output keeps the time point values you gave.
- `abundance_type` is `"clr"`, the default, when the table already holds CLR values, or `"raw"` for counts or relative abundances. Raw values are transformed to CLR after zeros are replaced, as set by `pseudocount`.
- `C` sets the number of clusters of subjects for each taxon. With the default `C = NULL`, the package takes longer because it chooses the number for each taxon and fits the model within the cluster containing the subject with the missing sample. `C = 1` puts all subjects in one cluster and is the fastest setting.
- `group_col` names a metadata column holding conditions, such as treatment arms, and imputes each condition separately.
- `out_dir` names a directory for the result files described in the vignette. By default, nothing is written to disk.
- `use_outliers = TRUE` removes the trajectories that lie furthest from the others before the fit. The default is `FALSE`.
- `min_observed` is the smallest number of measured time points a subject needs, 2 by default. A subject with fewer stops the run with an error that names it.

The run below uses raw counts and `C = 1`.

```r
run <- mc_run(
    counts, meta,
    sample_col     = "SampleID",
    subject_col    = "SubjectID",
    time_col       = "Day",
    abundance_type = "raw",   # counts; use "clr" if already transformed
    C = 1                     # pool all subjects when fitting each taxon
)
#> Transforming raw abundances to centred log-ratios.
#> Design: 4 taxa, 17 samples, 6 subjects, 3 time points.
#>   time points, in order: 0, 7, 14
#>   missing: 1 of 18 subject-timepoints (5.6%).
#>     1 with no sample at all: SUB03 at 14
#> Detected 1 missing sample(s) across 6 subject(s) and 3 time point(s).
#> Creating 1 empty column(s) for absent samples.
#> Fitting FPCA model over 4 taxa ...
#> Done: 4 of 4 cell(s) imputed.
```

## Output

<p align="justify">
The completed table, <code>run$completed</code>, is on the CLR scale. It keeps the caller's sample names and preserves the measured values on that scale. A column is created only when a subject has no sample at a time point. Inspect SUB03's two measured samples alongside the column created for time point 14. In <code>run$metadata</code>, the row of the new sample gives its subject and time point and marks it as imputed.
</p>

```r
run$completed[, c("taxon", "S007", "S008", "SUB03_14")]
#>              taxon       S007       S008   SUB03_14
#> 1      Bacteroides  1.1974978  1.2426037  1.1927829
#> 2 Faecalibacterium  0.4594553  0.4000791  0.4506977
#> 3  Bifidobacterium -0.4492115 -0.3155409 -0.3439343
#> 4      Akkermansia -1.2077415 -1.3271418 -1.2338819

run$metadata[run$metadata$imputed, ]
#>      sample subject time time_label imputed SampleID SubjectID Day
#> 18 SUB03_14   SUB03   14         14    TRUE SUB03_14     SUB03  14
```

<p align="justify">
Use <code>mc_uncertainty()</code> to retrieve the imputed value and the lower and upper limits of its 95% prediction interval for Bacteroides.
</p>

```r
mc_uncertainty(run, "Bacteroides")
#>       subject time time_label  imputed    lower    upper         se
#> lower   SUB03   14         14 1.192783 1.052037 1.333529 0.07180932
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
