<!-- badges: start -->
[![check-bioc](https://github.com/FarahpourLab/MicrobiomeCurves/actions/workflows/check-bioc.yaml/badge.svg)](https://github.com/FarahpourLab/MicrobiomeCurves/actions/workflows/check-bioc.yaml)
<!-- badges: end -->

# MicrobiomeCurves

Microbial communities in a subject change over time, and sampling each subject repeatedly in a longitudinal study allows these changes to be followed. When a sample is missing, the subject's trajectory is incomplete for every taxon at that time point. MicrobiomeCurves is an R package that imputes missing samples using both the subject's other sampled time points and the trajectories of other subjects.

For each taxon, the package fits a functional principal component analysis (FPCA) model to centred log-ratio (CLR) trajectories, one per subject. With the default `C = NULL`, the fit uses the target subject's cluster based on these trajectories, and with `C = 1` it uses all subjects. The mean function averages that taxon's CLR values at each time point across the subjects in the fit. Eigenfunctions describe the main ways subjects' trajectories depart from the mean function over time and combine with it to give the imputed value, with weights derived from the subject's measured values at other time points. The eigenfunctions carry uncertainty in those weights to the missing time point, where it contributes to the standard error along with measurement error variance from the FPCA fit. On the CLR scale, the 95 per cent prediction interval extends 1.96 standard errors on either side of the imputed value.

The **Issue** panel marks missing samples in the grid and contrasts an actual trajectory with the one drawn across a missing time point. The **Method** panel illustrates the fit described above alongside one subject's measured samples and grey trajectories across subjects. A yellow dot marks the imputed sample and a blue band gives its prediction interval. The **Output** panel shows the completed grid above the subjects clustered by trajectory pattern.

![Missing samples, the fitted trajectory with its interval, and the completed table](man/figures/README-overview.png)

## Installation

MicrobiomeCurves requires R 4.5.0 or later.

```r
if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes")

remotes::install_github("FarahpourLab/MicrobiomeCurves",
                        build_vignettes = TRUE)
```

## Quick start

The data contain counts for four taxa across six subjects at time points 0, 7 and 14. The code removes the row for SUB03 at time point 14 to leave a missing sample for the package to impute. The other subjects have samples at all three time points. Create the inputs in R.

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

Six subjects at three time points would give 18 samples. There are 17 samples because SUB03 has no sample at time point 14. The missing sample accounts for one value per taxon, or four imputed values in the completed table. Pass both tables to `mc_run()` and specify the sample, subject and time point columns.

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

## What you get back

The completed table is on the CLR scale. It keeps the caller's sample names and preserves the measured values on that scale. A column is created only when a subject has no sample at a time point. Inspect SUB03's two measured samples alongside the column created for time point 14. The metadata row gives the subject and time point of the new sample and marks it as imputed.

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

Use `mc_uncertainty()` to retrieve the imputed value and the lower and upper limits of its 95 per cent prediction interval for Bacteroides.

```r
mc_uncertainty(run, "Bacteroides")
#>       subject time time_label  imputed    lower    upper         se
#> lower   SUB03   14         14 1.192783 1.052037 1.333529 0.07180932
```

By default, `mc_run()` writes nothing to disk. When you name a directory in `out_dir`, it writes the result files described in the vignette to that directory.

## Things to know before your first run

The default, `C = NULL`, lets the package choose the number of clusters for each taxon. This takes longer because the package clusters subjects for each taxon before fitting within the target subject's cluster. The quick start run uses `C = 1`, which pools every subject for each taxon and is the fastest setting.

The model uses only the order of the time points. For the quick start data, 0, 7 and 14 give the same fit as 0, 1 and 2. `run$completed` uses the time point values you gave to name created samples, and `run$metadata` reports those values.

## Downstream analyses

To look for similar patterns of response to an intervention, use `mc_cluster()` to cluster subjects by their completed trajectories. Use `mc_trends()` to test whether a taxon changes over time. For studies with multiple conditions, use `mc_compare()` to test whether the change differs between them. Pass `run$completed` and `run$metadata` as the abundance table and sample metadata for these three functions. Set `sample_col = "sample"`, `subject_col = "subject"`, `time_col = "time"` and `taxon_col = "taxon"`, and specify the condition column with `group_col` for `mc_compare()`. The function `mc_trend_plot()` draws the fitted trend from the result of `mc_trends()` or `mc_compare()` for a visual summary of how the taxon changes over the time points.

## Documentation

After the first run, open the workflow vignette for details on preparing inputs and what happens when you change the settings.

```r
vignette("MicrobiomeCurves-workflow", package = "MicrobiomeCurves")
```

## Citation

Retrieve the package citation from R.

```r
citation("MicrobiomeCurves")
```

## License

MicrobiomeCurves is licensed under GPL-3.
