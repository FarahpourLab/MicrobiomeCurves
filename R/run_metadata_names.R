# Naming and describing samples the run had to create.
#
# A subject-timepoint with no sample has no name of the user's to carry, so
# one is built from the subject and the time. The name is made distinct from
# every real sample name, because the whole point is being able to tell an
# imputed sample from a measured one.

#' Name a column created for a subject-timepoint that had no sample
#'
#' @param cols Character vector of internal column names to name.
#' @param design The `mc_design` the run was built from.
#'
#' @return Character vector of names, one per entry of `cols`.
#'
#' @keywords internal
#' @noRd
mc_name_added <- function(cols, design) {
    parsed <- mc_parse_cols(cols)
    subject <- design$subjects[
        as.integer(sub("^s", "", parsed$rep))
    ]
    time <- design$times[parsed$time + 1L]

    base <- paste0(subject, "_", mc_time_label(design$axis, time))
    mc_make_distinct(base, design$map$sample)
}

#' Make generated names distinct from the real ones
#'
#' @description
#' A study could already contain a sample literally called `M01_7`, which
#' would make an imputed column indistinguishable from a measured one. Any
#' collision gets a suffix.
#'
#' @param proposed Character vector of generated names.
#' @param taken Character vector of names already in use.
#'
#' @return Character vector the same length as `proposed`.
#'
#' @keywords internal
#' @noRd
mc_make_distinct <- function(proposed, taken) {
    out <- proposed
    for (i in seq_along(out)) {
        candidate <- out[i]
        k <- 1L
        while (candidate %in% c(taken, out[-i])) {
            candidate <- paste0(proposed[i], "_imputed", if (k > 1L) k else "")
            k <- k + 1L
        }
        out[i] <- candidate
    }
    out
}

#' Extend the metadata with a row for each created sample
#'
#' @param design The `mc_design` the run was built from.
#' @param added Character vector of internal column names that were created.
#' @param labels Character vector of the final names of every output column.
#'
#' @return The design's metadata with one further row per created sample,
#'   carrying `imputed = TRUE`.
#'
#' @keywords internal
#' @noRd
mc_extend_metadata <- function(design, added, labels) {
    md <- design$metadata
    if (length(added) == 0) {
        return(md)
    }

    new_names <- mc_name_added(added, design)
    parsed <- mc_parse_cols(added)

    extra <- data.frame(
        sample = new_names,
        subject = design$subjects[as.integer(sub("^s", "", parsed$rep))],
        time = design$times[parsed$time + 1L],
        time_label = mc_time_label(
            design$axis, design$times[parsed$time + 1L]
        ),
        imputed = rep(TRUE, length(added)),
        stringsAsFactors = FALSE
    )

    out <- rbind(md, extra)
    rownames(out) <- NULL
    out
}

#' Carry the caller's own metadata columns onto the returned metadata
#'
#' @description
#' The run's metadata is built from the design, which keeps only what the
#' model needs. Everything else the caller supplied, an arm, a sex, a batch,
#' would be lost, and the first thing anyone does with a completed table is
#' analyse it against those columns. Each of them is appended, after the
#' run's own five.
#'
#' A created sample has no row of the caller's to copy. Its sample, subject
#' and time columns are filled from what the run knows. Any other column is
#' filled when it holds one value across that subject's measured samples,
#' which is what an arm or a sex looks like, and left `NA` when it varies,
#' which is what a batch or a collection date looks like. A value the run
#' cannot know is not guessed.
#'
#' A column of the caller's that shares a name with one of the run's own is
#' left out with a warning, unless it is the caller's sample, subject or
#' time column under that same name, in which case it holds what the run's
#' column already holds.
#'
#' @param run The `mc_run` object, after [mc_restore_names()].
#' @param metadata The metadata as the caller supplied it.
#' @param sample_col,subject_col,time_col Column names within `metadata`.
#'
#' @return `run`, with the caller's columns appended to `run$metadata`.
#'
#' @keywords internal
#' @noRd
mc_carry_metadata <- function(run, metadata, sample_col, subject_col,
                              time_col) {
    md <- run$metadata
    user <- as.data.frame(metadata, stringsAsFactors = FALSE)
    idx <- match(as.character(md$sample), as.character(user[[sample_col]]))
    own <- c(sample = sample_col, subject = subject_col, time = time_col)

    for (cn in names(user)) {
        if (cn %in% names(md)) {
            if (!identical(unname(own[cn]), cn)) {
                warning(
                    "Metadata column '", cn, "' has the same name as a ",
                    "column the run adds, and is left out of run$metadata. ",
                    "Rename it to keep it.",
                    call. = FALSE
                )
            }
            next
        }
        md[[cn]] <- mc_carry_column(user[[cn]], cn, idx, md, own)
    }

    run$metadata <- md
    run
}

#' One caller column, aligned to the run's metadata rows
#'
#' @param x The column as the caller supplied it.
#' @param cn Its name.
#' @param idx For each row of the run's metadata, the matching row of the
#'   caller's metadata, or `NA` for a created sample.
#' @param md The run's metadata.
#' @param own Named character vector giving the caller's sample, subject and
#'   time column names.
#'
#' @return The column, one entry per row of `md`, of the caller's own type.
#'
#' @keywords internal
#' @noRd
mc_carry_column <- function(x, cn, idx, md, own) {
    is_sample <- identical(cn, own[["sample"]])
    # A created sample's name is new, and would be no level of a factor.
    if (is_sample && is.factor(x)) {
        x <- as.character(x)
    }

    out <- x[idx]
    measured <- which(!is.na(idx))

    for (r in which(is.na(idx))) {
        if (is_sample) {
            out[r] <- md$sample[r]
        } else if (identical(cn, own[["time"]])) {
            # Every time point on the grid was measured in some subject, so
            # the caller's own spelling of it can be read from there.
            same <- measured[md$time[measured] == md$time[r]]
            out[r] <- if (length(same) > 0L) x[idx[same[1L]]] else NA
        } else {
            mine <- x[idx[measured[md$subject[measured] == md$subject[r]]]]
            v <- unique(mine[!is.na(mine)])
            out[r] <- if (length(v) == 1L) v else NA
        }
    }
    out
}
