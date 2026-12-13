#' @keywords internal
#' @noRd
#' @importFrom SummarizedExperiment assay assayNames
#'
.filterPositionsByCoverage <- function(se, assayName = "Nvalid", minCov = 1,
                                       minNbrSamples = NULL) {
    .assertVector(x = se, type = "SummarizedExperiment")
    .assertScalar(x = assayName, type = "character",
                  validValues = assayNames(se))
    .assertScalar(x = minCov, type = "numeric")
    .assertScalar(x = minNbrSamples, type = "numeric", allowNULL = TRUE)

    # If assayName is a read-level assay, first calculate the number of
    # non-NA values in each row
    if (assayName %in% getReadLevelAssayNames(se)) {
        mat <- assay(flattenReadLevelAssay(se, assayName = assayName,
                                           statistics = "Nvalid", keepReads = FALSE,
                                           verbose = FALSE),
                     "Nvalid")
    } else {
        mat <- assay(se, assayName)
    }

    if (is.null(minNbrSamples)) {
        ## use the total coverage (sum across all samples)
        keep <- which(rowSums(mat) >= minCov)
    } else {
        keep <- which(rowSums(mat >= minCov) >= minNbrSamples)
    }

    se[keep, ]
}

#' @keywords internal
#' @noRd
#' @importFrom SummarizedExperiment rowData
#' @importFrom Biostrings vcountPattern
#' @importFrom IRanges width
#' @importFrom BiocGenerics nrow
#' @importFrom cli cli_abort
#'
.keepPositionsBySequenceContext <- function(se, sequenceContext = NULL) {
    .assertVector(x = se, type = "SummarizedExperiment")
    .assertVector(x = sequenceContext, type = "character", allowNULL = TRUE)

    if (!is.null(sequenceContext) && nrow(se) > 0) {
        if (is.null(rowData(se)$sequenceContext)) {
            cli_abort("No sequence context found in {.code rowData(se)$sequenceContext}")
        }
        .assertVector(x = rowData(se)$sequenceContext,
                      type = "DNAStringSet")
        if (length(unique(width(rowData(se)$sequenceContext))) != 1) {
            cli_abort("All sequence contexts in {.arg se} must have the same length")
        }
        if (length(unique(nchar(sequenceContext))) != 1) {
            cli_abort("All provided sequence contexts must have the same length")
        }
        if (nchar(sequenceContext)[1] != width(rowData(se)$sequenceContext)[1]) {
            cli_abort("The provided sequence contexts must have the same length as the ones in {.arg se}")
        }
        nmatch <- Reduce("+", lapply(sequenceContext, function(pat) {
            vcountPattern(pat, rowData(se)$sequenceContext, fixed = "subject")
        }), init = rep(0, nrow(se)))
        se <- se[nmatch > 0, ]
    }
    se
}

#' @keywords internal
#' @noRd
#' @importFrom SummarizedExperiment assay
#' @importFrom SparseArray rowSums is_nonna
#'
.removeAllNAPositions <- function(se, assayName = "mod_prob") {
    .assertVector(x = se, type = "SummarizedExperiment")
    .assertScalar(x = assayName, type = "character",
                  validValues = getReadLevelAssayNames(se))

    # Get requested assay and convert to a single NaMatrix
    mat <- as.matrix(assay(se, assayName))

    # Find positions to keep and subset se
    keep <- which(rowSums(is_nonna(mat)) > 0)
    se[keep, ]
}

#' Prune positions with ambiguous strand information
#'
#' Filter a \code{\link[SummarizedExperiment]{SummarizedExperiment}} object
#' so that each position (row) appears at most once. If the same position
#' appears multiple times (once for each strand), keep the entry with the
#' highest read coverage (the largest row sum of the \code{assayName} assay).
#'
#' @param se A \code{SummarizedExperiment} object.
#' @param assayName A character scalar indicating the assay to use to
#'     decide which row to retain if multiple rows represent the same
#'     genomic position (on different strands). The row with the largest row
#'     sum in this assay is retained.
#' @param verbose Logical scalar. If \code{TRUE}, report on progress.
#'
#' @keywords internal
#' @noRd
#'
#' @author Charlotte Soneson
#'
#' @examples
#' modbamfiles <- system.file("extdata", c("6mA_1_10reads.bam",
#'                                         "6mA_2_10reads.bam"),
#'                            package = "SingleMoleculeGenomicsIO")
#' se <- readModBam(bamfiles = modbamfiles, regions = "chr1:6920000-6940000",
#'                  modbase = "a", verbose = FALSE,
#'                  BPPARAM = BiocParallel::SerialParam())
#' se <- flattenReadLevelAssay(se)
#' sefilt <- .pruneAmbiguousStrandPositions(se)
#' dim(se)
#' dim(sefilt)
#'
#' @importFrom SummarizedExperiment rowRanges assayNames assay
#' @importFrom BiocGenerics pos
#' @importFrom Seqinfo seqnames
#' @importFrom cli cli_warn
#'
.pruneAmbiguousStrandPositions <- function(se, assayName = "Nvalid",
                                           verbose = FALSE) {
    .assertVector(x = se, type = "SummarizedExperiment")
    .assertVector(x = rowRanges(se), type = "GPos")
    .assertScalar(x = assayName, type = "character",
                  validValues = assayNames(se))
    .assertScalar(x = verbose, type = "logical")

    # Group positions by chromosome and position
    pGroup <- split(x = seq_len(nrow(se)),
                    f = paste0(seqnames(rowRanges(se)),
                               ":", pos(rowRanges(se))))
    pGroup <- pGroup[lengths(pGroup) > 1]
    upGroup <- unlist(pGroup, use.names = FALSE)

    # For all groups of >1 row, find the one with lowest total count and
    # record the row name for later removal
    tmpmat <- as.matrix(assay(se, assayName)[upGroup, ])
    rownames(tmpmat) <- as.character(upGroup)
    if (assayName %in% getReadLevelAssayNames(se)) {
        rs <- rowSums(tmpmat >= 0, na.rm = TRUE)
    } else {
        rs <- rowSums(tmpmat, na.rm = TRUE)
    }
    posToRemove <- unlist(lapply(pGroup, function(pg) {
        pg[-which.max(rs[as.character(pg)])]
    }))

    # Remove the recorded positions
    if (length(posToRemove) > 0) {
        se <- se[!seq_len(nrow(se)) %in% posToRemove, ]
        .message(
            paste0("{length(posToRemove)} row{?s} removed to ensure that each ",
                   "genomic position is represented by at most one row"))
    } else {
        .message("No genomic positions represented by multiple rows found")
    }

    # Check that removal worked as expected, i.e. that all remaining
    # positions are only present once
    # Leave it as a warning so that the user has a chance to inspect the
    # output
    if (length(unique(paste0(seqnames(rowRanges(se)), ":",
                             pos(rowRanges(se))))) != nrow(se)) {
        # nocov start
        cli_warn(paste0(
            "Pruning of ambiguous positions failed - the object still ",
            "contains positions represented by multiple rows"))
        # nocov end
    }

    se
}

#' @keywords internal
#' @noRd
#'
.keepPositionsInRegions <- function(se, regions, seqinfo) {
    if (is.character(regions)) {
        regions <- regionStringToGRanges(regions = regions,
                                         seqinfo = seqinfo)
    }
    .assertVector(x = regions, type = "GRanges")
    # regions can be stranded or not - leave the choice to the user
    subsetByOverlaps(se, regions)
}

#' Filter positions
#'
#' Filter positions based on any combination of sequence context,
#' coverage, repetition of the same position, and presence of non-NA values.
#' Filters are applied in the order they are specified to the \code{filters}
#' argument. Any filter type can be repeated an arbitrary number of times.
#'
#' @param se A \code{SummarizedExperiment} object.
#' @param filters A character vector. All values must be one of
#'     \code{"sequenceContext"}, \code{"coverage"}, \code{"repeated.positions"},
#'     \code{"regions"} and \code{"all.na"}. Filters are applied in the order
#'     specified by this vector.
#' @param sequenceContext A character vector with sequence contexts to
#'     retain. To apply this filter, the \code{"sequenceContext"} column must
#'     be present in \code{rowData(se)} (see \code{addSeqContext}).
#' @param assayNameCov A character scalar indicating the assay to use to
#'     define the coverage. If this is a read-level assay, coverage is first
#'     calculated using \code{flattenReadLevelAssay(..., statistics = "Nvalid")}.
#' @param minCov A numeric scalar indicating the lowest acceptable
#'     coverage in order to keep a position.
#' @param minNbrSamples A numeric scalar, or \code{NULL}. If \code{NULL}
#'     (default), the row sum of \code{assayNameCov} (i.e., the total
#'     coverage across all samples) is used for the coverage filtering. If
#'     not \code{NULL}, a position is required to have at least \code{minCov}
#'     coverage in at least \code{minNbrSamples} to be retained.
#' @param regions A \code{\link[GenomicRanges]{GRanges}} object specifying the
#'     genomic regions to restrict the output to. Alternatively, regions can be
#'     specified as a character vector (e.g. "chr1:1200-1300", "chr2:-6000" or
#'     "chrM") that will be coerced into a \code{GRanges} object. If the end
#'     coordinate is not provided (for example in "chr1:10-", which means "to
#'     the end of chr1"), it will be obtained from \code{seqinfo} or default
#'     to a large value if \code{seqinfo} is not provided.
#' @param seqinfo \code{NULL} or a \code{\link[Seqinfo]{Seqinfo}} object
#'     containing information about the set of genomic sequences (chromosomes).
#'     Alternatively, a named numeric vector with genomic sequence names and
#'     lengths.
#' @param assayNameAmbig A character scalar indicating the assay to use to
#'     decide which row to retain if multiple rows represent the same
#'     genomic position (on different strands). The row with the largest row
#'     sum in this assay is retained.
#' @param assayNameNA A character scalar indicating the assay to use as the
#'     basis for filtering out positions with NA values across all reads.
#'     This should be a read level assay, or \code{NULL} if no read level assay
#'     exists or no such filtering should be performed.
#' @param removeAllNAReads A logical scalar, indicating whether to perform a
#'     final read-filtering step after the position filters, removing reads
#'     with no observed values. The filtering will be performed using the
#'     \code{assayNameNA} assay.
#' @param prune A logical scalar indicating whether to remove samples for
#'     which no reads are retained (only applicable if \code{removeAllNAReads}
#'     is \code{TRUE}).
#'
#' @author Charlotte Soneson
#' @export
#'
#' @returns A filtered \code{SummarizedExperiment}.
#'
#' @examples
#' modbamfiles <- system.file("extdata", c("6mA_1_10reads.bam", "6mA_2_10reads.bam"),
#'                            package = "SingleMoleculeGenomicsIO")
#' reffile <- system.file("extdata", "reference.fa.gz", package = "SingleMoleculeGenomicsIO")
#'
#' se <- readModBam(bamfiles = modbamfiles, regions = "chr1:6920000-6940000",
#'                  modbase = "a", verbose = FALSE,
#'                  BPPARAM = BiocParallel::SerialParam())
#' se <- flattenReadLevelAssay(se)
#' se <- addSeqContext(se, sequenceContextWidth = 3, sequenceReference = reffile)
#' sefilt <- filterPositions(se, c("sequenceContext", "coverage", "all.na"),
#'                           minCov = 5, sequenceContext = "TAG")
#'
#' @importFrom SparseArray colSums is_nonna
#' @importFrom SummarizedExperiment assay
#' @importFrom Seqinfo seqinfo
filterPositions <- function(se,
                            filters = c("sequenceContext", "coverage",
                                        "all.na"),
                            sequenceContext = NULL,
                            assayNameCov = "Nvalid",
                            minCov = 1,
                            minNbrSamples = NULL,
                            regions = NULL,
                            seqinfo = NULL,
                            assayNameAmbig = "Nvalid",
                            assayNameNA = getReadLevelAssayNames(se)[1],
                            removeAllNAReads = TRUE,
                            prune = TRUE) {
    .assertVector(x = se, type = "SummarizedExperiment")
    .assertVector(x = filters, type = "character",
                  validValues = c("sequenceContext", "coverage",
                                  "repeated.positions", "all.na",
                                  "regions"))
    .assertScalar(x = assayNameNA, type = "character",
                  validValues = getReadLevelAssayNames(se),
                  allowNULL = !("all.na" %in% filters))
    .assertScalar(x = removeAllNAReads, type = "logical")
    .assertScalar(x = prune, type = "logical", allowNULL = !removeAllNAReads)
    if (is.null(seqinfo)) {
        seqinfo <- seqinfo(se)
    }

    for (f in filters) {
        if (f == "sequenceContext") {
            se <- .keepPositionsBySequenceContext(
                se, sequenceContext = sequenceContext
            )
        } else if (f == "coverage") {
            se <- .filterPositionsByCoverage(
                se, assayName = assayNameCov, minCov = minCov,
                minNbrSamples = minNbrSamples
            )
        } else if (f == "repeated.positions") {
            se <- .pruneAmbiguousStrandPositions(
                se, assayName = assayNameAmbig
            )
        } else if (f == "all.na") {
            se <- .removeAllNAPositions(
                se, assayName = assayNameNA
            )
        } else if (f == "regions") {
            se <- .keepPositionsInRegions(
                se, regions = regions, seqinfo = seqinfo
            )
        }
    }

    ## Remove reads that are NA in all retained positions
    if (!is.null(assayNameNA) && removeAllNAReads) {
        readsToKeep <- lapply(assay(se, assayNameNA),
                              function(x) {
                                  which(colSums(is_nonna(x)) > 0)
                              })
        se <- subsetReads(se, readsToKeep, prune = prune)
    }

    se
}
