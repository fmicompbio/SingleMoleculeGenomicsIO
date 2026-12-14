test_that("annotateReadSegments works", {
    # example data
    modbamfile <- system.file("extdata", "6mA_1_10reads.bam",
                               package = "SingleMoleculeGenomicsIO")
    se <- readModBam(bamfiles = modbamfile, regions = "chr1:6935400-6936300",
                     modbase = "a", verbose = FALSE,
                     BPPARAM = BiocParallel::SerialParam())
    segs <- list(s1 = IRanges::IRangesList(
         "s1-d52a5f6a-a60a-4f85-913e-eada84bfbfb9" = IRanges::IRanges(
             start = 6925834, width = 140),
         "s1-6cf74134-e550-4c02-bd2b-91385422ee25" = IRanges::IRanges(
             start = c(6926000, 6926200), width = 140)))

    # valid inputs
    expect_error(annotateReadSegments(se = "error"),
                 "must be of class .RangedSummarizedExperiment.")
    expect_error(annotateReadSegments(se = se, irlList = "error"),
                 "must be of class .list.")
    expect_error(annotateReadSegments(se = se, irlList = stats::setNames(segs, "wrong")),
                 "names of .irlList. must be identical to the column names of .se.")
    expect_error(annotateReadSegments(se = se, irlList = list(s1 = "error")),
                 ".irlList..i... must be of class .IRangesList.")
    se2 <- flattenReadLevelAssay(se, keepReads = FALSE)
    expect_error(annotateReadSegments(se = se2, irlList = segs),
                 ".se. must contain at least one read-level assay")
    expect_error(annotateReadSegments(se = se, irlList = list(
        s1 = IRanges::IRangesList("does-not-exist" = IRanges::IRanges(
            start = 6926000, width = 10)))),
                 "Not all read names")
    expect_error(annotateReadSegments(se = se, irlList = segs, name = 1L),
                 ".name. must be of class .character.")

    # expected results
    se3 <- annotateReadSegments(se, segs, "nucl")
    expect_s4_class(se3, "RangedSummarizedExperiment")
    expect_identical(dim(se3), dim(se))
    expect_true("nucl" %in% colnames(colData(se3)))
    expect_type(se3$nucl, "list")
    expect_named(se3$nucl, colnames(se))
    expect_s4_class(se3$nucl$s1, "IRangesList")
    expect_length(se3$nucl$s1, se3$n_reads)
    expect_identical(unname(lengths(se3$nucl$s1)),
                     c(0L, 1L, 0L, 0L, 2L, 0L, 0L, 0L, 0L, 0L))
    expect_identical(se3$nucl$s1[[2]], segs$s1[[1]])
    expect_identical(se3$nucl$s1[[5]], segs$s1[[2]])

    # empty object
    se_chr2 <- readModBam(bamfiles = modbamfile, regions = "chr2:6935400-6936300",
                          modbase = "a", verbose = FALSE,
                          BPPARAM = BiocParallel::SerialParam())
    segs_empty <- list(s1 = IRangesList())
    se_chr2nucl <- annotateReadSegments(se_chr2, segs_empty, "nucl")
    expect_s4_class(se_chr2nucl, "RangedSummarizedExperiment")
    expect_identical(dim(se_chr2nucl), dim(se_chr2))
    expect_true("nucl" %in% colnames(colData(se_chr2nucl)))
    expect_type(se_chr2nucl$nucl, "list")
    expect_named(se_chr2nucl$nucl, colnames(se_chr2))
    expect_s4_class(se_chr2nucl$nucl$s1, "IRangesList")
    expect_length(se_chr2nucl$nucl$s1, 0L)

    # object with no reads
    se0 <- subsetReads(se, reads = character(0), prune = FALSE)
    segs_empty <- list(s1 = IRangesList())
    se0nucl <- annotateReadSegments(se0, segs_empty, "nucl")
    expect_s4_class(se0nucl, "RangedSummarizedExperiment")
    expect_identical(dim(se0nucl), dim(se0))
    expect_true("nucl" %in% colnames(colData(se0nucl)))
    expect_type(se0nucl$nucl, "list")
    expect_named(se0nucl$nucl, colnames(se0))
    expect_s4_class(se0nucl$nucl$s1, "IRangesList")
    expect_length(se0nucl$nucl$s1, 0L)

    # one sample with no reads
    modbamfiles <- system.file("extdata", c("6mA_1_10reads.bam",
                                            "6mA_2_10reads.bam"),
                              package = "SingleMoleculeGenomicsIO")
    se2s <- readModBam(bamfiles = modbamfiles, regions = "chr1:6935400-6936300",
                       modbase = "a", verbose = FALSE,
                       BPPARAM = BiocParallel::SerialParam())
    segs2s <- list(s1 = IRanges::IRangesList(
        "s1-d52a5f6a-a60a-4f85-913e-eada84bfbfb9" = IRanges::IRanges(
            start = 6925834, width = 140),
        "s1-6cf74134-e550-4c02-bd2b-91385422ee25" = IRanges::IRanges(
            start = c(6926000, 6926200), width = 140)),
        s2 = IRanges::IRangesList())

    se0 <- subsetReads(se = se2s, reads = colnames(assay(se)[[1]]), prune = FALSE)
    se0nucl <- annotateReadSegments(se0, segs2s, "nucl")
    expect_s4_class(se0nucl, "RangedSummarizedExperiment")
    expect_identical(dim(se0nucl), dim(se0))
    expect_true("nucl" %in% colnames(colData(se0nucl)))
    expect_type(se0nucl$nucl, "list")
    expect_named(se0nucl$nucl, colnames(se0))
    expect_s4_class(se0nucl$nucl$s1, "IRangesList")
    expect_length(se0nucl$nucl$s1, se2s$n_reads[1])
    expect_length(se0nucl$nucl$s2, 0L)
})
