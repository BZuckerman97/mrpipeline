test_that("dedup_decode_multiallelic keeps the most significant row per rsID", {
  df <- data.frame(
    rsid = c("rs1", "rs1", "rs1", "rs2", "rs3", "rs3", NA, NA),
    chr = "1",
    pos = c(10, 10, 10, 20, 30, 30, 40, 50),
    effect_allele = c("A", "AT", "A", "G", "C", "C", "T", "T"),
    other_allele = c("A", "A", "C", "T", "G", "T", "C", "G"),
    beta = c(1, 0.5, 0.01, 0.2, 0.3, -0.6, 0.1, 0.1),
    sebeta = c(0.1, 0.05, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1),
    pval = c(1e-20, 1e-12, 0.9, 0.01, 1e-5, 1e-5, 0.5, 0.5)
  )
  out <- mrpipeline:::dedup_decode_multiallelic(df)

  # rs1: identical-allele row dropped despite smallest p; AT/A kept over A/C
  rs1 <- out[out$rsid %in% "rs1", ]
  expect_equal(nrow(rs1), 1L)
  expect_equal(rs1$effect_allele, "AT")

  # rs3: tied p-values broken by larger |beta/se|
  expect_equal(out$other_allele[out$rsid %in% "rs3"], "T")

  # singletons and missing rsIDs untouched
  expect_equal(sum(out$rsid %in% "rs2"), 1L)
  expect_equal(sum(is.na(out$rsid)), 2L)
  expect_false(anyDuplicated(stats::na.omit(out$rsid)) > 0)
})
