test_that("getsnp", {
  vcf1afile <- system.file("extdata", "set1a.vcf", package = "BinaryDosage")
  vcfinfo <- getvcfinfo(vcffiles = vcf1afile)
  vcf1abdfile <- system.file("extdata", "vcf1a.bdose", package = "BinaryDosage")
  bdinfo <- getbdinfo(bdfiles = vcf1abdfile)

  expect_error(getsnp(snp = 1),
               "bdinfo missing")
  expect_error(getsnp(bdinfo = 1,
                      snp = 1),
               "bdinfo is not of class genetic-info")
  expect_error(getsnp(bdinfo = vcfinfo,
                      snp = 1),
               "bdinfo does not contain information about a binary dosage file")

  expect_error(getsnp(bdinfo = bdinfo),
               "No SNP specified")
  expect_error(getsnp(bdinfo = bdinfo,
                      snp = 1:3),
               "snp must be of length one")
  expect_error(getsnp(bdinfo = bdinfo,
                      snp = 1.3),
               "snp must be a character or integer value")
  expect_error(getsnp(bdinfo = bdinfo,
                      snp = TRUE),
               "snp must be a character or integer value")
  expect_error(getsnp(bdinfo = bdinfo,
                      snp = "xyz"),
               "Cannot find SNP in bdinfo")
  expect_error(getsnp(bdinfo = bdinfo,
                      snp = 100),
               "snp value out or range")

  expect_error(getsnp(bdinfo = bdinfo,
                      snp = 1,
                      FALSE),
               NA)
  expect_error(getsnp(bdinfo = bdinfo,
                      snp = "1:11000:T:C",
                      TRUE),
               NA)
})

test_that("getsnp format5", {
  skip_if_not_installed("vcfppR")

  vcfgzfile  <- system.file("extdata", "set1a.vcf.gz", package = "BinaryDosage")
  bdose_file <- tempfile(fileext = ".bdose")

  expect_error(vcftobd(vcffile = vcfgzfile, bdose_file = bdose_file), NA)

  bd5info <- getbdinfo(bdose_file)
  n_snps <- nrow(bd5info$snps)
  expect_equal(n_snps, 10L)

  for (i in seq_len(n_snps)) {
    ref    <- getbd5snp(bd5info, i)
    result <- getsnp(bdinfo = bd5info, snp = i, dosageonly = FALSE)

    expect_equal(result$dosage, ref$dosage, tolerance = 5e-5,
                 label = paste0("dosage SNP ", i))
    expect_equal(result$p0, ref$p0, tolerance = 5e-5,
                 label = paste0("p0 SNP ", i))
    expect_equal(result$p1, ref$p1, tolerance = 5e-5,
                 label = paste0("p1 SNP ", i))
    expect_equal(result$p2, ref$p2, tolerance = 5e-5,
                 label = paste0("p2 SNP ", i))
  }
})

test_that("vcftobd fills GP with missing values when absent", {
  skip_if_not_installed("vcfppR")

  header <- c("##fileformat=VCFv4.2",
              "##contig=<ID=1>",
              '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">')
  gpheader <- '##FORMAT=<ID=GP,Number=3,Type=Float,Description="Probs">'
  columns <- "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2"
  dsonly  <- "1\t100\ta\tA\tG\t.\tPASS\t.\tDS\t0.1\t."
  withgp  <- "1\t200\tb\tA\tG\t.\tPASS\t.\tDS:GP\t0.1:0.9,0.1,0\t1:0,1,0"
  emptygp <- "1\t300\tc\tA\tG\t.\tPASS\t.\tDS:GP\t0.5:.\t1.5:."
  missing2 <- c(NA_real_, NA_real_)

  convert <- function(lines) {
    vcffile <- tempfile(fileext = ".vcf")
    writeLines(lines, vcffile)
    bdose_file <- tempfile(fileext = ".bdose")
    vcftobd(vcffile = vcffile, bdose_file = bdose_file)
    getbdinfo(bdose_file)
  }

  # No GP field in the header
  bd5info <- convert(c(header, columns, dsonly))
  snp <- getbd5snp(bd5info, 1)
  expect_equal(snp$dosage, c(0.1, NA))
  expect_equal(snp$p0, missing2)
  expect_equal(snp$p1, missing2)
  expect_equal(snp$p2, missing2)

  # GP in the header but missing from, or empty in, some records
  bd5info <- convert(c(header, gpheader, columns, dsonly, withgp, emptygp,
                       dsonly))
  expect_equal(getbd5snp(bd5info, 1)$p0, missing2)
  snp <- getbd5snp(bd5info, 2)
  expect_equal(snp$dosage, c(0.1, 1))
  expect_equal(snp$p0, c(0.9, 0))
  expect_equal(snp$p1, c(0.1, 1))
  expect_equal(snp$p2, c(0, 0))
  snp <- getbd5snp(bd5info, 3)
  expect_equal(snp$dosage, c(0.5, 1.5))
  expect_equal(snp$p2, missing2)
  expect_equal(getbd5snp(bd5info, 4)$dosage, c(0.1, NA))

  # Buffered reader (C++ decoder)
  result <- getsnp(bdinfo = bd5info, snp = 1, dosageonly = FALSE)
  expect_equal(result$dosage, c(0.1, NA))
  expect_equal(result$p1, missing2)
})
