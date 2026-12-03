# tests/testthat/test-alignment.R
#
# The two fixtures in inst/extdata are verbatim row-subsets of the real
# IPD-IMGT/HLA alignment files (A_prot.txt and A_nuc.txt, release 3.66.0):
# the commented header, the first two alignment blocks for four alleles, and
# the licence footer. Between them they carry a reference row, "-" rows, "."
# indels, "*" unknowns, an "X" stop, a "|" exon boundary, an allele row that is
# truncated part-way through a block and an allele row that is name-only.

.prot_fixture <- function() {
  testthat::skip_if_not(nzchar(system.file("extdata", "hla_alignment_prot_fixture.txt",
                                           package = "immReferent")))
  system.file("extdata", "hla_alignment_prot_fixture.txt", package = "immReferent")
}
.nuc_fixture <- function() {
  testthat::skip_if_not(nzchar(system.file("extdata", "hla_alignment_nuc_fixture.txt",
                                           package = "immReferent")))
  system.file("extdata", "hla_alignment_nuc_fixture.txt", package = "immReferent")
}

# --- Helpers ----------------------------------------------------------------

testthat::test_that(".hla_alignment_gene() normalizes locus names", {
  expect_identical(.hla_alignment_gene("A"), "A")
  expect_identical(.hla_alignment_gene("a"), "A")
  expect_identical(.hla_alignment_gene("HLA-A"), "A")
  expect_identical(.hla_alignment_gene("hla_drb1"), "DRB1")
  expect_identical(.hla_alignment_gene(" dqb1 "), "DQB1")
  expect_identical(.hla_alignment_gene("classI"), "ClassI")
  expect_error(.hla_alignment_gene(""), "single non-empty character string")
  expect_error(.hla_alignment_gene(c("A", "B")), "single non-empty character string")
  expect_error(.hla_alignment_gene("HLA-"), "single HLA locus")
})

testthat::test_that("IMGT position arithmetic skips position 0", {
  expect_identical(.imgt_pos_forward(-1L, 1L), 1L)
  expect_identical(.imgt_pos_forward(-2L, 1L), -1L)
  expect_identical(.imgt_pos_forward(-1L, 2L), 2L)
  expect_identical(.imgt_pos_backward(1L, 1L), -1L)
  expect_identical(.imgt_pos_backward(2L, 1L), 1L)
  expect_identical(.imgt_pos_backward(1L, 24L), -24L)
  expect_identical(.imgt_pos_forward(5L, 3L), 8L)
})

# --- Protein alignment ------------------------------------------------------

testthat::test_that("the protein alignment parses, with the IMGT coordinate system", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A")

  expect_s3_class(aln, "imgtAlignment")
  expect_identical(aln$gene, "A")
  expect_identical(aln$type, "PROT")
  expect_identical(aln$version, "IPD-IMGT/HLA 3.66.0")
  expect_identical(aln$date, "2026-10-14")
  expect_identical(aln$reference, "A*01:01:01:01")

  # Keyed by full IMGT allele name, exactly as the file writes it.
  expect_identical(rownames(aln$alignment),
                   c("A*01:01:01:01", "A*01:01:01:02N", "A*01:186N", "A*80:09N"))

  # Positions are returned both as an element and as the column names.
  expect_type(aln$positions, "character")
  expect_identical(aln$positions, colnames(aln$alignment))
  expect_identical(length(aln$positions), ncol(aln$alignment))
})

testthat::test_that("the leader peptide keeps its negative positions and there is no 0", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A")

  # HLA-A has a 24-residue signal peptide, so the alignment opens at -24 and
  # the mature protein starts at 1.
  expect_identical(aln$positions[1], "-24")
  expect_true("-1" %in% aln$positions)
  expect_false("0" %in% aln$positions)
  expect_identical(which(aln$positions == "-1") + 1L,
                   which(aln$positions == "1"))

  # The mature protein of A*01:01:01:01 begins GSHS and residue 5 is M.
  ref <- aln$alignment[aln$reference, ]
  expect_identical(unname(ref[c("1", "2", "3", "4", "5")]),
                   c("G", "S", "H", "S", "M"))
  expect_identical(unname(ref[c("-24", "-23", "-22", "-21")]),
                   c("M", "A", "V", "M"))
  expect_identical(unname(ref["-1"]), "A")
})

testthat::test_that("'-' is expanded against the reference allele", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A")
  expect_false(any(aln$alignment == "-"))

  # A*01:01:01:02N is written as all "-" across the first block, so after
  # expansion it must equal the reference there.
  first_block <- which(aln$positions == "59")
  expect_identical(aln$alignment["A*01:01:01:02N", seq_len(first_block)],
                   aln$alignment[aln$reference, seq_len(first_block)])

  # A*80:09N carries "---" inside the leader where the reference has SHS.
  expect_identical(unname(aln$alignment["A*80:09N", c("2", "3", "4")]),
                   c("S", "H", "S"))
  # ... and its own substitutions survive expansion. A*80:09N differs from
  # A*01:01:01:01 at residues 31, 35, 44, 56, 62, 67, 74 and 105.
  expect_identical(unname(aln$alignment["A*80:09N", c("31", "35", "67", "105")]),
                   c("S", "Q", "V", "S"))
  expect_identical(unname(aln$alignment[aln$reference, c("31", "35", "67", "105")]),
                   c("T", "R", "M", "P"))
})

testthat::test_that("gaps, unknowns and stops stay distinguishable from residues", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A")

  # Indel columns are insertions relative to the reference and are labeled
  # "<position>.<n>"; the reference itself holds "." there.
  ins <- grep(".", aln$positions, fixed = TRUE, value = TRUE)
  expect_true(all(c("-6.1", "-6.2", "1.1", "1.2", "4.1") %in% ins))
  expect_true(all(aln$alignment[aln$reference, ins] == "."))

  # "*" marks unknown; A*01:186N is unsequenced across the whole leader.
  expect_true(all(aln$alignment["A*01:186N", c("-24", "-20", "-1")] == "*"))
  # "X" marks a stop codon and is kept verbatim.
  expect_true("X" %in% aln$alignment["A*01:186N", ])
  expect_true("X" %in% aln$alignment["A*80:09N", ])

  expect_setequal(unique(as.vector(aln$alignment["A*01:186N", ])),
                  c(".", "*", "A", "D", "E", "F", "G", "H", "I", "M", "P", "R",
                    "S", "T", "V", "X", "Y"))
})

testthat::test_that("wrapped blocks are concatenated horizontally", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A")

  # The fixture holds the first two blocks of A_prot: positions -24..59 then
  # 60..154, so the coordinate systems must join without a gap.
  i59 <- which(aln$positions == "59")
  i60 <- which(aln$positions == "60")
  expect_identical(i60, i59 + 1L)

  # Residue 60 is the first residue of the second block (W of WDQETRN...).
  expect_identical(unname(aln$alignment[aln$reference, c("60", "61", "62")]),
                   c("W", "D", "Q"))

  # An allele that is listed in the second block but has no sequence there
  # (a name-only row) is filled with the unknown character.
  expect_true(all(aln$alignment["A*01:186N", i60:ncol(aln$alignment)] == "*"))
  # The reference, which does have sequence there, is not.
  expect_false(any(aln$alignment[aln$reference, i60:(i60 + 10L)] == "*"))
})

testthat::test_that("a column can be looked up by its IMGT position", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A")
  expect_identical(unname(aln$alignment["A*01:01:01:01", "97"]), "I")
  expect_identical(unname(aln$alignment["A*80:09N", "97"]), "I")
})

# --- Nucleotide alignment ---------------------------------------------------

testthat::test_that("the nucleotide alignment parses in cDNA coordinates", {
  aln <- .parse_hla_alignment(file = .nuc_fixture(), type = "NUC", gene = "A")

  expect_identical(aln$type, "NUC")
  expect_identical(aln$positions[1], "1")
  expect_false("0" %in% aln$positions)
  expect_identical(
    paste(aln$alignment[aln$reference, as.character(1:12)], collapse = ""),
    "ATGGCCGTCATG"
  )
  # cDNA 76 opens the second block.
  i75 <- which(aln$positions == "75")
  expect_identical(which(aln$positions == "76"), i75 + 1L)
  expect_true(all(c("A", "C", "G", "T") %in% aln$alignment))
})

testthat::test_that("exon boundaries are carried through, not discarded", {
  aln <- .parse_hla_alignment(file = .nuc_fixture(), type = "NUC", gene = "A")

  # The "|" markers never reach the caller as sequence.
  expect_false(any(aln$alignment == "|"))

  # Exon 1 of HLA-A ends at cDNA 73; the fixture holds that one boundary.
  expect_type(aln$boundaries, "integer")
  expect_identical(length(aln$boundaries), 1L)
  expect_identical(names(aln$boundaries), "73")
  # The boundary falls after that column, which is the column of cDNA 73.
  expect_identical(aln$positions[aln$boundaries[[1]]], "73.1")
  expect_true(aln$boundaries[[1]] > which(aln$positions == "73"))
  expect_identical(unname(aln$alignment[aln$reference, which(aln$positions == "74")]), "G")
})

testthat::test_that("protein alignments report no boundaries, since they carry none", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A")
  expect_identical(length(aln$boundaries), 0L)
})

# --- Allele subsetting ------------------------------------------------------

testthat::test_that("alleles = can subset, and an unknown allele warns", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A",
                              alleles = "A*80:09N")
  # The reference is always kept, so that the numbering stays interpretable.
  expect_setequal(rownames(aln$alignment), c("A*01:01:01:01", "A*80:09N"))
  expect_identical(aln$positions[1], "-24")

  expect_warning(
    aln2 <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A",
                                 alleles = c("A*80:09N", "A*99:99")),
    "not present in the alignment: A\\*99:99"
  )
  expect_setequal(rownames(aln2$alignment), c("A*01:01:01:01", "A*80:09N"))
})

# --- Degenerate and malformed input ----------------------------------------

testthat::test_that("an allele absent from a later block is filled with '*'", {
  # Synthetic, in the shape IPD-IMGT/HLA uses for trailing blocks: the
  # reference drops out and the block's own first row takes its place.
  lines <- c(
    "# file: X_prot.txt",
    "# date: 2026-01-01",
    "# version: IPD-IMGT/HLA 0.0.0",
    "                   ",
    " Prot              1",
    "                   |",
    " X*01:01           ABCDE",
    " X*02:01           --Q--",
    "                   ",
    " Prot              6",
    "                   |",
    " X*02:01           FGH",
    "                   ",
    "Please see https://example.invalid/ for terms of use."
  )
  aln <- .parse_hla_alignment(lines = lines, type = "PROT", gene = "X")
  expect_identical(aln$positions, as.character(1:8))
  expect_identical(unname(aln$alignment["X*01:01", ]),
                   c("A", "B", "C", "D", "E", "*", "*", "*"))
  expect_identical(unname(aln$alignment["X*02:01", ]),
                   c("A", "B", "Q", "D", "E", "F", "G", "H"))
})

testthat::test_that("a block is as wide as its widest row, not its first row", {
  # IPD-IMGT/HLA does not always put the longest allele first: in the trailing
  # block of B_prot.txt the reference row stops well before a partial allele
  # below it does. Truncating to the first row would silently drop data.
  lines <- c(
    "# version: IPD-IMGT/HLA 0.0.0",
    "                   ",
    " Prot              1",
    "                   |",
    " X*01:01           ABC",
    " X*02:01           DEFGH",
    "                   "
  )
  aln <- .parse_hla_alignment(lines = lines, type = "PROT", gene = "X")
  expect_identical(aln$positions, as.character(1:5))
  expect_identical(unname(aln$alignment["X*02:01", ]),
                   c("D", "E", "F", "G", "H"))
  # The reference does not reach those columns, so they are unknown for it.
  expect_identical(unname(aln$alignment["X*01:01", ]),
                   c("A", "B", "C", "*", "*"))
})

testthat::test_that("a block whose label contradicts the running numbering warns", {
  lines <- c(
    "# version: IPD-IMGT/HLA 0.0.0",
    "                   ",
    " Prot              1",
    "                   |",
    " X*01:01           ABCDE",
    "                   ",
    " Prot              5",
    "                   |",
    " X*01:01           FGH",
    "                   "
  )
  expect_warning(.parse_hla_alignment(lines = lines, type = "PROT", gene = "X"),
                 "labeled 5 where the concatenated reference gives 6")
})

testthat::test_that("malformed alignment files fail loudly", {
  expect_error(
    .parse_hla_alignment(lines = c("# version: 0", "nothing here"),
                         type = "PROT"),
    "no 'Prot' alignment blocks"
  )
  expect_error(
    .parse_hla_alignment(lines = c(" Prot              1", " X*01:01  ABC"),
                         type = "PROT"),
    "no tick line follows"
  )
  expect_error(
    .parse_hla_alignment(lines = c(" Prot              1", "                   |"),
                         type = "PROT"),
    "carries no allele rows"
  )
  expect_error(.parse_hla_alignment(file = tempfile(), type = "PROT"),
               "Alignment file not found")
})

# --- getIMGTAlignment() and its wrappers ------------------------------------

testthat::test_that("getIMGTAlignment() downloads when missing and uses the cache after", {
  cache <- withr::local_tempdir()
  pkg <- "immReferent"
  fixture <- .prot_fixture()
  calls <- 0L

  res <- with_mocked_bindings(
    {
      getIMGTAlignment(gene = "HLA-A", type = "PROT", suppressMessages = TRUE)
    },
    .get_cache_dir = function() cache,
    .ensure_cache_dir = function() NULL,
    is_imgt_available = function() TRUE,
    .fetch_hla_alignment = function(gene, file_type, dest_file) {
      calls <<- calls + 1L
      expect_identical(gene, "A")
      expect_identical(file_type, "prot")
      expect_identical(basename(dest_file), "A_prot.txt")
      dir.create(dirname(dest_file), recursive = TRUE, showWarnings = FALSE)
      file.copy(fixture, dest_file, overwrite = TRUE)
      invisible(NULL)
    },
    .update_cache_metadata = function(species, gene) NULL,
    .package = pkg
  )
  expect_s3_class(res, "imgtAlignment")
  expect_identical(calls, 1L)
  expect_true(file.exists(file.path(cache, "human", "hla", "alignments", "A_prot.txt")))

  # Second call must come from the cache, so a download would be an error.
  res2 <- with_mocked_bindings(
    {
      getIMGTAlignment(gene = "A", type = "PROT", suppressMessages = TRUE)
    },
    .get_cache_dir = function() cache,
    .ensure_cache_dir = function() NULL,
    is_imgt_available = function() stop("should not be called"),
    .fetch_hla_alignment = function(...) stop("should not be called"),
    .update_cache_metadata = function(...) stop("should not be called"),
    .package = pkg
  )
  expect_identical(res2$positions, res$positions)
})

testthat::test_that("refresh = TRUE re-downloads an alignment that is already cached", {
  cache <- withr::local_tempdir()
  pkg <- "immReferent"
  fixture <- .prot_fixture()
  dir.create(file.path(cache, "human", "hla", "alignments"), recursive = TRUE)
  file.copy(fixture, file.path(cache, "human", "hla", "alignments", "A_prot.txt"))
  calls <- 0L

  with_mocked_bindings(
    {
      res <- refreshIMGTAlignment(gene = "A", type = "PROT", suppressMessages = TRUE)
      expect_s3_class(res, "imgtAlignment")
    },
    .get_cache_dir = function() cache,
    .ensure_cache_dir = function() NULL,
    is_imgt_available = function() TRUE,
    .fetch_hla_alignment = function(gene, file_type, dest_file) {
      calls <<- calls + 1L
      file.copy(fixture, dest_file, overwrite = TRUE)
      invisible(NULL)
    },
    .update_cache_metadata = function(...) NULL,
    .package = pkg
  )
  expect_identical(calls, 1L)
})

testthat::test_that("loadIMGTAlignment() reads the cache without downloading", {
  cache <- withr::local_tempdir()
  pkg <- "immReferent"
  dir.create(file.path(cache, "human", "hla", "alignments"), recursive = TRUE)
  file.copy(.prot_fixture(), file.path(cache, "human", "hla", "alignments", "A_prot.txt"))

  with_mocked_bindings(
    {
      res <- loadIMGTAlignment(gene = "A", type = "PROT", suppressMessages = TRUE)
      expect_s3_class(res, "imgtAlignment")
      expect_identical(res$reference, "A*01:01:01:01")
    },
    .get_cache_dir = function() cache,
    .ensure_cache_dir = function() NULL,
    is_imgt_available = function() stop("should not be called"),
    .fetch_hla_alignment = function(...) stop("should not be called"),
    .update_cache_metadata = function(...) stop("should not be called"),
    .package = pkg
  )
})

testthat::test_that("getIMGTAlignment() errors without internet or a cached file", {
  cache <- withr::local_tempdir()
  pkg <- "immReferent"
  expect_error(
    with_mocked_bindings(
      {
        getIMGTAlignment(gene = "A", type = "PROT", suppressMessages = TRUE)
      },
      .get_cache_dir = function() cache,
      .ensure_cache_dir = function() NULL,
      is_imgt_available = function() FALSE,
      .fetch_hla_alignment = function(...) stop("no download expected"),
      .update_cache_metadata = function(...) NULL,
      .package = pkg
    ),
    "Internet connection unavailable\\."
  )
})

testthat::test_that("getIMGTAlignment() errors when the download produced nothing", {
  cache <- withr::local_tempdir()
  pkg <- "immReferent"
  expect_error(
    with_mocked_bindings(
      {
        getIMGTAlignment(gene = "A", type = "NUC", suppressMessages = TRUE)
      },
      .get_cache_dir = function() cache,
      .ensure_cache_dir = function() NULL,
      is_imgt_available = function() TRUE,
      .fetch_hla_alignment = function(gene, file_type, dest_file) invisible(NULL),
      .update_cache_metadata = function(...) NULL,
      .package = pkg
    ),
    "Failed to find or download the HLA-A NUC alignment\\."
  )
})

testthat::test_that("getIMGTAlignment() rejects non-human species", {
  expect_error(getIMGTAlignment(gene = "A", species = "mouse", suppressMessages = TRUE),
               "only available for species = \"human\"")
})

testthat::test_that(".fetch_hla_alignment() rejects an unknown file type", {
  expect_error(.fetch_hla_alignment(gene = "A", file_type = "gen",
                                    dest_file = tempfile()),
               "file_type must be one of 'nuc' or 'prot'")
})

testthat::test_that("a failed alignment download leaves nothing behind", {
  dest <- file.path(withr::local_tempdir(), "A_prot.txt")

  expect_warning(
    with_mocked_bindings(
      .fetch_hla_alignment(gene = "A", file_type = "prot", dest_file = dest),
      # A transfer that starts, writes part of the file and then fails.
      RETRY = function(verb, url, ...) {
        writeLines("# file: A_prot.txt", paste0(dest, ".part"))
        structure(list(status_code = 503L), class = "response")
      },
      status_code = function(x) x$status_code,
      .package = "httr"
    ),
    "with status 503"
  )

  # Neither a truncated file nor the temporary file may survive, so that the
  # next call downloads again instead of parsing a partial alignment.
  expect_false(file.exists(dest))
  expect_false(file.exists(paste0(dest, ".part")))
})

testthat::test_that("a successful alignment download is moved into place", {
  dest <- file.path(withr::local_tempdir(), "A_prot.txt")
  fixture <- .prot_fixture()

  with_mocked_bindings(
    .fetch_hla_alignment(gene = "A", file_type = "prot", dest_file = dest),
    RETRY = function(verb, url, ...) {
      expect_match(url, "alignments/A_prot\\.txt$")
      file.copy(fixture, paste0(dest, ".part"), overwrite = TRUE)
      structure(list(status_code = 200L), class = "response")
    },
    status_code = function(x) x$status_code,
    .package = "httr"
  )

  expect_true(file.exists(dest))
  expect_false(file.exists(paste0(dest, ".part")))
  expect_identical(readLines(dest, n = 1L), "# file: A_prot.txt")
})

testthat::test_that("print.imgtAlignment() summarizes the alignment", {
  aln <- .parse_hla_alignment(file = .prot_fixture(), type = "PROT", gene = "A")
  out <- capture.output(print(aln))
  expect_true(any(grepl("IPD-IMGT/HLA alignment", out)))
  expect_true(any(grepl("HLA-A \\(PROT\\)", out)))
  expect_true(any(grepl("A\\*01:01:01:01", out)))
  expect_true(any(grepl("-24 \\.\\. ", out)))
  expect_identical(capture.output(res <- print(aln)), out)
  expect_identical(res, aln)
})

# --- Live service -----------------------------------------------------------

testthat::test_that("getIMGTAlignment() works against the live IPD-IMGT/HLA site", {
  testthat::skip_on_cran()
  testthat::skip_if_offline()
  testthat::skip_if_not(is_imgt_available(), "IMGT is not reachable.")

  cache <- withr::local_tempdir()
  withr::local_options(immReferent.cache = cache)

  aln <- getIMGTAlignment(gene = "DRB1", type = "PROT", suppressMessages = TRUE)
  expect_s3_class(aln, "imgtAlignment")
  # HLA-DRB1 has a 29-residue signal peptide and DRB1*01:01 opens GDTRP.
  expect_identical(aln$positions[1], "-29")
  expect_false("0" %in% aln$positions)
  expect_true(startsWith(aln$reference, "DRB1*"))
  expect_identical(
    paste(aln$alignment[aln$reference, as.character(1:5)], collapse = ""),
    "GDTRP"
  )
  expect_false(any(aln$alignment == "-"))
  expect_gt(nrow(aln$alignment), 1000L)
})
