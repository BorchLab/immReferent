# immReferent 1.3.1

## New Features

* Added IPD-IMGT/HLA sequence **alignment** support, so that IMGT-canonical
  residue numbering comes from the authoritative alignment files rather than
  being inferred from unaligned FASTA:
    - `getIMGTAlignment()`: Download and parse an IPD-IMGT/HLA alignment
    - `loadIMGTAlignment()`: Load a cached alignment without re-downloading
    - `refreshIMGTAlignment()`: Force re-download of a cached alignment
    - `print()` method for the returned `imgtAlignment` objects
* Alignments are returned as a character matrix keyed by full IMGT allele name
  and labeled with the IMGT positions verbatim, including the negative leader
  peptide positions (there is no position 0) and `"<position>.<n>"` labels for
  columns that are insertions relative to the reference allele.
* `"-"` is expanded against the reference allele, while `"."` (indel), `"*"`
  (unknown) and `"X"` (stop) stay distinguishable from one another and from a
  real residue. Exon and domain boundaries marked with `"|"` are reported in
  the `boundaries` element instead of being discarded.
* Alignments use the same cache, download and `refresh` machinery as the rest
  of the package's reference data.

## Bug Fixes

* HLA downloads (both the `hla_nuc.fasta`/`hla_prot.fasta` references and the
  alignment files) are now written to a temporary file and moved into place
  only once the transfer completes, so an interrupted download can no longer
  leave a truncated file in the cache to be read later as if it were whole.

## Underlying Changes

* `R CMD check` now also runs in the Bioconductor devel container with
  `BiocCheck`, alongside the existing CRAN-based matrix. The package ships on
  Bioconductor but was only ever checked against CRAN, so Bioconductor-specific
  problems could not surface before the build system found them.
* Declared `Language: en-US`. `spelling` was already in `Suggests` and
  `inst/WORDLIST` already existed, but with no locale declared the spelling
  check had nothing to run against.

# immReferent 1.2.0

* Bioconductor 3.24 release. No user-visible changes; the version was bumped
  by the Bioconductor release process.

# immReferent 1.0.0

* First Bioconductor release (Bioconductor 3.23). Contents are the 0.99.7
  submission candidate described below, plus a correction to the export
  function names.

# immReferent 0.99.7

## New Features

* Added OGRDB (AIRR Community) support with full suite of functions:
    - `getOGRDB()`: Download germline sets from OGRDB
    - `loadOGRDB()`: Load OGRDB sequences into environment
    - `refreshOGRDB()`: Update locally cached OGRDB sequences
    - `listOGRDB()`: List archived OGRDB germline set versions
    - `is_ogrdb_available()`: Check OGRDB service availability
* Added export functions for popular immune repertoire analysis tools:
    - `exportMiXCR()`: Export sequences for MiXCR custom library building
    - `exportTRUST4()`: Export sequences for TRUST4 analysis
    - `exportCellRanger()`: Export sequences for 10x Cell Ranger VDJ reference
    - `exportIgBLAST()`: Export sequences for IgBLAST database creation
* Export functions work with sequences from both IMGT and OGRDB sources
* Redirected HLA-based queries to IPD-IMGT/HLA FTP site for improved reliability
* Added support for additional species: cynomolgus monkey, pig, and dog

## Documentation Improvements

* Added package-level man page (`immReferent-package`)
* Renamed getting-started vignette to `immReferent` and expanded content
* Expanded caching vignette with additional guidance
* Standardized roxygen2 documentation across all functions with proper
  formatting using `\code{}`, `\strong{}`, `\itemize{}`, and `\url{}`
* Added comprehensive `@seealso` sections linking related functions
* Improved parameter documentation with explicit type specifications
* Added return value documentation to OGRDB functions
* Added Bioconductor installation instructions to README and vignette

## Infrastructure

* Set up GitHub Actions CI (R-CMD-check on macOS, Windows, Ubuntu)
* Added test coverage reporting via codecov
* Added PR command workflows for `/document` and `/style`
* CI now runs on `main`, `master`, and `devel` branches
* Updated R version dependency from 4.2.0 to 4.5.0
* Added spelling wordlist

## Testing

* Reorganized test suite: split monolithic test file into focused modules
    - `test-mainIMGT.R`, `test-mainOGRDB.R`, `test-export.R`
    - `test-cache.R`, `test-dowload.R`, `test-utils.R`
* Added comprehensive unit tests for export, OGRDB, cache, download, and
  utility functions

## Bug Fixes

* Fixed typo in `is_ogrdb_available()` documentation (was incorrectly
  referencing IMGT)
* Fixed BiocCheck findings from initial submission

# immReferent 0.99.0

* Initial release with IMGT sequence downloading, caching, and loading
