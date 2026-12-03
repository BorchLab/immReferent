# This file contains the parser and user-facing functions for the IPD-IMGT/HLA
# sequence alignment files.

# --- Constants ---------------------------------------------------------------

# Genes whose IPD-IMGT/HLA alignment file name is not simply the upper-case
# form of the requested locus.
.hla_alignment_gene_aliases <- c(
  CLASSI = "ClassI"
)

#' @title Normalize a Locus Name to an IPD-IMGT/HLA Alignment File Stem
#' @description Internal helper that turns a user-supplied locus (for example
#' \code{"A"}, \code{"hla-a"} or \code{"DRB1"}) into the stem used by the
#' IPD-IMGT/HLA alignment file names.
#' @param gene Character string naming the locus.
#' @return A character string such as \code{"A"} or \code{"DRB1"}.
#' @noRd
.hla_alignment_gene <- function(gene) {
  if (!is.character(gene) || length(gene) != 1L || is.na(gene) || !nzchar(gene)) {
    stop("'gene' must be a single non-empty character string.", call. = FALSE)
  }
  stem <- toupper(trimws(gene))
  stem <- sub("^HLA[-_ ]?", "", stem)
  if (!nzchar(stem)) {
    stop("'gene' must name a single HLA locus (e.g. \"A\", \"B\", \"DRB1\").",
         call. = FALSE)
  }
  if (stem %in% names(.hla_alignment_gene_aliases)) {
    stem <- .hla_alignment_gene_aliases[[stem]]
  }
  stem
}

# --- Position arithmetic -----------------------------------------------------

# IMGT numbering has no position 0: the residue before 1 is -1. These two
# helpers move along that axis.
.imgt_pos_forward <- function(p, n = 1L) {
  v <- p + n
  if (p < 0 && v >= 0) v <- v + 1L
  v
}

.imgt_pos_backward <- function(p, n = 1L) {
  v <- p - n
  if (p > 0 && v <= 0) v <- v - 1L
  v
}

# --- Low-level parsing -------------------------------------------------------

#' @title Split an Alignment File into Blocks
#' @description Internal helper that locates the wrapped alignment blocks in an
#' IPD-IMGT/HLA alignment file. Each block consists of one or more numbering
#' lines (\code{Prot}, \code{cDNA}, \code{AA codon} or \code{gDNA}), a tick line
#' made up only of spaces and \code{"|"}, and then one data row per allele.
#' @param lines Character vector of the file's lines.
#' @param num_key The numbering key that opens a block, \code{"Prot"} or
#'   \code{"cDNA"}.
#' @return A list of blocks, each a list with elements \code{numbering} (the
#'   numbering line that carries the coordinate labels), \code{ticks} (the tick
#'   line) and \code{rows} (the raw data rows).
#' @noRd
.split_alignment_blocks <- function(lines, num_key) {
  num_any <- "^[[:space:]]*(Prot|cDNA|AA codon|gDNA)[[:space:]]+\\S"
  num_this <- paste0("^[[:space:]]*", num_key, "[[:space:]]+\\S")
  n <- length(lines)
  blocks <- list()
  i <- 1L

  while (i <= n) {
    if (!grepl(num_this, lines[i])) {
      i <- i + 1L
      next
    }
    numbering <- lines[i]
    j <- i + 1L
    # Skip any further numbering lines (nucleotide files carry an "AA codon"
    # line in addition to the "cDNA" line).
    while (j <= n && grepl(num_any, lines[j])) j <- j + 1L

    if (j > n || !grepl("^[ |]*\\|[ |]*$", lines[j])) {
      stop("Malformed alignment file: no tick line follows the '", num_key,
           "' numbering line.", call. = FALSE)
    }
    ticks <- lines[j]

    k <- j + 1L
    first <- k
    while (k <= n && grepl("^ \\S", lines[k])) k <- k + 1L
    if (k == first) {
      stop("Malformed alignment file: alignment block carries no allele rows.",
           call. = FALSE)
    }

    blocks[[length(blocks) + 1L]] <- list(
      numbering = numbering,
      ticks     = ticks,
      rows      = lines[seq.int(first, k - 1L)]
    )
    i <- k
  }

  if (length(blocks) == 0L) {
    stop("Malformed alignment file: no '", num_key,
         "' alignment blocks were found.", call. = FALSE)
  }
  blocks
}

#' @title Read the Commented Header of an Alignment File
#' @description Internal helper that collects the \code{"# key: value"} lines
#' that IPD-IMGT/HLA writes at the top of each alignment file.
#' @param lines Character vector of the file's lines.
#' @return A named list of header values.
#' @noRd
.parse_alignment_header <- function(lines) {
  other <- which(!startsWith(lines, "#"))
  n_head <- if (length(other) == 0L) length(lines) else other[1] - 1L
  head_lines <- if (n_head >= 1L) lines[seq_len(n_head)] else character(0)
  out <- list()
  for (l in head_lines) {
    kv <- sub("^#[[:space:]]*", "", l)
    key <- sub(":.*$", "", kv)
    if (identical(key, kv)) next
    out[[trimws(key)]] <- trimws(sub("^[^:]*:", "", kv))
  }
  out
}

#' @title Positions of the Coordinate Labels on a Numbering Line
#' @description Internal helper that pairs each \code{"|"} on a tick line with
#' the label that starts in the same column of the numbering line above it.
#' @param numbering The numbering line.
#' @param ticks The tick line.
#' @return A data frame with columns \code{col} (1-based column of the tick) and
#'   \code{label} (the integer coordinate, or \code{NA}).
#' @noRd
.alignment_tick_labels <- function(numbering, ticks) {
  tick_cols <- which(strsplit(ticks, "", fixed = TRUE)[[1]] == "|")
  if (length(tick_cols) == 0L) {
    return(data.frame(col = integer(0), label = integer(0)))
  }
  m <- gregexpr("\\S+", numbering)[[1]]
  starts <- as.integer(m)
  tokens <- if (starts[1] == -1L) character(0) else regmatches(numbering, gregexpr("\\S+", numbering))[[1]]

  label <- vapply(tick_cols, function(tc) {
    hit <- which(starts == tc)
    if (length(hit) == 0L) return(NA_integer_)
    suppressWarnings(as.integer(tokens[hit[1]]))
  }, integer(1))

  data.frame(col = tick_cols, label = label)
}

# --- Block assembly ---------------------------------------------------------

#' @title Turn One Alignment Block into a Character Matrix
#' @description Internal helper that reads a single wrapped block. Allele rows
#' are split on whitespace, so the variable group widths used by IPD-IMGT/HLA
#' (ten residues for protein alignments, codons for nucleotide alignments) do
#' not have to be known in advance. The exon and domain boundaries marked with
#' \code{"|"} are removed from the sequences and reported separately.
#' @param block A block as returned by \code{.split_alignment_blocks()}.
#' @param alleles Optional character vector of allele names to keep.
#' @return A list with elements \code{alleles}, \code{matrix} (one single
#'   character per cell, \code{"-"} already expanded against the block's
#'   reference row), \code{reference} (the block's reference allele),
#'   \code{reference_seq} (the reference row, as a character vector of columns),
#'   \code{boundaries} (columns after which a \code{"|"} fell) and
#'   \code{anchor} (a \code{list(col, label)} taken from the tick line, or
#'   \code{NULL}).
#' @noRd
.parse_alignment_block <- function(block, alleles = NULL) {
  rows <- block$rows

  # Allele name, and the column in which the sequence field starts. Every row
  # of a block shares that column, so the first row settles it.
  names_m <- regmatches(rows, regexpr("^ \\S+", rows))
  allele <- substring(names_m, 2L)
  prefix <- regmatches(rows[1], regexpr("^ \\S+[[:space:]]+", rows[1]))
  seq_start <- if (length(prefix) == 0L) nchar(names_m[1]) + 1L else nchar(prefix)

  raw <- substring(rows, nchar(names_m) + 1L)
  seqs <- gsub("[[:space:]]", "", raw)

  # Boundaries, and the reference row, come from the first row of the block:
  # that is the sequence every "-" in the block refers to.
  ref_chars <- strsplit(seqs[1], "", fixed = TRUE)[[1]]
  bar <- which(ref_chars == "|")
  # Number of real alignment columns that precede each "|".
  boundaries <- bar - seq_along(bar)
  ref_chars <- ref_chars[ref_chars != "|"]

  # A block spans as many columns as its widest row. The reference row is
  # usually the widest, but not always: in a trailing block it can stop before
  # the partial alleles below it do. Columns the reference never reaches are
  # unknown for it.
  width <- max(nchar(gsub("|", "", seqs, fixed = TRUE)))
  if (length(ref_chars) < width) {
    ref_chars <- c(ref_chars, rep("*", width - length(ref_chars)))
  }

  keep <- if (is.null(alleles)) seq_along(allele) else which(allele %in% alleles)
  # The reference row is needed to expand "-" even when it was not requested.
  keep <- sort(unique(c(1L, keep)))

  mat <- matrix("*", nrow = length(keep), ncol = width,
                dimnames = list(allele[keep], NULL))
  for (ri in seq_along(keep)) {
    s <- seqs[keep[ri]]
    if (!nzchar(s)) next
    cs <- strsplit(s, "", fixed = TRUE)[[1]]
    cs <- cs[cs != "|"]
    if (length(cs) > width) cs <- cs[seq_len(width)]
    mat[ri, seq_along(cs)] <- cs
  }

  # "-" means "identical to the reference row at this column".
  dash <- which(mat == "-")
  if (length(dash)) {
    mat[dash] <- ref_chars[((dash - 1L) %/% nrow(mat)) + 1L]
  }

  # Anchor: a tick that falls on a real sequence column of the reference row.
  ticks <- .alignment_tick_labels(block$numbering, block$ticks)
  anchor <- NULL
  for (ti in seq_len(nrow(ticks))) {
    tc <- ticks$col[ti]
    if (is.na(ticks$label[ti])) next
    if (tc <= seq_start) {
      # The tick sits in the name padding, which IPD-IMGT/HLA uses for
      # coordinates that fall before the first alignment column. One padding
      # column stands for one position.
      if (is.null(anchor)) {
        anchor <- list(col = 1L - (seq_start + 1L - tc), label = ticks$label[ti],
                       padded = TRUE)
      }
      next
    }
    if (substring(rows[1], tc, tc) == " ") next
    col <- nchar(gsub("[[:space:]]", "", substring(rows[1], seq_start + 1L, tc)))
    col <- col - sum(bar <= col)
    anchor <- list(col = col, label = ticks$label[ti], padded = FALSE)
    break
  }

  list(
    alleles       = allele[keep],
    matrix        = mat,
    reference     = allele[1],
    reference_seq = ref_chars,
    boundaries    = boundaries,
    anchor        = anchor
  )
}

# --- Numbering --------------------------------------------------------------

#' @title Assign IMGT Position Labels to Alignment Columns
#' @description Internal helper that labels every alignment column. Columns in
#' which the reference allele carries a residue take the next IMGT position
#' (skipping 0, which IMGT numbering does not use); columns in which the
#' reference carries a gap are insertions relative to the reference and are
#' labeled \code{"<position>.<n>"}.
#' @param ref_chars Character vector, one entry per alignment column, holding
#'   the reference allele.
#' @param first_pos The IMGT position of the first reference residue.
#' @return A character vector of position labels.
#' @noRd
.imgt_position_labels <- function(ref_chars, first_pos) {
  n <- length(ref_chars)
  pos <- character(n)
  is_res <- ref_chars != "."
  k <- cumsum(is_res)

  if (any(is_res)) {
    v <- first_pos + k[is_res] - 1L
    if (first_pos < 0L) v <- v + (v >= 0L)
    pos[is_res] <- as.character(v)
  }

  if (any(!is_res)) {
    # Insertions are numbered from the preceding reference position; before the
    # first reference residue they hang off the position that would precede it.
    before <- .imgt_pos_backward(first_pos, 1L)
    base <- ifelse(k[!is_res] == 0L, as.character(before), pos[is_res][pmax(k[!is_res], 1L)])
    run <- unlist(lapply(rle(k[!is_res])$lengths, seq_len), use.names = FALSE)
    pos[!is_res] <- paste0(base, ".", run)
  }

  pos
}

# --- Full-file parsing ------------------------------------------------------

#' @title Parse an IPD-IMGT/HLA Alignment File
#' @description Internal workhorse behind \code{\link{getIMGTAlignment}}. It
#' concatenates the wrapped blocks horizontally, expands \code{"-"} against the
#' reference allele, derives the IMGT position labels from the coordinate ticks
#' and collects the exon or domain boundaries.
#' @param file Path to an alignment file, or \code{NULL} when \code{lines} is
#'   supplied.
#' @param lines Character vector of the file's lines, used instead of
#'   \code{file} by the tests.
#' @param type Either \code{"PROT"} or \code{"NUC"}.
#' @param gene Optional locus name recorded on the result.
#' @param alleles Optional character vector of allele names to keep.
#' @return An object of class \code{"imgtAlignment"}.
#' @noRd
.parse_hla_alignment <- function(file = NULL,
                                 lines = NULL,
                                 type = c("PROT", "NUC"),
                                 gene = NA_character_,
                                 alleles = NULL) {
  type <- match.arg(type)
  if (is.null(lines)) {
    if (is.null(file) || !file.exists(file)) {
      stop("Alignment file not found: ", file, call. = FALSE)
    }
    lines <- readLines(file, warn = FALSE)
  }

  header <- .parse_alignment_header(lines)
  num_key <- if (type == "PROT") "Prot" else "cDNA"
  blocks <- lapply(.split_alignment_blocks(lines, num_key),
                   .parse_alignment_block, alleles = alleles)

  # Horizontal concatenation. Alleles keep the order of first appearance, and
  # columns an allele never reaches stay "*" (unknown), the character
  # IPD-IMGT/HLA itself uses for unsequenced positions.
  widths <- vapply(blocks, function(b) ncol(b$matrix), integer(1))
  offset <- cumsum(c(0L, widths))
  n_col <- sum(widths)

  all_alleles <- unique(unlist(lapply(blocks, `[[`, "alleles"), use.names = FALSE))
  if (!is.null(alleles)) {
    wanted <- intersect(alleles, all_alleles)
    missing <- setdiff(alleles, all_alleles)
    if (length(missing)) {
      warning("Allele(s) not present in the alignment: ",
              paste(missing, collapse = ", "), call. = FALSE)
    }
    # Always keep the reference, so that the numbering stays interpretable.
    all_alleles <- unique(c(blocks[[1]]$reference, wanted))
  }

  mat <- matrix("*", nrow = length(all_alleles), ncol = n_col,
                dimnames = list(all_alleles, NULL))
  ref_chars <- character(n_col)
  boundaries <- integer(0)

  for (bi in seq_along(blocks)) {
    b <- blocks[[bi]]
    cols <- offset[bi] + seq_len(widths[bi])
    rows <- intersect(all_alleles, b$alleles)
    if (length(rows)) mat[rows, cols] <- b$matrix[rows, , drop = FALSE]
    ref_chars[cols] <- b$reference_seq
    if (length(b$boundaries)) boundaries <- c(boundaries, offset[bi] + b$boundaries)
  }

  # One anchor is enough: the first block's tick fixes the coordinate system and
  # the reference track carries it across every block.
  anchor <- blocks[[1]]$anchor
  if (is.null(anchor) || is.na(anchor$label)) {
    stop("Could not read a coordinate label from the first alignment block.",
         call. = FALSE)
  }
  if (isTRUE(anchor$padded)) {
    first_pos <- .imgt_pos_forward(anchor$label, 1L - anchor$col)
  } else {
    # The tick names the first reference residue at or after its column.
    at <- anchor$col
    while (at <= n_col && ref_chars[at] == ".") at <- at + 1L
    n_before <- sum(ref_chars[seq_len(at - 1L)] != ".")
    first_pos <- .imgt_pos_backward(anchor$label, n_before)
  }

  positions <- .imgt_position_labels(ref_chars, first_pos)
  colnames(mat) <- positions

  # Every later block also carries a tick. Checking them catches a numbering
  # that has drifted, which happens in the trailing blocks of a few files.
  for (bi in seq_along(blocks)[-1]) {
    a <- blocks[[bi]]$anchor
    if (is.null(a) || is.na(a$label) || isTRUE(a$padded)) next
    at <- offset[bi] + a$col
    while (at <= n_col && ref_chars[at] == ".") at <- at + 1L
    if (at <= n_col && !identical(positions[at], as.character(a$label))) {
      warning("Alignment block ", bi, " is labeled ", a$label,
              " where the concatenated reference gives ", positions[at],
              "; the numbering of this file may be inconsistent.", call. = FALSE)
    }
  }

  if (length(boundaries)) {
    boundaries <- boundaries[boundaries >= 1L & boundaries <= n_col]
    # Name each boundary after the last numbered reference position before it,
    # so that an exon end reads as an IMGT position rather than an insertion.
    last_num <- cummax(ifelse(ref_chars != ".", seq_len(n_col), 0L))
    names(boundaries) <- ifelse(last_num[boundaries] == 0L, NA_character_,
                                positions[pmax(last_num[boundaries], 1L)])
  }

  structure(
    list(
      alignment  = mat,
      positions  = positions,
      reference  = blocks[[1]]$reference,
      boundaries = boundaries,
      gene       = gene,
      type       = type,
      version    = if (is.null(header$version)) NA_character_ else header$version,
      date       = if (is.null(header$date)) NA_character_ else header$date,
      source     = if (is.null(header$origin)) NA_character_ else header$origin
    ),
    class = "imgtAlignment"
  )
}

# --- User-facing functions --------------------------------------------------

#' @title Download and Load IPD-IMGT/HLA Sequence Alignments
#'
#' @description Downloads and parses an IPD-IMGT/HLA \emph{alignment} file and
#' returns the alignment together with its IMGT position labels. Unlike
#' \code{\link{getIMGT}}, which returns the unaligned reference sequences, this
#' function preserves the canonical IMGT numbering, the indel and unknown
#' characters and the exon or domain boundaries exactly as IPD-IMGT/HLA
#' records them, so that position-level analyses do not have to infer an offset
#' from unaligned sequence. Downloads are cached in the same place as the rest
#' of the package's reference data.
#'
#' @details The alignment files wrap long sequences across repeated blocks;
#' these are concatenated horizontally per allele. In the files themselves,
#' \code{"-"} means "identical to the reference allele at this position"; those
#' are expanded here, so every cell of the returned matrix holds a residue or
#' base, or one of the following:
#' \itemize{
#'   \item \code{"."} an indel (gap) at that alignment column;
#'   \item \code{"*"} an unknown or unsequenced position, including every
#'     column an allele's partial sequence never reaches;
#'   \item \code{"X"} a stop codon, in protein alignments.
#' }
#'
#' Column names, and the \code{positions} element, carry the IMGT labels
#' verbatim: negative positions for the leader peptide (the mature protein
#' starts at 1 and there is no position 0), and \code{"<position>.<n>"} for
#' columns that are insertions relative to the reference allele. A residue can
#' therefore be looked up directly, for example
#' \code{x$alignment["A*01:01:01:01", "97"]}.
#'
#' @param gene Character string naming the HLA locus, for example \code{"A"},
#'   \code{"HLA-A"}, \code{"B"}, \code{"C"}, \code{"DRB1"} or \code{"DQB1"}.
#'   Any locus for which IPD-IMGT/HLA publishes an alignment file may be used.
#'   The classical loci are large: the HLA-A nucleotide alignment is several
#'   tens of megabytes.
#' @param type Character string specifying which alignment to retrieve. Either
#'   \code{"PROT"} for the amino acid alignment (IMGT residue numbering) or
#'   \code{"NUC"} for the nucleotide (cDNA) alignment.
#' @param species Character string; only \code{"human"} is available from
#'   IPD-IMGT/HLA. Present for symmetry with \code{\link{getIMGT}}.
#' @param alleles Optional character vector of full IMGT allele names (for
#'   example \code{"A*01:01:01:01"}) to keep. Useful for the nucleotide
#'   alignments, which are large. The reference allele is always retained.
#' @param refresh Logical. If \code{TRUE}, forces a re-download of the
#'   alignment file even if it exists in the cache. Default is \code{FALSE}.
#' @param suppressMessages Logical. If \code{TRUE}, suppresses the license and
#'   other informational messages. Default is \code{FALSE}.
#'
#' @return An object of class \code{"imgtAlignment"}: a list with the elements
#' \itemize{
#'   \item \code{alignment}: a character matrix with one row per allele and one
#'     column per alignment column. Row names are full IMGT allele names as the
#'     file writes them; column names are the IMGT position labels.
#'   \item \code{positions}: a character vector of the IMGT position labels, in
#'     column order.
#'   \item \code{reference}: the allele the alignment is expanded against.
#'   \item \code{boundaries}: a named integer vector of the alignment columns
#'     \emph{after} which an exon or domain boundary (\code{"|"}) falls, named
#'     by the last IMGT position at or before that column. For \code{"NUC"}
#'     these are the exon ends in cDNA coordinates. Empty for protein
#'     alignments, which carry no boundary markers.
#'   \item \code{gene}, \code{type}: the request that produced the alignment.
#'   \item \code{version}, \code{date}, \code{source}: the IPD-IMGT/HLA release
#'     recorded in the file's header.
#' }
#'
#' @export
#' @seealso
#' \code{\link{loadIMGTAlignment}}, \code{\link{refreshIMGTAlignment}} for
#' convenience wrappers
#'
#' \code{\link{getIMGT}} for the unaligned IMGT and IPD-IMGT/HLA sequences
#'
#' @examples
#' if(is_imgt_available()) {
#'   # The HLA-A amino acid alignment, in IMGT residue numbering
#'   aln <- getIMGTAlignment(gene = "A", type = "PROT")
#'
#'   # Residue 97 of the reference allele
#'   aln$alignment[aln$reference, "97"]
#'
#'   # The leader peptide runs from a negative position up to -1
#'   head(aln$positions)
#' }
getIMGTAlignment <- function(gene,
                             type = c("PROT", "NUC"),
                             species = "human",
                             alleles = NULL,
                             refresh = FALSE,
                             suppressMessages = FALSE) {

  .show_license_message(suppress = suppressMessages)
  type <- match.arg(type)
  if (!identical(tolower(species), "human")) {
    stop("IPD-IMGT/HLA alignments are only available for species = \"human\".",
         call. = FALSE)
  }
  stem <- .hla_alignment_gene(gene)
  file_type <- if (type == "NUC") "nuc" else "prot"

  cache_dir <- .get_cache_dir()
  .ensure_cache_dir()
  align_dir <- file.path(cache_dir, "human", "hla", "alignments")
  if (!dir.exists(align_dir)) dir.create(align_dir, recursive = TRUE)
  dest_file <- file.path(align_dir, paste0(stem, "_", file_type, ".txt"))

  if (refresh || !file.exists(dest_file)) {
    if (!is_imgt_available()) stop("Internet connection unavailable.")
    if (!suppressMessages) {
      message("-> Downloading HLA-", stem, " ", type, " alignment...")
    }
    .fetch_hla_alignment(gene = stem, file_type = file_type, dest_file = dest_file)
    .update_cache_metadata(species = "human",
                           gene = paste0("HLA-", stem, "_", file_type, "_alignment"))
  } else if (!suppressMessages) {
    message("-> Loading HLA-", stem, " ", type, " alignment from cache.")
  }

  if (!file.exists(dest_file) || file.info(dest_file)$size == 0) {
    stop("Failed to find or download the HLA-", stem, " ", type, " alignment.",
         call. = FALSE)
  }

  if (!suppressMessages) message("-> Parsing alignment.")
  .parse_hla_alignment(file = dest_file, type = type, gene = stem,
                       alleles = alleles)
}


#' @title Load a Cached IPD-IMGT/HLA Alignment
#'
#' @description Loads an alignment from the local cache without forcing a
#' download. This function is a convenience wrapper for
#' \code{getIMGTAlignment(refresh = FALSE)}. If the alignment is not found in
#' the cache it will be downloaded, unless an internet connection is
#' unavailable.
#'
#' @inheritParams getIMGTAlignment
#'
#' @return An object of class \code{"imgtAlignment"}; see
#'   \code{\link{getIMGTAlignment}}.
#'
#' @export
#' @seealso
#' \code{\link{getIMGTAlignment}} for the main download function
#'
#' \code{\link{refreshIMGTAlignment}} to force re-download
#'
#' @examples
#' if(is_imgt_available()) {
#'   # Ensure the alignment is cached, then load it from the cache
#'   getIMGTAlignment(gene = "A", type = "PROT", suppressMessages = TRUE)
#'   aln <- loadIMGTAlignment(gene = "A", type = "PROT")
#' }
loadIMGTAlignment <- function(gene,
                              type = c("PROT", "NUC"),
                              species = "human",
                              alleles = NULL,
                              suppressMessages = FALSE) {
  if (!suppressMessages) {
    message("-> `loadIMGTAlignment` is a wrapper for `getIMGTAlignment(refresh = FALSE)`. It will load from cache if available.")
  }
  getIMGTAlignment(gene = gene, type = type, species = species,
                   alleles = alleles, refresh = FALSE,
                   suppressMessages = suppressMessages)
}


#' @title Force Re-download of an IPD-IMGT/HLA Alignment
#'
#' @description A convenience wrapper for
#' \code{getIMGTAlignment(..., refresh = TRUE)} to ensure the local cache holds
#' the latest IPD-IMGT/HLA release of the requested alignment.
#'
#' @inheritParams getIMGTAlignment
#'
#' @return An object of class \code{"imgtAlignment"}; see
#'   \code{\link{getIMGTAlignment}}.
#'
#' @export
#' @seealso
#' \code{\link{getIMGTAlignment}} for the main download function
#'
#' \code{\link{loadIMGTAlignment}} to load from cache without downloading
#'
#' @examples
#' if(is_imgt_available()) {
#'   # Force a re-download of the HLA-DRA amino acid alignment
#'   aln <- refreshIMGTAlignment(gene = "DRA", type = "PROT")
#' }
refreshIMGTAlignment <- function(gene,
                                 type = c("PROT", "NUC"),
                                 species = "human",
                                 alleles = NULL,
                                 suppressMessages = FALSE) {
  getIMGTAlignment(gene = gene, type = type, species = species,
                   alleles = alleles, refresh = TRUE,
                   suppressMessages = suppressMessages)
}


#' @title Print an IPD-IMGT/HLA Alignment
#'
#' @description Prints a one-screen summary of an \code{"imgtAlignment"}
#' object: the locus, the IPD-IMGT/HLA release, the reference allele and the
#' span of IMGT positions covered.
#'
#' @param x An object of class \code{"imgtAlignment"}, as returned by
#'   \code{\link{getIMGTAlignment}}.
#' @param ... Ignored, present for consistency with the generic.
#'
#' @return Invisibly returns \code{x}.
#'
#' @export
#' @seealso \code{\link{getIMGTAlignment}}
#'
#' @examples
#' if(is_imgt_available()) {
#'   aln <- getIMGTAlignment(gene = "DRA", type = "PROT")
#'   print(aln)
#' }
print.imgtAlignment <- function(x, ...) {
  cat("IPD-IMGT/HLA alignment\n")
  cat("  locus      : HLA-", x$gene, " (", x$type, ")\n", sep = "")
  cat("  release    : ", x$version, " (", x$date, ")\n", sep = "")
  cat("  alleles    : ", nrow(x$alignment), "\n", sep = "")
  cat("  columns    : ", ncol(x$alignment), "\n", sep = "")
  cat("  reference  : ", x$reference, "\n", sep = "")
  if (length(x$positions)) {
    cat("  positions  : ", x$positions[1], " .. ",
        x$positions[length(x$positions)], "\n", sep = "")
  }
  cat("  boundaries : ", length(x$boundaries), "\n", sep = "")
  invisible(x)
}
