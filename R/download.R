# This script contains the core logic for downloading reference files from IMGT
# and the IPD-IMGT/HLA database.

# --- Constants and Mappings for IMGT TCR/BCR Queries ---

.species_map <- list(
  human = "Homo+sapiens",
  mouse = "Mus",
  rat = "Rattus+norvegicus",
  rabbit = "Oryctolagus+cuniculus",
  pig = "Sus+scrofa",
  dog = "Canis+lupus+familiaris", 
  "rhesus_monkey" = "Macaca+mulatta",
  "cyno_monkey" = "Macaca+fascicularis"
)

.species_replace_map <- list(
  human = "Homo sapiens",
  mouse = "Mus musculus",
  rat = "Rattus norvegicus",
  rabbit = "Oryctolagus cuniculus",
  pig = "Sus+scrofa",
  dog = "Canis+lupus+familiaris",
  "rhesus_monkey" = "Macaca mulatta",
  "cyno_monkey" = "Macaca fascicularis"
)

# --- HLA Download Logic ---

.hla_base_url <- "ftp://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/"

#' @title Fetch a Single FASTA File from an IMGT Query
#' @description Internal function to perform the HTTP request and parsing for a
#' single IMGT GENE-DB query.
#' @param url The full IMGT query URL.
#' @param dest_file The path where the downloaded FASTA file should be saved.
#' @param species_key The key for the species (e.g., "human") for cleaning headers.
#' @importFrom httr RETRY status_code content
#' @importFrom rvest read_html html_nodes html_text
#' @noRd
.fetch_imgt_query <- function(url, dest_file, species_key) {
  tryCatch({
    resp <- httr::RETRY("GET", url, times = 3, pause_base = 5, pause_cap = 60)
    if (httr::status_code(resp) >= 400) {
      warning("Failed to download ", url, " with status ", httr::status_code(resp))
      return(invisible(NULL))
    }

    fasta_text_nodes <- httr::content(resp, "text", encoding = "UTF-8") |>
      rvest::read_html() |>
      rvest::html_nodes("pre")

    if (length(fasta_text_nodes) < 2) {
      warning("Could not find FASTA content in ", url)
      return(invisible(NULL))
    }
    fasta_text <- fasta_text_nodes[[2]] |> rvest::html_text()

    if (nchar(fasta_text) > 0) {
      clean_species_name <- gsub(" ", "_", .species_replace_map[[species_key]])
      fasta_text <- gsub(.species_replace_map[[species_key]], clean_species_name, fasta_text)
      writeLines(fasta_text, dest_file)
    } else {
      warning("Empty FASTA content from ", url)
    }
  }, error = function(e) {
    warning("Error downloading or processing ", url, ": ", e$message)
  })
  return(invisible(NULL))
}


#' @title Fetch a Single HLA FASTA File from GitHub
#' @description Internal function to download a pre-compiled HLA FASTA file.
#' The download is written to a temporary file beside the destination and only
#' moved into place once it has completed, so that an interrupted transfer
#' cannot leave a truncated FASTA in the cache to be read later as if it were
#' whole.
#' @param file_type The type of HLA sequence to download. One of "nuc", "prot".
#' @param dest_file The path where the downloaded FASTA file should be saved.
#' @importFrom httr write_disk
#' @noRd
.fetch_hla_file <- function(file_type = "nuc", dest_file) {
  if (!file_type %in% c("nuc", "prot")) {
    stop("file_type must be one of 'nuc' or 'prot'.")
  }

  file_name <- paste0("hla_", file_type, ".fasta")
  url <- paste0(.hla_base_url, file_name)
  part_file <- paste0(dest_file, ".part")
  on.exit(unlink(part_file), add = TRUE)

  tryCatch({
    resp <- httr::RETRY("GET", url, times = 3, pause_base = 5, pause_cap = 60,
                        httr::write_disk(part_file, overwrite = TRUE))
    if (httr::status_code(resp) >= 400) {
      warning("Failed to download ", url, " with status ", httr::status_code(resp))
    } else if (!file.exists(part_file) || file.info(part_file)$size == 0) {
      warning("Empty FASTA downloaded from ", url)
    } else {
      file.rename(part_file, dest_file)
    }
  }, error = function(e) {
    warning("Error downloading ", url, ": ", e$message)
  })
  return(invisible(NULL))
}


#' @title Fetch a Single IPD-IMGT/HLA Alignment File
#' @description Internal function to download one of the IPD-IMGT/HLA
#' \code{alignments/} files, for example \code{A_prot.txt} or \code{DRB1_nuc.txt}.
#' The download is written to a temporary file beside the destination and only
#' moved into place once it has completed, so that an interrupted transfer
#' cannot leave a truncated alignment in the cache to be read later as if it
#' were whole.
#' @param gene The locus stem as IPD-IMGT/HLA writes it (e.g. \code{"A"},
#'   \code{"DRB1"}).
#' @param file_type The alignment to download. One of "nuc", "prot".
#' @param dest_file The path where the downloaded alignment should be saved.
#' @importFrom httr write_disk
#' @noRd
.fetch_hla_alignment <- function(gene, file_type = "prot", dest_file) {
  if (!file_type %in% c("nuc", "prot")) {
    stop("file_type must be one of 'nuc' or 'prot'.")
  }

  file_name <- paste0(gene, "_", file_type, ".txt")
  url <- paste0(.hla_base_url, "alignments/", file_name)
  part_file <- paste0(dest_file, ".part")
  on.exit(unlink(part_file), add = TRUE)

  tryCatch({
    resp <- httr::RETRY("GET", url, times = 3, pause_base = 5, pause_cap = 60,
                        httr::write_disk(part_file, overwrite = TRUE))
    if (httr::status_code(resp) >= 400) {
      warning("Failed to download ", url, " with status ", httr::status_code(resp))
    } else if (!file.exists(part_file) || file.info(part_file)$size == 0) {
      warning("Empty alignment downloaded from ", url)
    } else {
      file.rename(part_file, dest_file)
    }
  }, error = function(e) {
    warning("Error downloading ", url, ": ", e$message)
  })
  return(invisible(NULL))
}
