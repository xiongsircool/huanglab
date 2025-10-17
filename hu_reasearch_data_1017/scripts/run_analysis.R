#!/usr/bin/env Rscript

# Workflow:
#   1. Read peak annotation files for each biological replicate.
#   2. Determine genes shared between replicates of the same condition.
#   3. Export common gene tables with contextual annotations.
#   4. Run GO enrichment (BP/MF/CC) on the shared genes for each condition.

suppressPackageStartupMessages({
  library(tidyverse)
  library(org.At.tair.db)
  library(GO.db)
})

#' Read a HOMER annotatePeaks-style table.
#' @param path Path to the annotation file.
#' @param condition_name Condition label (e.g. "dark" or "light").
#' @param replicate_name Replicate label derived from file name.
#' @return Tibble with harmonised column names and metadata.
read_annotation <- function(path, condition_name, replicate_name) {
  readr::read_tsv(
    file = path,
    col_names = FALSE,
    show_col_types = FALSE,
    progress = FALSE
  ) |>
    dplyr::transmute(
      condition = condition_name,
      replicate = replicate_name,
      chrom = X1,
      start = X2,
      end = X3,
      peak_length = X4,
      strand = X5,
      peak_id = X6,
      peak_score = X7,
      annotation = X13,
      nearest_gene_chrom = X14,
      nearest_gene_start = X15,
      nearest_gene_end = X16,
      nearest_gene_length = X17,
      nearest_gene_strand = X18,
      gene_id = X19,
      transcript_id = X20,
      distance_to_tss = as.numeric(X21)
    ) |>
    dplyr::filter(!is.na(gene_id), gene_id != "")
}

#' Summarise shared genes across replicates.
#' @param annotated_list List of annotation tibbles for a condition.
#' @param condition_name Condition label.
#' @return List with elements: ids, detail, summary, extra_annot.
summarise_common_genes <- function(annotated_list, condition_name) {
  gene_lists <- purrr::map(annotated_list, ~unique(.x$gene_id))
  common_ids <- purrr::reduce(gene_lists, intersect)
  background_ids <- sort(unique(unlist(gene_lists)))

  detail <- annotated_list |>
    purrr::list_rbind() |>
    dplyr::filter(gene_id %in% common_ids)

  extra_annot <- tibble::tibble(TAIR = character(), SYMBOL = character(), GENENAME = character())
  if (length(common_ids) > 0) {
    extra_annot <- AnnotationDbi::select(
      x = org.At.tair.db::org.At.tair.db,
      keys = common_ids,
      columns = c("SYMBOL", "GENENAME"),
      keytype = "TAIR"
    ) |>
      tibble::as_tibble() |>
      dplyr::group_by(TAIR) |>
      dplyr::summarise(
        SYMBOL = paste(unique(stats::na.omit(SYMBOL)), collapse = ";"),
        GENENAME = paste(unique(stats::na.omit(GENENAME)), collapse = ";"),
        .groups = "drop"
      )
  }

  summary <- detail |>
    dplyr::group_by(gene_id) |>
    dplyr::summarise(
      condition = condition_name,
      replicates = paste(sort(unique(replicate)), collapse = ";"),
      chrom = paste(sort(unique(chrom)), collapse = ";"),
      transcript_ids = paste(sort(unique(transcript_id)), collapse = ";"),
      annotation = paste(sort(unique(annotation)), collapse = ";"),
      distance_to_tss = paste(sort(unique(distance_to_tss)), collapse = ";"),
      peak_ids = paste(sort(unique(peak_id)), collapse = ";"),
      .groups = "drop"
    ) |>
    dplyr::left_join(extra_annot, by = c("gene_id" = "TAIR")) |>
    dplyr::relocate(condition, gene_id, SYMBOL, GENENAME)

  list(
    ids = sort(common_ids),
    background_ids = background_ids,
    detail = detail,
    summary = summary,
    extra_annot = extra_annot
  )
}

#' Run GO enrichment (BP/MF/CC) using hypergeometric tests.
#' @param tair_ids Character vector of TAIR IDs (shared genes).
#' @param background_ids Character vector of TAIR IDs considered as background universe.
#' @param condition_name Condition label.
#' @param output_dir Directory to save tables and plots.
perform_go_enrichment <- function(tair_ids, background_ids, condition_name, output_dir) {
  if (length(tair_ids) == 0) {
    message("No shared genes detected for ", condition_name, "; skipping GO analysis.")
    return(invisible(NULL))
  }

  go_map <- AnnotationDbi::select(
    x = org.At.tair.db::org.At.tair.db,
    keys = background_ids,
    columns = c("GOALL", "ONTOLOGYALL"),
    keytype = "TAIR"
  ) |>
    tibble::as_tibble() |>
    dplyr::filter(!is.na(GOALL), !is.na(ONTOLOGYALL)) |>
    dplyr::rename(
      GO_ID = GOALL,
      ONTOLOGY = ONTOLOGYALL
    )

  background_genes <- unique(go_map$TAIR)
  shared_genes <- intersect(tair_ids, background_genes)

  if (length(shared_genes) == 0) {
    message("Shared genes for ", condition_name, " lack GO annotations; skipping GO analysis.")
    return(invisible(NULL))
  }

  background_size <- length(background_genes)
  target_size <- length(shared_genes)

  go_counts <- go_map |>
    dplyr::group_by(ONTOLOGY, GO_ID) |>
    dplyr::summarise(
      bg_genes = list(unique(TAIR)),
      .groups = "drop"
    ) |>
    dplyr::mutate(bg_count = purrr::map_int(bg_genes, length))

  target_counts <- go_map |>
    dplyr::filter(TAIR %in% shared_genes) |>
    dplyr::group_by(ONTOLOGY, GO_ID) |>
    dplyr::summarise(
      target_genes = list(unique(TAIR)),
      .groups = "drop"
    ) |>
    dplyr::mutate(target_count = purrr::map_int(target_genes, length))

  combined <- go_counts |>
    dplyr::left_join(target_counts, by = c("ONTOLOGY", "GO_ID")) |>
    dplyr::mutate(
      target_count = replace_na(target_count, 0L),
      target_genes = purrr::map(target_genes, ~if (is.null(.x)) character() else .x)
    ) |>
    dplyr::filter(target_count > 0)

  if (nrow(combined) == 0) {
    message("No GO terms enriched for ", condition_name, ".")
    return(invisible(NULL))
  }

  ontology_labels <- c(BP = "bp", MF = "mf", CC = "cc")

  term_info <- AnnotationDbi::select(
    x = GO.db::GO.db,
    keys = unique(combined$GO_ID),
    columns = "TERM",
    keytype = "GOID"
  ) |>
    tibble::as_tibble()

  symbol_map <- AnnotationDbi::select(
    x = org.At.tair.db::org.At.tair.db,
    keys = unique(unlist(combined$target_genes)),
    columns = "SYMBOL",
    keytype = "TAIR"
  ) |>
    tibble::as_tibble()

  combined <- combined |>
    dplyr::rowwise() |>
    dplyr::mutate(
      pvalue = stats::phyper(target_count - 1, bg_count, background_size - bg_count, target_size, lower.tail = FALSE),
      GeneRatio = target_count / target_size,
      BgRatio = bg_count / background_size,
      target_symbols = list({
        current <- target_genes
        dplyr::semi_join(symbol_map, tibble::tibble(TAIR = current), by = "TAIR") |>
          dplyr::mutate(label = dplyr::if_else(is.na(SYMBOL) | SYMBOL == "", TAIR, SYMBOL)) |>
          dplyr::pull(label)
      })
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      p.adjust = stats::p.adjust(pvalue, method = "BH")
    ) |>
    dplyr::left_join(term_info, by = c("GO_ID" = "GOID")) |>
    dplyr::relocate(ONTOLOGY, GO_ID, TERM)

  purrr::iwalk(
    ontology_labels,
    function(prefix, ont) {
      ont_tbl <- combined |>
        dplyr::filter(ONTOLOGY == ont) |>
        dplyr::arrange(p.adjust, pvalue)

      if (nrow(ont_tbl) == 0) {
        message("No significant GO terms for ", condition_name, " (", ont, ").")
        return(invisible(NULL))
      }

      output_table <- ont_tbl |>
        dplyr::mutate(
          gene_symbols = purrr::map_chr(target_symbols, ~paste(.x, collapse = ";"))
        ) |>
        dplyr::select(
          ONTOLOGY,
          GO_ID,
          TERM,
          Count = target_count,
          GeneRatio,
          BgRatio,
          pvalue,
          p.adjust,
          qvalue = p.adjust,
          gene_symbols
        )

      table_path <- file.path(output_dir, sprintf("%s_go_%s.tsv", condition_name, prefix))
      readr::write_tsv(output_table, table_path)

      plot_data <- ont_tbl |>
        dplyr::slice_head(n = 20) |>
        dplyr::mutate(
          TERM = forcats::fct_reorder(TERM, GeneRatio)
        )

      plot_path <- file.path(output_dir, sprintf("%s_go_%s_dotplot.pdf", condition_name, prefix))
      plot_obj <- ggplot2::ggplot(plot_data, ggplot2::aes(x = GeneRatio, y = TERM)) +
        ggplot2::geom_point(ggplot2::aes(size = target_count, color = p.adjust)) +
        ggplot2::scale_color_continuous(name = "FDR", low = "#2166AC", high = "#B2182B", trans = "reverse") +
        ggplot2::scale_size(name = "Gene count") +
        ggplot2::labs(
          title = sprintf("%s GO %s enrichment", condition_name, toupper(prefix)),
          x = "Gene ratio",
          y = NULL
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
          plot.title = ggplot2::element_text(face = "bold"),
          axis.text.y = ggplot2::element_text(size = 10)
        )
      ggplot2::ggsave(filename = plot_path, plot = plot_obj, width = 8, height = 6, units = "in")
    }
  )
}

#' Persist analysis products to disk.
#' @param outputs List returned by summarise_common_genes().
#' @param condition_name Condition label.
#' @param output_dir Directory for result files.
write_outputs <- function(outputs, condition_name, output_dir) {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  readr::write_lines(
    outputs$ids,
    file.path(output_dir, sprintf("%s_common_genes.txt", condition_name))
  )

  outputs$summary |>
    readr::write_tsv(file.path(output_dir, sprintf("%s_common_genes_summary.tsv", condition_name)))

  outputs$detail |>
    readr::write_tsv(file.path(output_dir, sprintf("%s_common_genes_detailed.tsv", condition_name)))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  input_dir <- if (length(args) >= 1) args[1] else file.path("data", "raw")
  output_dir <- if (length(args) >= 2) args[2] else file.path("results")

  stopifnot(dir.exists(input_dir))

  groups <- list(
    dark = c("dark-1_peaks_annotation.txt", "dark-2_peaks_annotation.txt"),
    light = c("light-1_peaks_annotation.txt", "light-2_peaks_annotation.txt")
  )

  purrr::iwalk(
    groups,
    function(files, condition_name) {
      message("Processing condition: ", condition_name)
      replicate_paths <- file.path(input_dir, files)

      missing_files <- replicate_paths[!file.exists(replicate_paths)]
      if (length(missing_files) > 0) {
        stop("Missing files for ", condition_name, ": ", paste(missing_files, collapse = ", "))
      }

      annotated <- purrr::imap(
        replicate_paths,
        ~read_annotation(.x, condition_name, tools::file_path_sans_ext(basename(.x)))
      )

      outputs <- summarise_common_genes(annotated, condition_name)
      write_outputs(outputs, condition_name, output_dir)
      perform_go_enrichment(outputs$ids, outputs$background_ids, condition_name, output_dir)
    }
  )
}

if (identical(environment(), globalenv())) {
  main()
}
