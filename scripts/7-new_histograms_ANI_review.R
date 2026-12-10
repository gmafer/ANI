library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1 || !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", args[1])) {
  stop("Usage: Rscript scripts/7-new_histograms_ANI_review.R PROJECT")
}
run_name <- args[1]
base_dir <- "data/clean/reduced_blast_1to1s"
cut_labels <- c("150", "250", "500", "1K")
mer_levels <- paste0(cut_labels, "mer")
output_root <- paste0("blast_distributions_combined_jpg_", run_name)
table_output <- paste0("histogram_data_", run_name, ".tsv")
status_output <- paste0("histogram_comparison_status_", run_name, ".tsv")
if (!dir.exists(base_dir)) stop("Missing BLAST directory: ", base_dir)
list_files <- sort(list.files("lists", pattern = "_lists\\.txt$", full.names = TRUE))
if (!length(list_files)) stop("No comparison lists found.")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

read_samples <- function(path) {
  ids <- trimws(readLines(path, warn = FALSE))
  ids <- ids[nzchar(ids) & !startsWith(ids, "#")]
  if (length(ids) < 2 || anyDuplicated(ids) ||
      any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", ids)) ||
      any(grepl("_to_", ids, fixed = TRUE))) {
    stop("Invalid list (need >=2 unique IDs; _to_ reserved): ", path)
  }
  ids
}

# Aggregate each comparison into right-closed, 1%-wide bins.
read_bins <- function(path) {
  empty <- tibble(bin = integer(), hits = integer())
  if (!file.exists(path)) return(list(bins = empty, status = "Missing BLAST file"))
  if (is.na(file.size(path))) return(list(bins = empty, status = "Unreadable BLAST file"))
  if (file.size(path) == 0) return(list(bins = empty, status = "No retained hits"))
  dat <- tryCatch(
    read_table(path, col_names = c("qseqid", "length", "pident", "sseqid"),
               col_types = "cddc", progress = FALSE),
    error = function(e) NULL
  )
  if (is.null(dat) || nrow(problems(dat)) > 0 ||
      any(!is.finite(dat$pident) | dat$pident < 0 | dat$pident > 100 |
          !is.finite(dat$length) | dat$length <= 0)) {
    return(list(bins = empty, status = "Malformed BLAST file"))
  }
  if (!nrow(dat)) return(list(bins = empty, status = "No retained hits"))
  list(bins = count(dat, bin = as.integer(ceiling(pident)), name = "hits"), status = "OK")
}

histogram_rows <- list()
status_rows <- list()
saved <- character()
for (list_file in list_files) {
  group_name <- sub("_lists\\.txt$", "", basename(list_file))
  ids <- read_samples(list_file)
  pairs <- map_dfr(combn(ids, 2, simplify = FALSE), function(p) {
    tibble(query = c(p[1], p[2]), target = c(p[2], p[1]))
  }) %>% mutate(comparison = paste(query, "->", target))
  pair_levels <- pairs$comparison
  group_bins <- list()
  group_status <- list()
  message("Processing ", group_name, ": ", length(ids), " samples; ", nrow(pairs), " comparisons per mer")
  for (cut_label in cut_labels) {
    mer <- paste0(cut_label, "mer")
    kmer_size <- if (cut_label == "1K") 1000 else as.numeric(cut_label)
    cut_bins <- list()
    cut_status <- list()
    for (i in seq_len(nrow(pairs))) {
      path <- file.path(base_dir, mer, group_name,
                        paste0("blast_f_sc_", pairs$query[i], "_to_", pairs$target[i]))
      res <- read_bins(path)
      label <- res$status
      if (label == "OK" && !any(res$bins$bin >= 71)) label <- "No hits above 70%"
      cut_bins[[i]] <- res$bins %>% mutate(mer = mer, comparison = pairs$comparison[i])
      cut_status[[i]] <- tibble(
        source_group = group_name, mer = mer,
        query = pairs$query[i], target = pairs$target[i],
        comparison = pairs$comparison[i], status = label,
        total_hits = if (res$status %in% c("OK", "No retained hits")) sum(res$bins$hits) else NA_real_
      )
    }
    bins <- bind_rows(cut_bins)
    current_status <- bind_rows(cut_status)
    group_bins[[length(group_bins) + 1L]] <- bins
    group_status[[length(group_status) + 1L]] <- current_status
    # Retain original pooled, nominal fragment-Mb estimates and column names.
    # Missing/malformed comparisons make a complete-group estimate unknown.
    incomplete <- any(is.na(current_status$total_hits))
    h <- function(x) if (incomplete) NA_real_ else sum(bins$hits[bins$bin == x])
    h100 <- h(100); h99 <- h(99); h98 <- h(98); h97 <- h(97)
    histogram_rows[[length(histogram_rows) + 1L]] <- tibble(
      tax_group = str_remove(group_name, "^.*_"), source_group = group_name,
      "k-mer" = kmer_size,
      "hits-100" = h100, "hits-99" = h99, "hits-98" = h98, "hits-97" = h97,
      "Mb-100" = kmer_size * h100 / 1e6, "Mb-99" = kmer_size * h99 / 1e6,
      "Mb-98" = kmer_size * h98 / 1e6, "Mb-97" = kmer_size * h97 / 1e6,
      "Size 100-97" = kmer_size * (h100 + h99 + h98 + h97) / 1e6
    )
  }
  status <- bind_rows(group_status)
  status_rows[[length(status_rows) + 1L]] <- status
  panel_data <- bind_rows(group_bins) %>% filter(bin >= 71, bin <= 100) %>%
    mutate(mer = factor(mer, levels = mer_levels), comparison = factor(comparison, levels = pair_levels))
  panel_labels <- status %>%
    mutate(mer = factor(mer, levels = mer_levels), comparison = factor(comparison, levels = pair_levels))
  plot <- ggplot(panel_data, aes(x = bin - 0.5, y = hits)) +
    geom_col(width = 1, fill = "#595959") +
    geom_blank(data = panel_labels, aes(x = 85, y = 0), inherit.aes = FALSE) +
    geom_text(data = filter(panel_labels, status != "OK"),
              aes(x = 85, y = 0, label = status), inherit.aes = FALSE,
              vjust = -0.5, size = 2.8) +
    facet_grid(mer ~ comparison, scales = "free_y", drop = FALSE, switch = "y") +
    scale_x_continuous(breaks = c(70, 80, 90, 100)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.10), add = c(0, 1))) +
    coord_cartesian(xlim = c(70, 100)) +
    labs(title = group_name, subtitle = paste(length(ids), "individuals | query -> target"),
         x = "Similarity (%)", y = "Number of query fragments") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
          plot.subtitle = element_text(hjust = 0.5), strip.placement = "outside",
          strip.text.x = element_text(size = 9, face = "bold"),
          strip.text.y.left = element_text(angle = 0, face = "bold"),
          panel.spacing = grid::unit(0.7, "lines"), panel.grid.minor = element_blank())
  width <- max(10, 3.5 * nrow(pairs) + 1.5)
  height <- 12
  dpi <- min(300, floor(30000 / max(width, height)))
  if (dpi < 72) warning("Very wide group; JPG readability may suffer: ", group_name)
  if (dpi < 1) stop("Group too large for a single JPG: ", group_name)
  output_file <- file.path(output_root, paste0(group_name, ".jpg"))
  ggsave(output_file, plot, width = width, height = height, dpi = dpi, limitsize = FALSE)
  saved <- c(saved, output_file)
  message("Saved: ", output_file)
}
write_tsv(bind_rows(histogram_rows) %>% arrange(tax_group, source_group, .data[["k-mer"]]), table_output)
all_status <- bind_rows(status_rows)
write_tsv(all_status, status_output)
unlink(setdiff(list.files(output_root, pattern = "\\.jpg$", full.names = TRUE), saved))
message("Saved ", length(saved), " combined JPGs.")
if (any(is.na(all_status$total_hits))) warning("Missing or malformed BLAST comparisons; see ", status_output)
