library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop(
    "ERROR: provide one name for this run.\n",
    "Example: Rscript scripts/7-new_histograms_ANI_review.R review99"
  )
}

run_name <- args[1]
base_dir <- "data/clean/reduced_blast_1to1s"
cut_labels <- c("150", "250", "500", "1K")
output_root <- paste0("blast_distributions_jpg_", run_name)
table_output <- paste0("histogram_data_", run_name, ".tsv")

if (!dir.exists(base_dir)) {
  stop("Input directory does not exist: ", base_dir)
}

dir.create(output_root, showWarnings = FALSE, recursive = TRUE)

extract_sample_id <- function(sample_name) {
  sample_id <- str_extract(
    sample_name,
    regex(
      "ICM\\d+|tax\\d+|P\\d+[_-][A-Za-z0-9]+",
      ignore_case = TRUE
    )
  )

  sample_id <- if_else(is.na(sample_id), sample_name, sample_id)

  sample_id %>%
    str_to_upper() %>%
    str_replace_all("-", "_")
}

read_blast_file <- function(file) {
  file_name <- basename(file)

  if (is.na(file.size(file)) || file.size(file) == 0) {
    message("    Skipping empty file: ", file_name)
    return(NULL)
  }

  comparison_name <- file_name %>%
    str_remove("^blast_f_sc_") %>%
    str_remove(regex("\\.(txt|tsv|csv|blast|out)$", ignore_case = TRUE))

  samples <- str_split_fixed(comparison_name, fixed("_to_"), n = 2)
  sample_x <- samples[1, 1]
  sample_y <- samples[1, 2]

  if (sample_x == "" || sample_y == "") {
    warning("Could not identify samples from: ", file_name)
    return(NULL)
  }

  blast_table <- tryCatch(
    read_table(
      file,
      col_names = FALSE,
      show_col_types = FALSE,
      progress = FALSE
    ),
    error = function(error) {
      warning(
        "Could not read file: ", file,
        "\nReason: ", conditionMessage(error)
      )
      NULL
    }
  )

  if (is.null(blast_table) || nrow(blast_table) == 0) {
    return(NULL)
  }

  if (ncol(blast_table) < 3) {
    warning("File has fewer than three columns: ", file_name)
    return(NULL)
  }

  blast_table %>%
    mutate(
      X3 = suppressWarnings(as.numeric(X3)),
      sample_x = sample_x,
      sample_y = sample_y,
      source_file = file_name
    ) %>%
    filter(!is.na(X3))
}

blank_plot <- function(title, label) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = label, size = 6) +
    labs(title = title) +
    xlim(-1, 1) +
    ylim(-1, 1) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 16))
}

summarise_histogram_bins <- function(plot_data, group_name, cut_label) {
  kmer_size <- if (cut_label == "1K") 1000 else as.numeric(cut_label)

  hits_100 <- sum(plot_data$X3 > 99 & plot_data$X3 <= 100, na.rm = TRUE)
  hits_99 <- sum(plot_data$X3 > 98 & plot_data$X3 <= 99, na.rm = TRUE)
  hits_98 <- sum(plot_data$X3 > 97 & plot_data$X3 <= 98, na.rm = TRUE)
  hits_97 <- sum(plot_data$X3 > 96 & plot_data$X3 <= 97, na.rm = TRUE)

  tibble(
    tax_group = str_remove(group_name, "^.*_"),
    source_group = group_name,
    `k-mer` = kmer_size,
    `hits-100` = hits_100,
    `hits-99` = hits_99,
    `hits-98` = hits_98,
    `hits-97` = hits_97,
    `Mb-100` = kmer_size * hits_100 / 1000000,
    `Mb-99` = kmer_size * hits_99 / 1000000,
    `Mb-98` = kmer_size * hits_98 / 1000000,
    `Mb-97` = kmer_size * hits_97 / 1000000,
    `Size 100-97` = kmer_size *
      (hits_100 + hits_99 + hits_98 + hits_97) / 1000000
  )
}

plots_saved <- 0
folders_skipped <- 0
histogram_rows <- list()

for (cut_label in cut_labels) {
  cut_name <- paste0(cut_label, "mer")
  cut_dir <- file.path(base_dir, cut_name)

  if (!dir.exists(cut_dir)) {
    warning("Cut directory does not exist; skipping: ", cut_dir)
    next
  }

  cut_output_dir <- file.path(output_root, cut_name)
  dir.create(cut_output_dir, showWarnings = FALSE, recursive = TRUE)

  group_dirs <- list.dirs(
    cut_dir,
    recursive = FALSE,
    full.names = TRUE
  )

  if (length(group_dirs) == 0) {
    warning("No taxonomic group directories found in: ", cut_dir)
    next
  }

  group_dirs <- sort(group_dirs)
  message("")
  message("Processing cut: ", cut_name)

  for (group_dir in group_dirs) {
    group_name <- basename(group_dir)
    plot_title <- paste(cut_name, group_name, sep = " - ")

    message("  Processing group: ", group_name)

    plot_data <- tibble(X3 = numeric())

    files <- list.files(
      group_dir,
      pattern = "^blast_f_sc_",
      full.names = TRUE,
      recursive = FALSE
    )

    files <- files[!dir.exists(files)]

    if (length(files) == 0) {
      message("    No BLAST files found; saving blank plot.")
      plot <- blank_plot(plot_title, "No BLAST comparisons available")
      panel_count <- 1
      folders_skipped <- folders_skipped + 1
    } else {
      blast_all <- map_dfr(files, read_blast_file)

      if (nrow(blast_all) == 0) {
        message("    No valid BLAST rows; saving blank plot.")
        plot <- blank_plot(plot_title, "No valid BLAST comparisons available")
        panel_count <- 1
      } else {
        blast_all <- blast_all %>%
          mutate(
            sample_x_id = extract_sample_id(sample_x),
            sample_y_id = extract_sample_id(sample_y),
            comparison = paste(sample_x, "→", sample_y)
          )

        comparison_summary <- blast_all %>%
          count(
            sample_x,
            sample_y,
            sample_x_id,
            sample_y_id,
            name = "blast_hits"
          )

        print(comparison_summary)

        plot_data <- blast_all %>%
          filter(sample_x_id != sample_y_id)

        if (nrow(plot_data) == 0) {
          message("    No non-self comparisons; saving blank plot.")
          plot <- blank_plot(plot_title, "No non-self comparisons available")
          panel_count <- 1
        } else {
          panel_count <- n_distinct(plot_data$comparison)

          plot <- ggplot(plot_data, aes(x = X3)) +
            geom_histogram(
              binwidth = 1,
              boundary = 100,
              closed = "right"
            ) +
            facet_wrap(
              vars(comparison),
              scales = "free_y",
              ncol = 2
            ) +
            coord_cartesian(xlim = c(70, 100)) +
            labs(
              title = plot_title,
              x = "Similarity (%)",
              y = "Number of query fragments"
            ) +
            theme_minimal() +
            theme(
              plot.title = element_text(hjust = 0.5, size = 16),
              strip.text = element_text(size = 8),
              axis.text.x = element_text(angle = 45, hjust = 1)
            )
        }
      }
    }

    histogram_rows[[length(histogram_rows) + 1]] <- summarise_histogram_bins(
      plot_data,
      group_name,
      cut_label
    )

    output_file <- file.path(cut_output_dir, paste0(group_name, ".jpg"))
    plot_height <- max(7, 5 * ceiling(panel_count / 2))

    ggsave(
      filename = output_file,
      plot = plot,
      width = 14,
      height = plot_height,
      dpi = 600,
      limitsize = FALSE
    )

    message("    Saved: ", output_file)
    plots_saved <- plots_saved + 1
  }
}

histogram_table <- bind_rows(histogram_rows) %>%
  arrange(tax_group, `k-mer`)

write_tsv(histogram_table, table_output)

message("")
message("Done!")
message("Plots saved: ", plots_saved)
message("Folders without BLAST files: ", folders_skipped)
message("JPG directory: ", output_root)
message("Histogram data table: ", table_output)
