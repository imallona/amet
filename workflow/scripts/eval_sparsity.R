## Within-cell score robustness as coverage drops, across the full methylation
## range. Emits an unadjusted (i_total) and an adjusted (i_norm) variant for
## the report tabset.

suppressPackageStartupMessages({
    library(optparse); library(ggplot2); library(dplyr)
})
.this_dir <- local({ args <- commandArgs(trailingOnly = FALSE); fa <- grep("^--file=", args, value = TRUE); if (length(fa) > 0) dirname(sub("^--file=", "", fa[1])) else "." })
source(file.path(.this_dir, "plot_theme.R"))

opt <- parse_args(OptionParser(option_list = list(
    make_option("--cell_feature", type = "character"),
    make_option("--output_prefix", type = "character")
)))

shannon_binary <- function(p) {
    out <- numeric(length(p)); safe <- !is.na(p) & p > 0 & p < 1
    out[safe] <- -p[safe] * log2(p[safe]) - (1 - p[safe]) * log2(1 - p[safe])
    out[!safe] <- NA_real_; out
}
df <- read.table(gzfile(opt$cell_feature), header = TRUE, sep = "\t",
                 na.strings = "NA", stringsAsFactors = FALSE)
df$n_fragments <- as.integer(sub("nf([0-9]+)_p.*", "\\1", df$cell_id))
df$target_p <- as.numeric(sub(".*_p([0-9.]+)_seed.*", "\\1", df$cell_id))
i_cols <- grep("^i_[0-9]+$", names(df), value = TRUE); k_max <- length(i_cols)
df$i_norm <- df$i_total / (k_max * shannon_binary(df$mean_meth))

agg <- df %>%
    filter(is.finite(i_total), is.finite(i_norm)) %>%
    group_by(n_fragments, target_p) %>%
    summarise(n_covered_mean = mean(n_covered),
              i_total_mean = mean(i_total), i_total_sd = sd(i_total),
              i_norm_mean = mean(i_norm), i_norm_sd = sd(i_norm),
              n = dplyr::n(), .groups = "drop")

sparsity_plot <- function(mean_col, sd_col, ylab) {
    ggplot(agg, aes(x = n_covered_mean, y = .data[[mean_col]],
                    colour = target_p, group = factor(target_p))) +
        geom_errorbar(aes(ymin = .data[[mean_col]] - .data[[sd_col]],
                          ymax = .data[[mean_col]] + .data[[sd_col]]),
                      width = 0, alpha = 0.6) +
        geom_line(linewidth = 0.4) +
        geom_point(size = 1.4) +
        scale_colour_viridis_c(option = "inferno", limits = c(0, 1)) +
        scale_x_log10() +
        labs(x = "mean covered CpGs (log)", y = ylab, colour = "target p") +
        theme_ng() + theme(aspect.ratio = NULL)
}

save_eval(sparsity_plot("i_total_mean", "i_total_sd", expression(I[total])),
          agg, paste0(opt$output_prefix, "_unadjusted"),
          width_mm = 100, height_mm = 75)
save_eval(sparsity_plot("i_norm_mean", "i_norm_sd", expression(I[norm])),
          agg, paste0(opt$output_prefix, "_adjusted"),
          width_mm = 100, height_mm = 75)
message(sprintf("[eval_sparsity] wrote %s_{unadjusted,adjusted}.{pdf,svg,csv}",
                opt$output_prefix))
