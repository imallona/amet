## Evaluation: the within-cell score should be flat against marginal p when
## there is no comethylation and positive when there is. Emits an unadjusted
## (i_total) and an adjusted (i_norm) variant for the report tabset.

suppressPackageStartupMessages({
    library(optparse)
    library(ggplot2)
    library(dplyr)
})

.this_dir <- local({ args <- commandArgs(trailingOnly = FALSE); fa <- grep("^--file=", args, value = TRUE); if (length(fa) > 0) dirname(sub("^--file=", "", fa[1])) else "." })
source(file.path(.this_dir, "plot_theme.R"))

opt <- parse_args(OptionParser(option_list = list(
    make_option("--cell_feature", type = "character",
                help = "Path to amet's cell_feature.tsv.gz"),
    make_option("--output_prefix", type = "character",
                help = "writes <prefix>_unadjusted.* and <prefix>_adjusted.*")
)))

df <- read.table(gzfile(opt$cell_feature), header = TRUE, sep = "\t",
                 na.strings = "NA", stringsAsFactors = FALSE)

## cell_id encodes the ground-truth label, e.g. "iid_p0.3_seed5"; strip the
## seed suffix for the condition label.
df$condition <- sub("_seed[0-9]+$", "", df$cell_id)
df$structure <- ifelse(grepl("^iid_", df$condition), "iid", "structured")

shannon_binary <- function(p) {
    out <- numeric(length(p)); safe <- !is.na(p) & p > 0 & p < 1
    out[safe] <- -p[safe] * log2(p[safe]) - (1 - p[safe]) * log2(1 - p[safe])
    out[!safe] <- NA_real_; out
}
i_cols <- grep("^i_[0-9]+$", names(df), value = TRUE); k_max <- length(i_cols)
df$i_norm <- df$i_total / (k_max * shannon_binary(df$mean_meth))

agg <- df %>%
    filter(is.finite(i_total), is.finite(i_norm)) %>%
    group_by(condition, structure) %>%
    summarise(
        mean_meth = mean(mean_meth, na.rm = TRUE),
        i_total_mean = mean(i_total), i_total_sd = sd(i_total),
        i_norm_mean = mean(i_norm), i_norm_sd = sd(i_norm),
        n_cells = dplyr::n(),
        .groups = "drop"
    )

decoupling_plot <- function(mean_col, sd_col, ylab) {
    ggplot(agg, aes(x = mean_meth, y = .data[[mean_col]], colour = structure)) +
        geom_point(size = 1) +
        geom_errorbar(aes(ymin = .data[[mean_col]] - .data[[sd_col]],
                          ymax = .data[[mean_col]] + .data[[sd_col]]),
                      width = 0) +
        scale_colour_manual(values = c(iid = "grey40", structured = "firebrick")) +
        labs(x = "mean methylation", y = ylab, colour = NULL) +
        theme_ng()
}

save_eval(decoupling_plot("i_total_mean", "i_total_sd", expression(I[total])),
          agg, paste0(opt$output_prefix, "_unadjusted"),
          width_mm = 70, height_mm = 70)
save_eval(decoupling_plot("i_norm_mean", "i_norm_sd", expression(I[norm])),
          agg, paste0(opt$output_prefix, "_adjusted"),
          width_mm = 70, height_mm = 70)
message(sprintf("[eval_p_decoupling] wrote %s_{unadjusted,adjusted}.{pdf,svg,csv}",
                opt$output_prefix))
