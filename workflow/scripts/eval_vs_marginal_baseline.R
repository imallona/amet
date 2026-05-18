## Headline contrast: the within-cell score vs the marginal-only Shannon
## baseline H(p_obs). Emits an unadjusted (i_total) and an adjusted (i_norm)
## variant for the report tabset; each overlays the chosen score against H(p).

suppressPackageStartupMessages({
    library(optparse); library(ggplot2); library(dplyr)
})
.this_dir <- local({ args <- commandArgs(trailingOnly = FALSE); fa <- grep("^--file=", args, value = TRUE); if (length(fa) > 0) dirname(sub("^--file=", "", fa[1])) else "." })
source(file.path(.this_dir, "plot_theme.R"))

shannon_h <- function(p) {
    out <- numeric(length(p))
    safe <- !is.na(p) & p > 0 & p < 1
    out[safe] <- -p[safe] * log2(p[safe]) - (1 - p[safe]) * log2(1 - p[safe])
    out
}

opt <- parse_args(OptionParser(option_list = list(
    make_option("--cell_feature", type = "character"),
    make_option("--output_prefix", type = "character")
)))

df <- read.table(gzfile(opt$cell_feature), header = TRUE, sep = "\t",
                 na.strings = "NA", stringsAsFactors = FALSE)
df$shannon_marginal <- shannon_h(df$mean_meth)
i_cols <- grep("^i_[0-9]+$", names(df), value = TRUE); k_max <- length(i_cols)
df$i_norm <- df$i_total / (k_max * shannon_h(df$mean_meth))
df <- df %>% filter(is.finite(i_total), is.finite(i_norm))
df$structure <- ifelse(grepl("^iid_", df$cell_id), "iid", "structured")

agg <- df %>%
    mutate(p_bin = round(mean_meth, 1)) %>%
    group_by(p_bin, structure) %>%
    summarise(mean_meth = mean(mean_meth),
              i_total = mean(i_total),
              i_norm = mean(i_norm),
              `H(p)` = mean(shannon_marginal),
              .groups = "drop")

## Overlay the chosen within-cell score (solid) against H(p) (dashed).
marginal_plot <- function(score_col, score_label) {
    long <- data.frame(
        mean_meth = rep(agg$mean_meth, 2),
        structure = rep(agg$structure, 2),
        score = factor(rep(c(score_label, "H(p)"), each = nrow(agg)),
                       levels = c(score_label, "H(p)")),
        value = c(agg[[score_col]], agg[["H(p)"]])
    )
    ggplot(long, aes(x = mean_meth, y = value, colour = structure,
                     linetype = score, shape = score)) +
        geom_line(linewidth = 0.4) +
        geom_point(size = 1.5) +
        scale_colour_manual(values = c(iid = "grey40", structured = "firebrick")) +
        scale_linetype_manual(values = setNames(c("solid", "dashed"),
                                                c(score_label, "H(p)"))) +
        scale_shape_manual(values = setNames(c(16, 1), c(score_label, "H(p)"))) +
        scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
        labs(x = "mean methylation", y = score_label,
             colour = "structure", linetype = "series", shape = "series",
             title = paste0("amet ", score_label,
                            " (solid) vs marginal-only Shannon H(p) (dashed)")) +
        theme_ng() + theme(aspect.ratio = NULL)
}

save_eval(marginal_plot("i_total", "I_total"), agg,
          paste0(opt$output_prefix, "_unadjusted"), width_mm = 110, height_mm = 80)
save_eval(marginal_plot("i_norm", "I_norm"), agg,
          paste0(opt$output_prefix, "_adjusted"), width_mm = 110, height_mm = 80)
message(sprintf("[eval_vs_marginal_baseline] wrote %s_{unadjusted,adjusted}.{pdf,svg,csv}",
                opt$output_prefix))
