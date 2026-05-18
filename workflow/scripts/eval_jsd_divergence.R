## JSD scales monotonically with how different the two mixture components are.
## Emits an unadjusted (jsd) and an adjusted (jsd_norm) variant for the tabset.

suppressPackageStartupMessages({
    library(optparse); library(ggplot2); library(dplyr)
})
.this_dir <- local({ args <- commandArgs(trailingOnly = FALSE); fa <- grep("^--file=", args, value = TRUE); if (length(fa) > 0) dirname(sub("^--file=", "", fa[1])) else "." })
source(file.path(.this_dir, "plot_theme.R"))

opt <- parse_args(OptionParser(option_list = list(
    make_option("--feature", type = "character"),
    make_option("--output_prefix", type = "character")
)))

shannon_binary <- function(p) {
    out <- numeric(length(p)); safe <- !is.na(p) & p > 0 & p < 1
    out[safe] <- -p[safe] * log2(p[safe]) - (1 - p[safe]) * log2(1 - p[safe])
    out[!safe] <- NA_real_; out
}

df <- read.table(gzfile(opt$feature), header = TRUE, sep = "\t",
                 na.strings = "NA", stringsAsFactors = FALSE)
df$delta <- as.numeric(sub("d", "", df$group))
df$jsd_norm <- df$jsd / (2 * shannon_binary(df$mean_meth_mean))
df$jsd_norm[!is.finite(df$jsd_norm)] <- NA

divergence_plot <- function(score_col, ylab) {
    ggplot(df, aes(x = delta, y = .data[[score_col]])) +
        geom_point(size = 1) +
        geom_line() +
        labs(x = expression(Delta ~ "(component separation)"), y = ylab) +
        theme_ng()
}

save_eval(divergence_plot("jsd", "JSD (bits)"), df,
          paste0(opt$output_prefix, "_unadjusted"), width_mm = 70, height_mm = 70)
save_eval(divergence_plot("jsd_norm", expression(JSD[norm])), df,
          paste0(opt$output_prefix, "_adjusted"), width_mm = 70, height_mm = 70)
message(sprintf("[eval_jsd_divergence] wrote %s_{unadjusted,adjusted}.{pdf,svg,csv}",
                opt$output_prefix))
