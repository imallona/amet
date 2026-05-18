## JSD should be ~0 at K=1 (homogeneous) and increase with K. Emits an
## unadjusted (jsd) and an adjusted (jsd_norm) variant for the report tabset.

suppressPackageStartupMessages({
    library(optparse); library(ggplot2); library(dplyr); library(patchwork)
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
df$K <- as.integer(sub("K", "", df$group))
df$jsd_norm <- df$jsd / (2 * shannon_binary(df$mean_meth_mean))
df$jsd_norm[!is.finite(df$jsd_norm)] <- NA

mixture_plot <- function(score_col, ylab) {
    p1 <- ggplot(df, aes(x = K, y = .data[[score_col]])) +
        geom_point(size = 1) + geom_line() +
        scale_x_log10(breaks = unique(df$K)) +
        labs(x = "K (number of mixture components)", y = ylab) +
        theme_ng()
    p2 <- ggplot(df, aes(x = mean_meth_mean, y = .data[[score_col]], colour = K)) +
        geom_point(size = 1.4) +
        scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
        scale_colour_gradient(low = "navy", high = "darkred", trans = "log10",
                              breaks = unique(df$K)) +
        labs(x = "group mean methylation", y = ylab, colour = "K") +
        theme_ng()
    p1 + p2
}

save_eval(mixture_plot("jsd", "JSD (bits)"), df,
          paste0(opt$output_prefix, "_unadjusted"), width_mm = 120, height_mm = 60)
save_eval(mixture_plot("jsd_norm", expression(JSD[norm])), df,
          paste0(opt$output_prefix, "_adjusted"), width_mm = 120, height_mm = 60)
message(sprintf("[eval_jsd_mixture_k] wrote %s_{unadjusted,adjusted}.{pdf,svg,csv}",
                opt$output_prefix))
