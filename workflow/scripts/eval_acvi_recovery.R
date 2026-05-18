## acVI recovery: per-group JSD against the index, per-cell within-cell score
## as the orthogonality check. Emits an unadjusted (JSD / I_total) and an
## adjusted (JSD_norm / I_norm) variant of the 4-panel figure, plus a dedicated
## unadjusted-vs-adjusted scatter.
##
## Panels (per variant):
##   A   across-cell score vs acVI       (per group, colour=mean_meth_mean)
##   B   across-cell score vs mean_meth  (per group, faceted by acVI)
##   C   within-cell score vs acVI       (per cell, orthogonality)
##   D   within-cell score vs mean_meth  (per cell, faceted by acVI)

suppressPackageStartupMessages({
    library(optparse); library(ggplot2); library(dplyr); library(patchwork)
})
.this_dir <- local({ args <- commandArgs(trailingOnly = FALSE); fa <- grep("^--file=", args, value = TRUE); if (length(fa) > 0) dirname(sub("^--file=", "", fa[1])) else "." })
source(file.path(.this_dir, "plot_theme.R"))

shannon <- function(probs) { probs <- probs[probs > 0]; -sum(probs * log2(probs)) }
shannon_binary <- function(p) {
    out <- numeric(length(p)); safe <- !is.na(p) & p > 0 & p < 1
    out[safe] <- -p[safe] * log2(p[safe]) - (1 - p[safe]) * log2(1 - p[safe])
    out[!safe] <- NA_real_; out
}
nmi <- function(x, y) {
    tab <- table(x, y); n <- sum(tab); p_xy <- tab / n
    p_x <- rowSums(p_xy); p_y <- colSums(p_xy)
    h_x <- shannon(p_x); h_y <- shannon(p_y); h_xy <- shannon(as.vector(p_xy))
    mi <- h_x + h_y - h_xy
    if (h_x + h_y == 0) 0 else 2 * mi / (h_x + h_y)
}
recovery <- function(true_int, score) {
    keep <- is.finite(score) & is.finite(true_int)
    if (sum(keep) < 5) return(data.frame(NMI = NA, Spearman = NA, Kendall = NA))
    s <- score[keep]; t <- true_int[keep]
    bin <- as.integer(cut(s,
        breaks = unique(quantile(s, probs = seq(0, 1, length.out = 11), na.rm = TRUE)),
        include.lowest = TRUE))
    data.frame(NMI = nmi(t, bin),
               Spearman = cor(t, s, method = "spearman"),
               Kendall = cor(t, s, method = "kendall"))
}

options <- list(
    make_option(c("--cell_feature"), type = "character"),
    make_option(c("--feature"), type = "character"),
    make_option(c("--pair_counts"), type = "character"),
    make_option(c("--output_prefix"), type = "character")
)
opt <- parse_args(OptionParser(option_list = options))

cf <- read.table(gzfile(opt$cell_feature), header = TRUE, sep = "\t",
                 na.strings = "NA", stringsAsFactors = FALSE)
cf$acvi <- as.integer(sub("acvi([0-9]+)_.*", "\\1", cf$cell_id))
cf$target_p <- as.numeric(sub(".*_p([0-9.]+)_.*", "\\1", cf$cell_id))
cf <- cf[!is.na(cf$i_total) & !is.na(cf$acvi), ]
i_cols <- grep("^i_[0-9]+$", names(cf), value = TRUE)
k_max <- length(i_cols)
cf$h_marg <- shannon_binary(cf$mean_meth)
cf$i_norm <- cf$i_total / (k_max * cf$h_marg)

ft <- read.table(gzfile(opt$feature), header = TRUE, sep = "\t",
                 na.strings = "NA", stringsAsFactors = FALSE)
ft$acvi <- as.integer(sub("acvi([0-9]+)_.*", "\\1", ft$group))
ft$target_p <- as.numeric(sub(".*_p([0-9.]+)$", "\\1", ft$group))
ft <- ft[!is.na(ft$acvi), ]
ft$jsd_norm <- ft$jsd / (2 * shannon_binary(ft$mean_meth_mean))
ft$jsd_norm[!is.finite(ft$jsd_norm)] <- NA

eval_score <- function(score_name, true_int, score, scope_label) {
    cbind(scope = scope_label, score = score_name, recovery(true_int, score))
}
metrics <- rbind(
    eval_score("JSD",      ft$acvi, ft$jsd,      "overall (per group)"),
    eval_score("JSD_norm", ft$acvi, ft$jsd_norm, "overall (per group)"),
    eval_score("I_total",  cf$acvi, cf$i_total,  "overall (per cell)"),
    eval_score("I_norm",   cf$acvi, cf$i_norm,   "overall (per cell)")
)
rownames(metrics) <- NULL

annot <- paste(sprintf("%-10s %s: NMI=%.2f  Spearman=%.2f",
                       metrics$score, metrics$scope, metrics$NMI, metrics$Spearman),
               collapse = "\n")

x_meth <- scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25))
meth_grad <- scale_colour_viridis_c(option = "inferno", limits = c(0, 1))

## Four-panel figure for a chosen across-cell and within-cell score column.
make_figure <- function(across_col, across_lab, within_col, within_lab) {
    ftd <- ft[is.finite(ft[[across_col]]), ]
    cfd <- cf[is.finite(cf[[within_col]]), ]
    pA <- ggplot(ftd, aes(x = factor(acvi), y = .data[[across_col]])) +
        geom_jitter(aes(colour = mean_meth_mean), width = 0.15, alpha = 0.7, size = 1) +
        meth_grad +
        stat_summary(fun = mean, geom = "line", aes(group = 1), colour = "black", linewidth = 0.4) +
        stat_summary(fun = mean, geom = "point", size = 1.5, colour = "black") +
        scale_y_sqrt() +
        labs(x = "acVI", y = paste0(across_lab, " (sqrt)"),
             colour = "group mean methylation",
             title = paste0("A. ", across_lab, " per group vs acVI")) +
        theme_ng() + theme(aspect.ratio = NULL)
    pB <- ggplot(ftd, aes(x = mean_meth_mean, y = .data[[across_col]])) +
        geom_point(size = 1, alpha = 0.6, colour = "grey40") +
        geom_smooth(method = "loess", se = FALSE, colour = "darkred", linewidth = 0.5, span = 0.8) +
        facet_wrap(~ acvi, ncol = 5, labeller = label_both) +
        x_meth +
        labs(x = "group mean methylation", y = across_lab,
             title = paste0("B. ", across_lab,
                            " per group vs methylation, faceted by acVI")) +
        theme_ng() + theme(aspect.ratio = NULL)
    pC <- ggplot(cfd, aes(x = factor(acvi), y = .data[[within_col]])) +
        geom_jitter(aes(colour = target_p), width = 0.25, alpha = 0.4, size = 0.4) +
        meth_grad +
        stat_summary(fun = mean, geom = "line", aes(group = 1), colour = "black", linewidth = 0.4) +
        stat_summary(fun = mean, geom = "point", size = 1.5, colour = "black") +
        labs(x = "acVI", y = within_lab, colour = "target p",
             title = paste0("C. ", within_lab, " per cell vs acVI (orthogonality)")) +
        theme_ng() + theme(aspect.ratio = NULL)
    pD <- ggplot(cfd, aes(x = mean_meth, y = .data[[within_col]])) +
        geom_point(alpha = 0.35, size = 0.4, colour = "grey40") +
        geom_smooth(method = "loess", se = FALSE, colour = "darkred", linewidth = 0.5, span = 0.6) +
        facet_wrap(~ acvi, ncol = 5, labeller = label_both) +
        x_meth +
        labs(x = "mean methylation", y = within_lab,
             title = paste0("D. ", within_lab,
                            " per cell vs methylation, faceted by acVI")) +
        theme_ng() + theme(aspect.ratio = NULL)
    pA / pB / pC / pD +
        plot_annotation(subtitle = annot,
                        theme = theme(plot.subtitle = element_text(size = 6)))
}

save_eval(make_figure("jsd", "JSD", "i_total", "I_total"), metrics,
          paste0(opt$output_prefix, "_unadjusted"), width_mm = 220, height_mm = 280)
save_eval(make_figure("jsd_norm", "JSD_norm", "i_norm", "I_norm"), metrics,
          paste0(opt$output_prefix, "_adjusted"), width_mm = 220, height_mm = 280)

## Dedicated unadjusted-vs-adjusted scatter: per-group JSD against JSD_norm,
## coloured by the true acVI.
scatter_df <- ft[is.finite(ft$jsd) & is.finite(ft$jsd_norm), ]
p_scatter <- ggplot(scatter_df, aes(x = jsd, y = jsd_norm, colour = acvi)) +
    geom_point(alpha = 0.6, size = 1) +
    scale_colour_viridis_c(option = "viridis") +
    labs(x = "JSD (unadjusted)", y = expression(JSD[norm] ~ "(adjusted)"),
         colour = "acVI",
         title = "JSD vs JSD_norm per group, coloured by true acVI") +
    theme_ng() + theme(aspect.ratio = 1)
save_eval(p_scatter, scatter_df, paste0(opt$output_prefix, "_scatter"),
          width_mm = 90, height_mm = 90)
message("[eval_acvi_recovery] done")
