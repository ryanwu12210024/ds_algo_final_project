# From the project root: Rscript --vanilla scripts/plot_mapping_ram.R
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else file.path(root, "chr1_10pct_grace120/metrics/timing_repetitions.csv")
out <- if (length(args) >= 2) args[2] else file.path(root, "writeup/figs")
trials <- read.csv(input)
k <- c(13, 15, 17, 19)
m <- c(20, 40, 80, 160, 320, 640)
k_runs <- sprintf("k%d_m40", k)
m_runs <- sprintf("k15_m%d", m)
expected <- unique(c(k_runs, m_runs))
stopifnot(setequal(trials$run_id, expected),
          all(table(trials$run_id, factor(trials$repetition, levels = 1:5)) == 1),
          nrow(trials) == length(expected) * 5,
          all(is.finite(trials$peak_ram_bytes) & trials$peak_ram_bytes > 0))
trials$gib <- trials$peak_ram_bytes / 2^30
ticks <- pretty(range(trials$gib), n = 5)
baseline <- median(trials$gib[trials$run_id == "k15_m40"])

# A block contains one completed trial per configuration. Swapping run and
# baseline in a block reverses the sign of that block's RSS difference.
blocks <- sort(unique(trials$repetition))
swaps <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(blocks))))
rss_by_block <- function(run) {
    rows <- trials[trials$run_id == run, ]
    rows$peak_ram_bytes[match(blocks, rows$repetition)]
}
reference_run <- "k15_m40"
reference_rss <- rss_by_block(reference_run)
comparisons <- do.call(rbind, lapply(setdiff(expected, reference_run), function(run) {
    difference <- rss_by_block(run) - reference_rss
    # Sum and mean give the same ordering. Compare sums in whole bytes
    # so that ties enter the exact two-sided tail without rounding.
    p <- mean(abs(swaps %*% difference) >= abs(sum(difference)))
    data.frame(run_id = run, baseline_run_id = reference_run,
               n_paired_blocks = length(blocks),
               mean_paired_difference_gib = mean(difference) / 2^30,
               p_value_two_sided = p)
}))
comparisons$p_holm <- p.adjust(comparisons$p_value_two_sided, method = "holm")
comparisons$significance <- cut(comparisons$p_holm,
    breaks = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), right = FALSE,
    labels = c("****", "***", "**", "*", "ns"))

panel <- function(runs, settings, xlabel, show_y) {
    x <- seq_along(runs)
    samples <- split(trials$gib, factor(trials$run_id, levels = runs))
    plot.new()
    plot.window(xlim = c(0.6, length(x) + 0.4), ylim = range(ticks))
    axis(1, at = x, labels = settings)
    axis(2, at = ticks, labels = show_y, las = 1)
    title(xlab = xlabel)
    if (show_y) title(ylab = "Peak mapper RSS (GiB)")
    # range = 0 extends the whiskers to the two observed extremes.
    boxplot(samples, at = x, add = TRUE, axes = FALSE, show.names = FALSE,
            range = 0, boxwex = 0.52, col = "#D3E4EA", border = "#24495A",
            medlwd = 2.3, whisklty = 1)
    changes <- 100 * (vapply(samples, median, numeric(1)) / baseline - 1)
    marks <- comparisons$significance[match(runs, comparisons$run_id)]
    labels <- ifelse(runs == reference_run, "0% (ref)", sprintf("%+.1f%% %s", changes, marks))
    text(x, vapply(samples, max, numeric(1)), labels, pos = 3, offset = 0.35, cex = 0.80)
}

draw <- function() {
    layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, 0.30))
    par(mar = c(3.0, 3.7, 2.0, 0.7), mgp = c(1.95, 0.55, 0), tcl = -0.25, las = 1)
    panel(k_runs, k, "k-mer length (k)", TRUE)
    panel(m_runs, m, "Minimum chaining score (m)", FALSE)
    par(mar = rep(0, 4))
    plot.new()
    text(0.5, 0.88, sprintf("Median peak RSS change from reference (k = 15, m = 40, %.2f GiB).", baseline), cex = 0.85)
    test_note <- "Two-sided paired permutation tests vs reference, Holm-adjusted across eight comparisons"
    if (length(unique(comparisons$p_holm)) == 1) {
        test_note <- paste0(test_note, sprintf(" (all p = %.3g)", comparisons$p_holm[1]))
    }
    text(0.5, 0.63, test_note, cex = 0.85)
    text(0.5, 0.38, "ns  p >= 0.05     *  p < 0.05     **  p < 0.01     ***  p < 0.001     ****  p < 0.0001", cex = 0.85)
    text(0.5, 0.13, "Five trials per setting    |    Box: Q1 to Q3    |    Center line: median    |    Whiskers: min to max", cex = 0.85)
}

dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(comparisons, file.path(dirname(input), "peak_mapping_ram_comparisons.csv"), row.names = FALSE)
pdf(file.path(out, "peak_mapping_ram.pdf"), width = 8.5, height = 3.7,
    pointsize = 11, useDingbats = FALSE)
draw()
invisible(dev.off())
png(file.path(out, "peak_mapping_ram.png"), width = 8.5, height = 3.7,
    units = "in", res = 300, pointsize = 11)
draw()
invisible(dev.off())
