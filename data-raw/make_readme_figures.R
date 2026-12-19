# Draws the three figures of README.md. Run from the package root, after
# data-raw/process_ecdc.R and data-raw/process_coguk.R have built
# data-raw/ecdc_surveillance.rds and data-raw/coguk_surveillance.rds.
# Needs ggplot2, ragg, scales and systemfonts. The numbers that README.md
# quotes are printed on the way.
devtools::load_all(quiet = TRUE)
library(ggplot2)

fig_dir <- "man/figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Okabe-Ito colour-blind-safe palette, applied by position: the
# design-weighted estimate blue (5), the naive count vermilion (6)
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#000000")
est_cols <- okabe_ito[c(5, 6)]
method_levels <- c("Design-weighted (Hajek)", "Naive count")

pub_family <- function() {
  families <- systemfonts::system_fonts()$family
  for (f in c("Helvetica", "Arial")) if (f %in% families) return(f)
  "sans"
}
# Every text element at 7 pt or more at the printed size
theme_pub <- function(base = 7) {
  theme_minimal(base_size = base, base_family = pub_family()) +
    theme(text = element_text(colour = "black"),
          axis.text = element_text(size = base, colour = "grey15"),
          axis.title = element_text(size = base + 0.5),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
          axis.line = element_line(linewidth = 0.35, colour = "grey30"),
          axis.ticks = element_line(linewidth = 0.3, colour = "grey30"),
          legend.text = element_text(size = base),
          legend.title = element_text(size = base),
          legend.key.size = unit(3, "mm"))
}
save_png <- function(plot, name, width, height, dpi = 300) {
  ggsave(file.path(fig_dir, name), plot, width = width, height = height,
         units = "mm", dpi = dpi, bg = "white", device = ragg::agg_png)
  cat("saved", name, "\n")
}
pp <- function(x) sprintf("%.1f", 100 * x)
week_label <- function(x) sub("^\\d{4}-", "", x)

# ============================================================
# A simulation with known prevalence: fig6_benchmark.png
# (the simulation of data-raw/regenerate_all_figures.R, unchanged)
# ============================================================
cat("Running benchmark simulation...\n")
set.seed(2024)
n_sim <- 50
gini_levels <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)

br <- purrr::map_dfr(gini_levels, function(g) {
  purrr::map_dfr(seq_len(n_sim), function(i) {
    rates <- stats::rbeta(5, 1, max(0.5,(1-g)/g))
    rates <- sort(pmax(pmin(rates,0.5),0.005), decreasing=TRUE)
    sim <- surv_simulate(n_regions=5, n_weeks=12, sequencing_rates=rates,
                         seed=i*1000+round(g*100))
    dat <- sim$sequences
    regions <- sort(sim$population$region)
    prev_by_r <- seq(0.3, 0.05, length.out=5)
    names(prev_by_r) <- regions
    for (r in regions) {
      idx <- which(dat$region == r)
      dat$lineage[idx] <- sample(c("BA.2.86","Other"), length(idx), replace=TRUE,
                                 prob=c(prev_by_r[r], 1-prev_by_r[r]))
    }
    pop_shares <- sim$population$pop_total / sum(sim$population$pop_total)
    true_prev <- sum(pop_shares * prev_by_r[sim$population$region])
    sim$sequences <- dat
    d <- tryCatch(surv_design(dat, ~region, sim$population[c("region","seq_rate")],
                              sim$population), error=function(e) NULL)
    if (is.null(d)) return(NULL)
    w_dat <- .map_weights_to_obs(d)
    w_dat$.t <- as.integer(w_dat$lineage == "BA.2.86")
    tibble::tibble(gini=g, sim=i, gini_rates=.gini_coefficient(rates),
      abs_bias_w = abs(sum(w_dat$weight * w_dat$.t)/sum(w_dat$weight) - true_prev),
      abs_bias_n = abs(mean(w_dat$.t) - true_prev))
  })
})

bs <- br |> dplyr::group_by(.data$gini) |>
  dplyr::summarise(gini_rates=mean(.data$gini_rates),
                   m_w=mean(.data$abs_bias_w), m_n=mean(.data$abs_bias_n),
                   se_w=stats::sd(.data$abs_bias_w)/sqrt(dplyr::n()),
                   se_n=stats::sd(.data$abs_bias_n)/sqrt(dplyr::n()), .groups="drop")
cat("replicates per level:", paste(table(br$gini), collapse = ", "), "\n")
cat(sprintf("mean Gini %.2f: Hajek %s pp, naive %s pp\n",
            bs$gini_rates, pp(bs$m_w), pp(bs$m_n)), sep = "")

bl <- data.frame(
  gini_rates = rep(bs$gini_rates, 2),
  bias = c(bs$m_w, bs$m_n),
  se = c(bs$se_w, bs$se_n),
  method = factor(rep(method_levels, each = nrow(bs)), levels = method_levels)
)
end_lab <- bl[bl$gini_rates == max(bl$gini_rates), ]

p6 <- ggplot(bl, aes(x = gini_rates, y = 100 * bias, colour = method,
                     fill = method)) +
  geom_ribbon(aes(ymin = 100 * pmax(0, bias - 1.96 * se),
                  ymax = 100 * (bias + 1.96 * se)),
              alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.6) +
  geom_text(data = end_lab, aes(label = method), hjust = 0, nudge_x = 0.01,
            size = 7 / .pt, family = pub_family()) +
  annotate("text", x = min(bl$gini_rates), y = Inf, hjust = 0, vjust = 1.2,
           size = 7 / .pt, family = pub_family(), colour = "grey35",
           label = sprintf("Points: mean of %d replicates; bands: \u00b11.96 SE", n_sim)) +
  scale_colour_manual(values = est_cols, guide = "none") +
  scale_fill_manual(values = est_cols, guide = "none") +
  scale_x_continuous(breaks = round(bs$gini_rates, 2),
                     expand = expansion(mult = c(0.03, 0.40))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Gini coefficient of the five sequencing rates (mean over replicates)",
       y = "Mean absolute error (percentage points)") +
  coord_cartesian(clip = "off") +
  theme_pub()
save_png(p6, "fig6_benchmark.png", 120, 75)

# ============================================================
# Where the difference comes from: fig3_bias_heatmap.png
# (the ECDC example of data-raw/make_academic_figures.R, unchanged)
# ============================================================
ecdc <- readRDS("data-raw/ecdc_surveillance.rds")
design_e <- surv_design(
  data = ecdc$sequences, strata = ~ region,
  sequencing_rate = ecdc$population[c("region", "seq_rate")],
  population = ecdc$population, source_type = "source_type"
)
lineages <- sort(table(ecdc$sequences$lineage), decreasing = TRUE)
target_e <- names(lineages)[!grepl("Other", names(lineages))][1]
weighted_e <- surv_lineage_prevalence(design_e, target_e, method = "hajek")
naive_e <- surv_naive_prevalence(design_e, target_e)

d_e <- merge(weighted_e$estimates[c("time", "prevalence")],
             naive_e$estimates[c("time", "prevalence")],
             by = "time", suffixes = c("_w", "_n"))
d_e <- d_e[!is.na(d_e$prevalence_w) & !is.na(d_e$prevalence_n), ]
cat(sprintf("ECDC, %s: %d weeks; naive minus weighted at most %s pp, on average %s pp\n",
            target_e, nrow(d_e), pp(max(abs(d_e$prevalence_n - d_e$prevalence_w))),
            pp(mean(abs(d_e$prevalence_n - d_e$prevalence_w)))))
# cases of a country: its sequences over its sequencing rate
share_table <- function(sv) {
  n_seq <- table(sv$sequences$region)
  rate <- sv$population$seq_rate[match(names(n_seq), sv$population$region)]
  data.frame(region = names(n_seq), rate = rate,
             seq_share = as.numeric(n_seq) / sum(n_seq),
             case_share = (as.numeric(n_seq) / rate) / sum(as.numeric(n_seq) / rate))
}
sh_e <- share_table(ecdc)
cat(sprintf("  %-10s sequencing rate %s%%, %s%% of the sequences, %s%% of the cases\n",
            sh_e$region, pp(sh_e$rate), pp(sh_e$seq_share), pp(sh_e$case_share)),
    sep = "")

per_rw <- design_e$data
per_rw$.target <- as.integer(per_rw$lineage == target_e)
per_rw <- per_rw |>
  dplyr::group_by(.data$region, .data$epiweek) |>
  dplyr::summarise(naive_prev = mean(.data$.target), .groups = "drop")
global_w <- weighted_e$estimates[c("time", "prevalence")]
names(global_w) <- c("epiweek", "weighted_prev")
per_rw <- dplyr::left_join(per_rw, global_w, by = "epiweek")
per_rw$bias <- per_rw$naive_prev - per_rw$weighted_prev
stopifnot(all(startsWith(per_rw$epiweek, "2023-")))
cat(sprintf("country minus weighted: %s to %s pp\n",
            pp(min(per_rw$bias, na.rm = TRUE)), pp(max(per_rw$bias, na.rm = TRUE))))
for (r in unique(per_rw$region)) {
  b <- per_rw$bias[per_rw$region == r & !is.na(per_rw$bias)]
  cat(sprintf("  %-10s below the weighted estimate in %d of %d weeks\n", r,
              sum(b < 0), length(b)))
}

# Rows from the highest sequencing rate (top) to the lowest, each labelled
# with its rate
info_e <- design_e$strata_info[order(design_e$strata_info$seq_rate), ]
row_lab <- sprintf("%s (%.1f%%)", info_e$region, 100 * info_e$seq_rate)
per_rw$row <- factor(row_lab[match(per_rw$region, info_e$region)], levels = row_lab)
weeks <- sort(unique(per_rw$epiweek))
per_rw$week <- factor(per_rw$epiweek, levels = weeks)
week_breaks <- weeks[seq(1, length(weeks), by = 4)]

p3 <- ggplot(per_rw, aes(x = week, y = row, fill = 100 * bias)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = okabe_ito[5], mid = "white", high = okabe_ito[6], midpoint = 0,
    limits = c(-50, 50), oob = scales::squish,
    breaks = seq(-40, 40, 20),
    labels = function(x) ifelse(x == 0, "0", sub("-", "\u2212", sprintf("%+.0f", x))),
    name = "Country minus\nweighted estimate\n(percentage points)"
  ) +
  scale_x_discrete(breaks = week_breaks, labels = week_label,
                   expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Epiweek (2023)", y = "Country (sequencing rate)",
       caption = "Grey: no sequences from the country that week") +
  guides(fill = guide_colourbar(barheight = unit(26, "mm"),
                                barwidth = unit(2.5, "mm"))) +
  theme_pub() +
  theme(panel.grid.major = element_blank(), axis.line = element_blank(),
        axis.ticks.y = element_blank(),
        panel.background = element_rect(fill = "grey88", colour = NA),
        plot.caption = element_text(size = 7, colour = "grey30", hjust = 1),
        legend.title = element_text(size = 7, lineheight = 1.1))
## Drawn 150 mm wide and saved at 360 dpi, so the PNG keeps its pixel width
## while the text stays readable at the width a README is shown
save_png(p3, "fig3_bias_heatmap.png", 150, 56, dpi = 360)

# ============================================================
# When weighting changes little: figA_necessity.png
# (the COG-UK example of data-raw/make_necessity_figures.R, unchanged)
# ============================================================
coguk <- readRDS("data-raw/coguk_surveillance.rds")
design_c <- surv_design(
  data = coguk$sequences, strata = ~ region,
  sequencing_rate = coguk$population[c("region", "seq_rate")],
  population = coguk$population, source_type = "source_type"
)
target_c <- "XBB.1.5"
weighted_c <- surv_lineage_prevalence(design_c, target_c, method = "hajek")
naive_c <- surv_naive_prevalence(design_c, target_c)

w_df <- weighted_c$estimates[!is.na(weighted_c$estimates$prevalence), ]
n_df <- naive_c$estimates[!is.na(naive_c$estimates$prevalence), ]
merged <- dplyr::inner_join(
  w_df[c("time", "prevalence", "ci_lower", "ci_upper")],
  n_df[c("time", "prevalence")],
  by = "time", suffix = c("_corrected", "_naive")
)
merged$bias <- merged$prevalence_naive - merged$prevalence_corrected
threshold <- 0.20
n_disagree <- sum((merged$prevalence_naive >= threshold) !=
                    (merged$prevalence_corrected >= threshold))
cat(sprintf("COG-UK: %s sequences, %d weeks; naive minus weighted at most %s pp; %d weeks with only one estimate at or above %.0f%%\n",
            formatC(nrow(coguk$sequences), big.mark = ","), nrow(merged),
            pp(max(abs(merged$bias))), n_disagree, 100 * threshold))
sh_c <- share_table(coguk)
cat(sprintf("  %-10s sequencing rate %s%%, %s%% of the sequences, %s%% of the cases\n",
            sh_c$region, pp(sh_c$rate), pp(sh_c$seq_share), pp(sh_c$case_share)),
    sep = "")

weeks_c <- sort(unique(merged$time))
long_c <- data.frame(
  week = factor(rep(merged$time, 2), levels = weeks_c),
  prevalence = 100 * c(merged$prevalence_corrected, merged$prevalence_naive),
  method = factor(rep(method_levels, each = nrow(merged)), levels = method_levels)
)
levels(long_c$method)[1] <- "Design-weighted (Hajek), 95% CI shaded"
band_c <- data.frame(week = factor(merged$time, levels = weeks_c),
                     lower = 100 * merged$ci_lower, upper = 100 * merged$ci_upper)

pA <- ggplot(long_c, aes(x = week, y = prevalence)) +
  geom_hline(yintercept = 100 * threshold, linetype = "dashed",
             colour = "grey45", linewidth = 0.35) +
  annotate("text", x = length(weeks_c), y = 100 * threshold, hjust = 1,
           vjust = -0.6, size = 7 / .pt, family = pub_family(),
           colour = "grey30", label = "20% line") +
  geom_ribbon(data = band_c, aes(x = week, ymin = lower, ymax = upper, group = 1),
              inherit.aes = FALSE, fill = est_cols[1], alpha = 0.18) +
  geom_line(aes(colour = method, linetype = method, group = method),
            linewidth = 0.6) +
  geom_point(aes(colour = method, shape = method), size = 1.3) +
  scale_colour_manual(values = est_cols, name = NULL) +
  scale_linetype_manual(values = c("solid", "22"), name = NULL) +
  scale_shape_manual(values = c(16, 1), name = NULL) +
  scale_x_discrete(breaks = weeks_c[seq(1, length(weeks_c), by = 4)],
                   labels = week_label) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = sprintf("Epiweek (%s to %s)", weeks_c[1], weeks_c[length(weeks_c)]),
       y = paste0("Prevalence of ", target_c, " (%)")) +
  theme_pub() +
  theme(legend.position = "bottom", legend.key.width = unit(6, "mm"),
        legend.margin = margin(0, 0, 0, 0))
save_png(pA, "figA_necessity.png", 120, 75)
