# Figure 2C redrawn from the refits (H2 human, M1 mouse), adding the threshold and the sample random SD.
# Effect size follows create_panel_e() in evaluation_summary.nf/bin/plot_combined_figures.R (commit in
# bin_published/SOURCE_COMMIT): main-effect fixed coefficients only (no interaction terms, sexNone dropped);
# a predictor with several coefficients is the SD of its treatment-coded coefficients, a single coefficient
# is its absolute value; random terms are their SD. All on the logit scale. The published code mapped the
# threshold with term == "cutoff", which never matches the factor-coded terms cutoff0.05 ... cutoff0.75, so
# the row was silently dropped; here it is the SD of those seven coefficients (the same rule as the others).
# Writes fig2c_refit.png and fig2c_refit_values.tsv (values for H0, M0, H2, M1).
# Usage: Rscript fig2c_refit.R
suppressPackageStartupMessages({library(dplyr); library(readr); library(stringr); library(ggplot2)})
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
KEY <- "subclass"

effect_sizes <- function(fit, organism) {
  df <- read_tsv(file.path(HERE, "fits", fit, "files", "model_coefs.tsv"), show_col_types = FALSE) %>%
    filter(key == KEY)
  rnd <- df %>% filter(effect == "ran_pars", term == "sd__(Intercept)") %>%
    transmute(predictor = recode(group, study = "Study (random)", `study:query` = "Sample (random)"),
              magnitude = estimate, type = "random")
  fixed <- df %>%
    filter(effect == "fixed", term != "(Intercept)", !str_detect(term, ":"), term != "sexNone") %>%
    mutate(predictor = case_when(
      str_starts(term, "reference")                                      ~ "Reference",
      str_starts(term, "method")                                         ~ "Method",
      str_detect(term, "^cutoff")                                        ~ "Threshold",
      str_starts(term, "subsample_ref")                                  ~ "Subsampling",
      str_starts(term, "sex")                                            ~ "Sex",
      str_starts(term, "disease_state") | str_starts(term, "treatment") ~ "Disease/Treatment",
      str_starts(term, "region_match")                                   ~ "Region match",
      TRUE ~ NA_character_)) %>%
    filter(!is.na(predictor), !is.na(estimate)) %>%
    group_by(predictor) %>%
    summarise(n_coef = n(), magnitude = if (n() > 1) sd(estimate) else abs(estimate[1]), .groups = "drop") %>%
    mutate(type = "fixed")
  bind_rows(rnd, fixed) %>% mutate(fit = fit, organism = organism)
}

vals <- bind_rows(effect_sizes("H0", "Human"), effect_sizes("M0", "Mouse"),
                  effect_sizes("H2", "Human"), effect_sizes("M1", "Mouse"))
write_tsv(vals %>% select(fit, organism, predictor, type, n_coef, magnitude),
          file.path(HERE, "fig2c_refit_values.tsv"))

# ---- panel, as create_panel_e() at print size (FIG_PT text 10, geom 0.5, PRINT_MODE) ----
pd <- vals %>% filter(fit %in% c("H2", "M1"))
ord <- pd %>% group_by(predictor) %>% summarise(m = mean(magnitude), .groups = "drop") %>% arrange(m) %>% pull(predictor)
pd <- pd %>% mutate(predictor = factor(predictor, levels = ord), organism = factor(organism, c("Human", "Mouse")),
                    y_pos = as.numeric(predictor) + ifelse(organism == "Human", 0.18, -0.18))
GS <- 0.5
p <- ggplot(pd, aes(shape = organism, linetype = organism)) +
  geom_segment(aes(x = 0, xend = magnitude, y = y_pos, yend = y_pos), colour = "black", linewidth = 1.2 * GS * 0.8) +
  geom_point(aes(x = magnitude, y = y_pos), colour = "black", size = 3.5 * GS) +
  scale_shape_manual(values = c(Human = 16, Mouse = 17), name = "Organism") +
  scale_linetype_manual(values = c(Human = "solid", Mouse = "22"), name = "Organism") +
  scale_y_continuous(breaks = seq_along(ord), labels = ord, expand = expansion(mult = c(0.05, 0.05))) +
  scale_x_continuous(breaks = c(0, 0.4, 0.8, 1.2), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Effect size (logit)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 10, colour = "black"),
        axis.title = element_text(size = 12), legend.position = "top", legend.justification = "left", legend.location = "plot",
        legend.title = element_text(size = 10, face = "bold"), legend.text = element_text(size = 10),
        legend.key.width = unit(9, "mm"), plot.margin = margin(2, 10, 2, 2),
        plot.background = element_rect(fill = "white", colour = NA)) +
  guides(linetype = guide_legend(override.aes = list(linewidth = 0.7)), shape = guide_legend(override.aes = list(size = 1.5)))
ggsave(file.path(HERE, "fig2c_refit.png"), p, width = 3.1, height = 3.5, dpi = 600, bg = "white")
print(as.data.frame(vals %>% select(fit, predictor, magnitude) %>%
                      tidyr::pivot_wider(names_from = fit, values_from = magnitude)), digits = 3)
