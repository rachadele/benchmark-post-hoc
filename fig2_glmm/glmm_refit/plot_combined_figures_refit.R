# Copy of bin_published/plot_combined_figures.R (evaluation_summary.nf f35e5ed3, the Figure 2 producer) with two
# patches in create_panel_e(), marked 'refit patch': threshold terms matched, sample random SD added.
#!/usr/bin/env Rscript
# Combined / per-organism publication figures (single source)
#
# One script, two modes:
#
# 1. Two-organism mode (default, hand-run). Writes one PNG per panel plus a
#    legend: <prefix>_panel_{A_cutoff,B_taxonomy,C_factors,D_reference_human,
#    D_reference_mouse,E_variance}.png and <prefix>_legend.png.
#      colour = classifier (manuscript palette), line type and point shape =
#      organism; panels without a classifier dimension (factors, variance) are black.
#      Run from the repo root; defaults point at
#      2024-07-01/homo_sapiens_three_classifier/100 and
#      2024-07-01/mus_musculus_census_map_fixes/100.
#      Rscript bin/plot_combined_figures.R --outdir combined_orgs/knn
#
# 2. Single-organism mode (--organism homo_sapiens|mus_musculus), used by the
#    PLOT_PUB_FIGURES module. Takes explicit files and writes ONE composite,
#    <prefix>_combined.png (panels A, B, C, E on top, D below), built from the
#    same panel functions. No per-panel PNGs, so the module publishes only
#    pub_figure_combined.png.
#      Rscript bin/plot_combined_figures.R --organism mus_musculus \
#          --cutoff_effects method_cutoff_effects.tsv \
#          --reference_emmeans reference_method_emmeans_summary.tsv \
#          --method_emmeans method_emmeans_summary.tsv \
#          --factor_emmeans "sex_emmeans_summary.tsv treatment_emmeans_summary.tsv" \
#          --model_coefs model_coefs.tsv --outdir . --output_prefix pub_figure
#
# Panels: A cutoff sensitivity, B taxonomy level slope, C experimental factor
# contrasts, D reference atlas comparison, E variance sources (logit scale).

library(argparse)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(patchwork)

# -- Constants ----------------------------------------------------------------

ORGANISMS          <- c("Human", "Mouse")
ORGANISM_LINETYPES <- c(Human = "solid", Mouse = "22")
ORGANISM_SHAPES    <- c(Human = 16, Mouse = 17)
# Classifier colours from the shared manuscript palette (level "classifier");
# colour encodes the classifier in every figure
PALETTE_TSV <- "/space/grp/rschwartz/rschwartz/benchmark-post-hoc/manuscript_palette.tsv"
PALETTE     <- read.delim(PALETTE_TSV, comment.char = "")
.cls        <- setNames(PALETTE$hex[PALETTE$level == "classifier"], PALETTE$label[PALETTE$level == "classifier"])
METHOD_COLORS <- c(scvi_rf = .cls[["scVI RF"]], scvi_knn = .cls[["scVI kNN"]], seurat = .cls[["Seurat"]],
                   scvi = .cls[["scVI RF"]])
NEUTRAL          <- "black"   # panels with no classifier dimension
METHOD_NAMES     <- c(scvi_rf = "scVI RF", scvi_knn = "scVI kNN", seurat = "Seurat", scvi = "scVI")
# Must match each organism's subsample_ref_emmeans (params.hs.json / params.mm.json)
SUBSAMPLE_REF_EMMEANS <- c(Human = "100", Mouse = "500")

KEY_ORDER <- c("subclass", "class", "family", "global")

# Text sizes (pt) and a geometry multiplier. Defaults suit the large per-panel
# PNGs; --print switches to print size (183 mm wide, text >= 10 pt).
FIG_PT <- list(text = 34, title = 40, strip = 34, tag = 48, geom = 1)
GS <- function() FIG_PT$geom
PRINT_MODE <- FALSE

FULL_WIDTH      <- 7.1
STANDARD_HEIGHT <- 5.9

FACTOR_DISPLAY_NAMES <- c(
  disease_state   = "Disease State",
  treatment_state = "Treatment",
  treatment       = "Treatment",
  sex             = "Sex"
)

# Factor section order for Panel C (top to bottom)
FACTOR_ORDER <- c("disease_state", "treatment_state", "sex")

# Reference abbreviations for Panel D
REFERENCE_ABBREVS <- c(
  # Human — Allen Brain Cell Atlas dissection regions
  "Dissection Angular gyrus AnG"                                   = "AnG",
  "Dissection Anterior cingulate cortex ACC"                       = "ACC",
  "Dissection Dorsolateral prefrontal cortex DFC"                  = "DFC",
  "Dissection Primary auditory cortexA1"                           = "A1",
  "Dissection Primary somatosensory cortex S1"                     = "S1",
  "Dissection Primary visual cortexV1"                             = "V1",
  "Human Multiple Cortical Areas SMART-seq"                        = "MCA (SMART-seq)",
  "Whole Taxonomy - DLPFC Seattle Alzheimers Disease Atlas SEA-AD" = "SEA-AD DLPFC",
  "Whole Taxonomy - MTG Seattle Alzheimers Disease Atlas SEA-AD"   = "SEA-AD MTG",
  # Contrast strings use "/" instead of "-" for SEA-AD
  "Whole Taxonomy / DLPFC Seattle Alzheimers Disease Atlas SEA-AD" = "SEA-AD DLPFC",
  "Whole Taxonomy / MTG Seattle Alzheimers Disease Atlas SEA-AD"   = "SEA-AD MTG",
  "Single-nucleus transcriptome data from the dlPFC"               = "dlPFC (snRNA)",
  # Mouse
  "An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types" =
    "Motor Cortex Atlas",
  "Single-cell RNA-seq for all cortical  hippocampal regions 10x"          = "Ctx & Hippo (10x)",
  "Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4" = "Ctx & Hippo (SS v4)",
  # Shared
  "whole cortex"                                                   = "Aggregated"     # as in the text and Figure S2
)

# -- Theme --------------------------------------------------------------------

pub_theme <- function() {
  theme_bw(base_size = FIG_PT$text) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position  = "none",
      axis.text        = element_text(size = FIG_PT$text, colour = "black"),
      axis.title       = element_text(size = FIG_PT$title),
      strip.text       = element_text(size = FIG_PT$strip),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA)
    )
}

make_legend_plot <- function() {
  # Single plot with both aesthetics; panel data clipped out of view so only
  # the legend renders. override.aes prevents colour/linetype cross-contamination.
  dummy <- expand.grid(
    x        = c(0, 1),
    organism = factor(ORGANISMS, levels = ORGANISMS),
    method   = factor(names(METHOD_NAMES),    levels = names(METHOD_NAMES))
  )
  dummy$y <- as.numeric(interaction(dummy$organism, dummy$method))

  ggplot(dummy, aes(x = x, y = y,
                    colour   = method,
                    linetype = organism, shape = organism,
                    group    = interaction(organism, method))) +
    geom_line(linewidth = 1.5) + geom_point(size = 4) +
    scale_colour_manual(
      values = METHOD_COLORS, labels = METHOD_NAMES, name = "Classifier",
      guide  = guide_legend(override.aes = list(linetype = "solid", shape = NA))
    ) +
    scale_linetype_manual(values = ORGANISM_LINETYPES, name = "Organism",
                          guide = guide_legend(override.aes = list(colour = "black"))) +
    scale_shape_manual(values = ORGANISM_SHAPES, name = "Organism") +
    coord_cartesian(xlim = c(10, 11)) +   # push dummy lines off-screen
    labs(caption = "Points + CI: fitted values (estimated marginal mean)\nBoxplots: raw data") +
    theme_void() +
    theme(
      legend.position  = c(0.6, 0.6),
      legend.direction = "vertical",
      legend.text      = element_text(size = 36),
      legend.title     = element_text(size = 40, face = "bold"),
      legend.key.width = unit(3, "cm"),
      plot.caption     = element_text(size = 28, hjust = 0, colour = "gray30",
                                      margin = margin(t = 10))
    )
}

# -- Helpers ------------------------------------------------------------------

extract_factor_from_path <- function(filepath) {
  base <- basename(filepath)
  m <- regmatches(base, regexec("(.+)_emmeans_summary\\.tsv", base))
  if (length(m[[1]]) >= 2) return(m[[1]][2])
  return(NA_character_)
}

# Pipeline file names use disease / treatment_state; the panel uses disease_state / treatment.
canonical_factor <- function(fct) {
  dplyr::recode(fct, disease = "disease_state", treatment_state = "treatment")
}

filter_key <- function(df, pk) {
  if ("key" %in% colnames(df)) df <- df %>% filter(key == pk)
  df
}

sig_stars <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

# Colour = classifier, line type and shape = organism (one merged "Organism" legend)
method_org_scales <- function() {
  list(
    scale_colour_manual(values = METHOD_COLORS, labels = METHOD_NAMES, name = "Classifier"),
    scale_linetype_manual(values = ORGANISM_LINETYPES, name = "Organism"),
    scale_shape_manual(values = ORGANISM_SHAPES, name = "Organism")
  )
}

# -- Panel A: Cutoff Sensitivity ----------------------------------------------

create_panel_a <- function(cutoff_data) {
  if (nrow(cutoff_data) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = "Threshold sensitivity\nnot available",
                 colour = "gray", size = 4) +
        labs(x = "Confidence Threshold", y = "Estimated F1 Score") +
        pub_theme()
    )
  }
  cutoff_data <- cutoff_data %>%
    mutate(
      method   = factor(method, levels = names(METHOD_NAMES)),
      organism = factor(organism, levels = ORGANISMS)
    )

  ggplot(cutoff_data, aes(x = cutoff, y = fit, colour = method,
                           linetype = organism, shape = organism,
                           group = interaction(organism, method))) +
    geom_line(linewidth = 0.8 * GS()) +
    geom_point(size = 1.5 * GS() * if (PRINT_MODE) 1.6 else 1) +
    method_org_scales() +
    scale_y_continuous(limits = c(0, 1)) +
    scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75)) +
    labs(x = "Confidence Threshold", y = "Estimated F1 Score") +
    pub_theme()
}

# -- Panel B: Taxonomy Slope Chart --------------------------------------------

create_panel_b <- function(taxonomy_data) {
  if (nrow(taxonomy_data) == 0 || !"key" %in% colnames(taxonomy_data)) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = "Taxonomy data\nnot available",
                 colour = "gray", size = 4) +
        labs(x = "Taxonomy Level", y = "Estimated Marginal Mean F1") +
        pub_theme() +
        theme(axis.text = element_blank(), axis.ticks = element_blank())
    )
  }

  taxonomy_data <- taxonomy_data %>%
    mutate(
      method   = factor(method, levels = names(METHOD_NAMES)),
      organism = factor(organism, levels = ORGANISMS),
      key      = factor(key, levels = KEY_ORDER)
    )

  ggplot(taxonomy_data,
         aes(x = key, y = response,
             colour = method, linetype = organism, shape = organism,
             group = interaction(organism, method))) +
    geom_line(linewidth = 0.8 * GS(), alpha = 0.8,
              position = position_dodge(width = if (PRINT_MODE) 0.35 else 0)) +
    { if (PRINT_MODE) geom_linerange(aes(ymin = `asymp.LCL`, ymax = `asymp.UCL`),
                                     linetype = "solid", linewidth = 0.5,
                                     position = position_dodge(width = 0.35)) } +
    geom_point(size = 3 * GS(), position = position_dodge(width = if (PRINT_MODE) 0.35 else 0)) +
    method_org_scales() +
    scale_y_continuous(limits = if (PRINT_MODE) NULL else c(0.5, 1)) +
    labs(x = "Taxonomy Level", y = "Estimated Marginal Mean F1") +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

# -- Panel C: Combined Factor Effects Forest Plot -----------------------------

create_panel_c <- function(factor_data, sig_data = NULL, raw_data = NULL) {
  if (nrow(factor_data) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = "No factor data available",
                 colour = "gray", size = 4) +
        pub_theme() +
        theme(axis.text = element_blank(), axis.ticks = element_blank())
    )
  }

  factor_data <- factor_data %>%
    mutate(organism = factor(organism, levels = ORGANISMS))

  # Listed bottom-up: ggplot's y=0 is at bottom, so the last entry plots at the top.
  sections <- list(
    list(factor = "sex",             organisms = c("Human", "Mouse")),
    list(factor = "region_match",    organisms = "Human"),
    list(factor = "treatment",       organisms = "Mouse"),
    list(factor = "disease_state",   organisms = "Human")
  )

  plot_rows           <- list()
  separator_positions <- c()
  current_pos         <- 0
  n_sections_added    <- 0

  for (sec in sections) {
    fct  <- sec$factor
    orgs <- sec$organisms

    sec_df <- factor_data %>%
      filter(factor_name == fct, organism %in% orgs) %>%
      mutate(organism = factor(organism, levels = orgs))

    sec_df <- sec_df %>% arrange(organism, desc(response))

    if (nrow(sec_df) == 0) next
    n_sections_added <- n_sections_added + 1

    if (n_sections_added > 1) {
      separator_positions <- c(separator_positions, current_pos - 0.5)
      current_pos <- current_pos + 0.5
    }

    for (r in seq_len(nrow(sec_df))) {
      plot_rows[[length(plot_rows) + 1]] <- tibble(
        factor_name = fct,
        organism    = as.character(sec_df$organism[r]),
        label       = sec_df$level[r],   # no organism suffix
        response    = sec_df$response[r],
        lower       = sec_df$`asymp.LCL`[r],
        upper       = sec_df$`asymp.UCL`[r],
        y_pos       = current_pos
      )
      current_pos <- current_pos + 1
    }
  }

  if (length(plot_rows) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = "No factor data available",
                 colour = "gray", size = 4) +
        pub_theme() +
        theme(axis.text = element_blank(), axis.ticks = element_blank())
    )
  }

  plot_df    <- bind_rows(plot_rows)
  grand_mean <- mean(plot_df$response, na.rm = TRUE)
  # print size: zoom to the estimates and their intervals
  c_lo <- floor(min(plot_df$lower, na.rm = TRUE) * 20) / 20
  c_hi <- max(plot_df$upper, na.rm = TRUE)

  # Build raw strip points aligned to y_pos
  raw_points_c <- NULL
  if (!is.null(raw_data) && nrow(raw_data) > 0) {
    raw_rows_c <- list()
    for (i in seq_len(nrow(plot_df))) {
      org <- plot_df$organism[i]
      fct <- plot_df$factor_name[i]
      lbl <- plot_df$label[i]
      yp  <- plot_df$y_pos[i]
      # "treatment" emmeans factor maps to raw column "treatment_state" (binary status)
      raw_col <- if (fct == "treatment" && "treatment_state" %in% colnames(raw_data)) "treatment_state" else fct
      if (!raw_col %in% colnames(raw_data)) next
      rd <- raw_data %>%
        filter(organism == org) %>%
        { if ("subsample_ref" %in% colnames(.)) filter(., subsample_ref == SUBSAMPLE_REF_EMMEANS[[org]]) else . } %>%
        mutate(level_raw = str_to_title(str_replace_all(as.character(.data[[raw_col]]), "_", " "))) %>%
        # Match the relabeling done in load_factor_data so boxes line up with emmeans points
        mutate(level_raw = case_when(
          fct == "region_match" & level_raw == "True"  ~ "Same region",
          fct == "region_match" & level_raw == "False" ~ "Different region",
          TRUE ~ level_raw
        )) %>%
        filter(level_raw == lbl) %>%
        mutate(y_pos = yp) %>%
        select(y_pos, macro_f1, organism)
      if (nrow(rd) > 0) raw_rows_c[[length(raw_rows_c) + 1]] <- rd
    }
    if (length(raw_rows_c) > 0) raw_points_c <- bind_rows(raw_rows_c)
  }

  p <- ggplot(plot_df, aes(x = response, y = y_pos, shape = organism, linetype = organism)) +
    geom_vline(xintercept = grand_mean, colour = "gray", linetype = "dashed",
               linewidth = 0.5 * GS(), alpha = 0.6)

  if (!PRINT_MODE && !is.null(raw_points_c) && nrow(raw_points_c) > 0) {
    p <- p + geom_boxplot(data = raw_points_c,
                          aes(x = macro_f1, y = y_pos, group = factor(y_pos)),
                          inherit.aes = FALSE, width = 0.35, alpha = 0.3,
                          outlier.size = 0.5, colour = "gray50", fill = "gray80",
                          linewidth = 0.4 * GS())
  }

  p <- p +
    geom_segment(aes(x = lower, xend = upper, yend = y_pos), colour = NEUTRAL, linewidth = 1.2 * GS()) +
    geom_point(colour = NEUTRAL, size = 3 * GS()) +
    scale_shape_manual(values = ORGANISM_SHAPES, name = "Organism") +
    scale_linetype_manual(values = ORGANISM_LINETYPES, name = "Organism") +
    scale_x_continuous(breaks = c(0, 0.5, 1.0)) +
    scale_y_continuous(
      breaks = plot_df$y_pos,
      labels = plot_df$label,
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    labs(x = "Macro F1", y = "") +
    pub_theme()

  for (sp in separator_positions) {
    p <- p + geom_hline(yintercept = sp, colour = "lightgray",
                        linewidth = 0.5 * GS(), alpha = 0.7)
  }


  # Significance brackets: one per individual pairwise contrast
  if (!is.null(sig_data) && nrow(sig_data) > 0) {
    y_lookup <- plot_df %>% select(factor_name, organism, label, y_pos)

    bracket_df <- sig_data %>%
      inner_join(y_lookup, by = c("factor_name", "organism", "level1" = "label")) %>%
      rename(y1 = y_pos) %>%
      inner_join(y_lookup, by = c("factor_name", "organism", "level2" = "label")) %>%
      rename(y2 = y_pos) %>%
      mutate(
        y_lo     = pmin(y1, y2),
        y_hi     = pmax(y1, y2),
        y_mid    = (y_lo + y_hi) / 2,
        span     = y_hi - y_lo,
        organism = factor(organism, levels = ORGANISMS)
      )

    if (nrow(bracket_df) > 0) {
      min_span <- min(bracket_df$span)

      # Assign a unique rank per factor+organism group so every bracket gets its own x lane
      bracket_df <- bracket_df %>%
        group_by(factor_name, organism) %>%
        arrange(span, y_lo, .by_group = TRUE) %>%
        mutate(bracket_rank = row_number()) %>%
        ungroup() %>%
        mutate(
          x_spine = if (PRINT_MODE) c_hi + 0.01 + (bracket_rank - 1) * 0.03 else 1.06 + (bracket_rank - 1) * 0.09,
          x_tick  = x_spine - if (PRINT_MODE) 0.004 else 0.012,
          x_star  = x_spine + if (PRINT_MODE) 0.005 else 0.016
        )

      p <- p +
        geom_segment(
          data = bracket_df,
          aes(x = x_spine, xend = x_spine, y = y_lo, yend = y_hi),
          inherit.aes = FALSE, colour = NEUTRAL, linewidth = 0.6 * GS()
        ) +
        geom_segment(
          data = bracket_df,
          aes(x = x_tick, xend = x_spine, y = y_lo, yend = y_lo),
          inherit.aes = FALSE, colour = NEUTRAL, linewidth = 0.6 * GS()
        ) +
        geom_segment(
          data = bracket_df,
          aes(x = x_tick, xend = x_spine, y = y_hi, yend = y_hi),
          inherit.aes = FALSE, colour = NEUTRAL, linewidth = 0.6 * GS()
        ) +
        geom_text(
          data = bracket_df,
          aes(x = x_star, y = y_mid, label = sig),
          inherit.aes = FALSE, colour = NEUTRAL, hjust = 0, vjust = 0.75,
          size = if (PRINT_MODE) FIG_PT$text / .pt else 12 * GS()
        )
    }
  }

  if (PRINT_MODE) {
    return(p + scale_x_continuous(breaks = seq(0.7, 1, 0.1)) +
             coord_cartesian(xlim = c(c_lo, c_hi + 0.075), clip = "off"))
  }
  p + coord_cartesian(xlim = c(0, 1.30), clip = "off")
}

# -- Panel E: Variance Source Comparison (logit scale) ------------------------

create_panel_e <- function(hs_coef_path, mm_coef_path, primary_key) {
  # Shows study random intercept SD vs fixed-effect predictor magnitudes,
  # demonstrating that study of origin dominates unexplained variance.
  # Uses facet_wrap per organism to avoid position_dodge segment artifacts.
  PANEL_E_COLORS <- c(random = "#e74c3c", fixed = "#888888")

  load_one <- function(path, organism_label) {
    if (is.null(path) || !file.exists(path)) return(NULL)
    df <- read_tsv(path, show_col_types = FALSE) %>% filter(key == primary_key)

    study_row <- df %>%
      filter(effect == "ran_pars", group == "study", term == "sd__(Intercept)")
    if (nrow(study_row) == 0) return(NULL)
    study_sd <- study_row$estimate[1]

    fixed <- df %>%
      filter(effect == "fixed", term != "(Intercept)", !str_detect(term, ":"), term != "sexNone") %>%  # Sex from female vs. male only (as panel D)
      mutate(
        predictor = case_when(
          str_starts(term, "reference")                                      ~ "Reference",
          str_starts(term, "method")                                        ~ "Method",
          str_detect(term, "^cutoff[0-9.]+$")                                ~ "Threshold",   # refit patch: factor-coded terms
          str_starts(term, "subsample_ref")                                 ~ "Subsampling",
          str_starts(term, "sex")                                           ~ "Sex",
          str_starts(term, "disease_state") | str_starts(term, "treatment") ~ "Disease/Treatment",
          str_starts(term, "region_match")                                  ~ "Region match",
          TRUE ~ NA_character_
        )
      ) %>%
      filter(!is.na(predictor), !is.na(estimate)) %>%
      group_by(predictor) %>%
      summarise(
        # Multi-level predictors: SD of coefficients; single-level: |coefficient|
        magnitude = if (n() > 1) sd(estimate, na.rm = TRUE) else abs(estimate[1]),
        .groups = "drop"
      )

    # refit patch: sample random intercept (study:query) when the model has one
    sample_row <- df %>% filter(effect == "ran_pars", group == "study:query", term == "sd__(Intercept)")
    bind_rows(
      tibble(predictor = "Study (random)", magnitude = study_sd, type = "random"),
      if (nrow(sample_row)) tibble(predictor = "Sample (random)", magnitude = sample_row$estimate[1], type = "random"),
      fixed %>% mutate(type = "fixed")
    ) %>%
      mutate(organism = organism_label)
  }

  hs_df <- load_one(hs_coef_path, "Human")
  mm_df <- load_one(mm_coef_path, "Mouse")
  plot_df <- bind_rows(hs_df, mm_df)
  if (is.null(plot_df) || nrow(plot_df) == 0) return(NULL)

  # Order predictors by mean magnitude across organisms
  pred_order <- plot_df %>%
    group_by(predictor) %>%
    summarise(mean_mag = mean(magnitude), .groups = "drop") %>%
    arrange(mean_mag) %>%
    pull(predictor)

  plot_df <- plot_df %>%
    mutate(
      predictor = factor(predictor, levels = pred_order),
      organism  = factor(organism, levels = ORGANISMS)
    )

  # Compute explicit dodged y positions to avoid position_dodge segment artifacts
  dodge_offset <- 0.18
  plot_df <- plot_df %>%
    mutate(
      pred_num = as.numeric(predictor),
      y_pos    = pred_num + ifelse(organism == "Human", dodge_offset, -dodge_offset)
    )

  ggplot(plot_df, aes(shape = organism, linetype = organism)) +
    geom_segment(aes(x = 0, xend = magnitude, y = y_pos, yend = y_pos),
                 colour = NEUTRAL, linewidth = 1.2 * GS() * if (PRINT_MODE) 0.8 else 1) +
    geom_point(aes(x = magnitude, y = y_pos), colour = NEUTRAL, size = 3.5 * GS()) +
    scale_shape_manual(values = ORGANISM_SHAPES, name = "Organism") +
    scale_linetype_manual(values = ORGANISM_LINETYPES, name = "Organism") +
    scale_y_continuous(
      breaks = seq_along(levels(plot_df$predictor)),
      labels = levels(plot_df$predictor),
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1)), n.breaks = 4) +
    labs(x = "Effect magnitude (logit scale)", y = "") +
    pub_theme() +
    theme(legend.position = "none")
}

# -- Panel D: Reference Atlas Forest Plot (faceted by organism) ---------------

create_panel_d <- function(reference_data, ref_sig = NULL, raw_data = NULL,
                           organism_filter = NULL) {
  if (!is.null(organism_filter)) {
    reference_data <- reference_data %>% filter(organism == organism_filter)
    if (!is.null(raw_data) && nrow(raw_data) > 0) {
      raw_data <- raw_data %>% filter(organism == organism_filter)
    }
    if (!is.null(ref_sig) && nrow(ref_sig) > 0) {
      ref_sig <- ref_sig %>% filter(organism == organism_filter)
    }
  }

  # Apply abbreviations
  reference_data <- reference_data %>%
    mutate(ref_abbr = dplyr::recode(reference, !!!REFERENCE_ABBREVS,
                                    .default = reference))

  methods   <- sort(unique(reference_data$method))
  n_methods <- length(methods)
  dodge_width <- if (n_methods >= 3) 0.32 else 0.25

  # Compute mean response per organism × reference for ordering
  reference_data <- reference_data %>%
    group_by(organism, ref_abbr) %>%
    mutate(mean_resp = mean(response)) %>%
    ungroup() %>%
    mutate(
      method   = factor(method, levels = names(METHOD_NAMES)),
      organism = factor(organism, levels = ORGANISMS)
    )

  # Order within each organism by mean response ascending
  mouse_order <- reference_data %>%
    filter(organism == "Mouse") %>%
    arrange(mean_resp) %>%
    pull(ref_abbr) %>%
    unique()

  human_order <- reference_data %>%
    filter(organism == "Human") %>%
    arrange(mean_resp) %>%
    pull(ref_abbr) %>%
    unique()

  # Unique factor levels: "Organism##Label" keeps mouse (1..N_mm) then human (N_mm+1..N)
  ref_level_order <- c(
    paste0("Mouse##", mouse_order),
    paste0("Human##", human_order)
  )

  reference_data <- reference_data %>%
    mutate(
      ref_unique = factor(paste0(organism, "##", ref_abbr),
                          levels = ref_level_order),
      y_raw      = as.numeric(ref_unique),
      method_num = as.numeric(method),
      y_dodge    = y_raw + (method_num - (n_methods + 1) / 2) * dodge_width
    )

  grand_mean <- mean(reference_data$response, na.rm = TRUE)

  # Y-axis breaks/labels (strip "Organism##" prefix)
  y_tbl   <- reference_data %>%
    distinct(ref_unique, y_raw) %>%
    arrange(y_raw)
  y_labels <- sub(".*##", "", as.character(y_tbl$ref_unique))

  # Build raw strip points aligned to y_dodge (filter to each organism's frozen
  # subsample_ref_emmeans so points match the emmeans model, e.g. 100 for human, 500 for mouse)
  raw_d <- NULL
  if (!is.null(raw_data) && nrow(raw_data) > 0) {
    dodge_map <- reference_data %>%
      distinct(organism = as.character(organism),
               reference = as.character(reference),
               method = as.character(method),
               y_dodge)
    raw_d <- raw_data %>%
      mutate(organism  = as.character(organism),
             reference = as.character(reference),
             method    = as.character(method)) %>%
      { if ("subsample_ref" %in% colnames(.)) filter(., subsample_ref == SUBSAMPLE_REF_EMMEANS[organism]) else . } %>%
      inner_join(dodge_map, by = c("organism", "reference", "method"))
  }

  p <- ggplot(reference_data, aes(x = response, y = y_dodge, colour = method,
                                  linetype = organism, shape = organism)) +
    geom_vline(xintercept = grand_mean, colour = "gray", linetype = "dashed",
               linewidth = 0.5 * GS(), alpha = 0.6)

  if (!PRINT_MODE && !is.null(raw_d) && nrow(raw_d) > 0) {
    p <- p + geom_boxplot(data = raw_d,
                          aes(x = macro_f1, y = y_dodge, group = factor(y_dodge)),
                          inherit.aes = FALSE,
                          width = dodge_width * 0.9, alpha = 0.3,
                          outlier.size = 1.2, colour = "gray50", fill = "gray80",
                          linewidth = 0.8 * GS())
  }

  p <- p +
    geom_segment(aes(x = `asymp.LCL`, xend = `asymp.UCL`, yend = y_dodge),
                 linewidth = if (PRINT_MODE) 0.55 else 1.5 * GS()) +
    geom_point(size = 4 * GS() * if (PRINT_MODE) 0.6 else 1) +
    { if (PRINT_MODE) facet_grid(organism ~ ., scales = "free_y", space = "free_y")
      else facet_wrap(~ organism, scales = "free_y", ncol = 2) } +
    method_org_scales() +
    scale_y_continuous(
      breaks = y_tbl$y_raw,
      labels = y_labels,
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    labs(x = "Agreement with Author Labels (Macro F1)", y = "Reference Datasets") +
    scale_x_continuous(breaks = if (PRINT_MODE) seq(0.6, 1, 0.1) else c(0, 0.5, 1.0)) +
    coord_cartesian(xlim = if (PRINT_MODE) c(floor(min(reference_data$`asymp.LCL`) * 20) / 20, 1)
                           else c(0, 1.45), clip = "off") +
    pub_theme()

  # Pairwise method significance brackets (one per method pair per reference),
  # stacked in x-lanes when a reference has >1 pairwise contrast (3+ methods).
  # Omitted at print size, where 45 brackets cannot carry legible text.
  if (!PRINT_MODE && !is.null(ref_sig) && nrow(ref_sig) > 0) {
    ref_sig_abbr <- ref_sig %>%
      mutate(
        ref_abbr = dplyr::recode(reference, !!!REFERENCE_ABBREVS, .default = reference),
        organism = as.character(organism)
      )

    # y_dodge lookup per (organism, ref_abbr, method)
    dodge_lookup <- reference_data %>%
      distinct(organism, ref_abbr, method, y_dodge) %>%
      mutate(
        organism = as.character(organism),
        method   = as.character(method)
      )

    bracket_df <- ref_sig_abbr %>%
      inner_join(dodge_lookup,
                 by = c("organism", "ref_abbr", "method1" = "method")) %>%
      rename(y1 = y_dodge) %>%
      inner_join(dodge_lookup,
                 by = c("organism", "ref_abbr", "method2" = "method")) %>%
      rename(y2 = y_dodge) %>%
      mutate(
        y_lo     = pmin(y1, y2),
        y_hi     = pmax(y1, y2),
        y_mid    = (y_lo + y_hi) / 2,
        span     = y_hi - y_lo,
        organism = factor(organism, levels = ORGANISMS)
      )

    if (nrow(bracket_df) > 0) {
      # One x-lane per (organism, ref) so 3+ method pairs don't overlap
      bracket_df <- bracket_df %>%
        group_by(organism, ref_abbr) %>%
        arrange(span, y_lo, .by_group = TRUE) %>%
        mutate(bracket_rank = row_number()) %>%
        ungroup() %>%
        mutate(
          x_spine = 1.06 + (bracket_rank - 1) * 0.10,
          x_tick  = x_spine - 0.02,
          x_star  = x_spine + 0.025
        )

      p <- p +
        geom_segment(data = bracket_df,
                     aes(x = x_spine, xend = x_spine, y = y_lo, yend = y_hi),
                     inherit.aes = FALSE, colour = "black", linewidth = 0.5 * GS()) +
        geom_segment(data = bracket_df,
                     aes(x = x_tick, xend = x_spine, y = y_lo, yend = y_lo),
                     inherit.aes = FALSE, colour = "black", linewidth = 0.5 * GS()) +
        geom_segment(data = bracket_df,
                     aes(x = x_tick, xend = x_spine, y = y_hi, yend = y_hi),
                     inherit.aes = FALSE, colour = "black", linewidth = 0.5 * GS()) +
        geom_text(data = bracket_df,
                  aes(x = x_star, y = y_mid, label = sig),
                  inherit.aes = FALSE, hjust = 0, size = 12 * GS())
    }
  }

  # Bump text sizes above pub_theme defaults so the dense forest plot
  # remains readable when scaled to fit a screen / page.
  p +
    theme(
      axis.text.y  = element_text(size = FIG_PT$text * 46 / 34),
      axis.text.x  = element_text(size = FIG_PT$text * 40 / 34),
      axis.title   = element_text(size = FIG_PT$title * 52 / 40),
      strip.text   = element_text(size = FIG_PT$strip * 48 / 34, face = "bold")
    )
}

# -- Data Loading -------------------------------------------------------------

load_factor_data <- function(hs_files, mm_files, primary_key) {
  load_organism_factors <- function(files, organism_name) {
    rows <- list()

    for (fp in files) {
      if (!file.exists(fp)) {
        message("  Warning: File not found: ", fp)
        next
      }
      fct <- extract_factor_from_path(fp)
      if (!is.na(fct)) fct <- canonical_factor(fct)
      if (is.na(fct)) {
        message("  Warning: Could not extract factor name from: ", fp)
        next
      }

      df <- read_tsv(fp, show_col_types = FALSE)
      df <- filter_key(df, primary_key)
      if (nrow(df) == 0) {
        message("  Warning: No data for key=", primary_key, " in: ", fp)
        next
      }

      # Identify the primary factor column (non-standard columns)
      standard_cols <- c("response", "SE", "df", "asymp.LCL", "asymp.UCL", "key")
      factor_cols   <- setdiff(colnames(df), standard_cols)
      if (length(factor_cols) == 0) next
      primary_col <- factor_cols[1]

      # Human sex has a disease_state interaction column: average by sex level
      if (fct == "sex" && "disease_state" %in% colnames(df)) {
        df <- df %>%
          group_by(!!sym(primary_col)) %>%
          summarise(
            response  = mean(response, na.rm = TRUE),
            `asymp.LCL` = mean(`asymp.LCL`, na.rm = TRUE),
            `asymp.UCL` = mean(`asymp.UCL`, na.rm = TRUE),
            .groups = "drop"
          )
      }

      # Standardize schema: (level, response, asymp.LCL, asymp.UCL)
      df <- df %>%
        select(level = !!sym(primary_col), response, `asymp.LCL`, `asymp.UCL`) %>%
        mutate(level = as.character(level)) %>%
        # Replace empty string (MM sex baseline = female)
        mutate(level = if_else(level == "", "female", level)) %>%
        # Drop uninformative levels
        filter(!tolower(level) %in% c("none", "nan", "na")) %>%
        mutate(
          level       = str_to_title(str_replace_all(level, "_", " ")),
          factor_name = fct,
          organism    = organism_name
        ) %>%
        mutate(level = case_when(
          factor_name == "region_match" & level == "True"  ~ "Same region",
          factor_name == "region_match" & level == "False" ~ "Different region",
          TRUE ~ level
        ))

      if (nrow(df) == 0) next
      rows[[length(rows) + 1]] <- df
      message("  Loaded ", fct, " (", organism_name, "): ", nrow(df), " levels")
    }

    bind_rows(rows)
  }

  hs_data <- load_organism_factors(hs_files, "Human")
  mm_data <- load_organism_factors(mm_files, "Mouse")
  bind_rows(hs_data, mm_data)
}

load_reference_significance <- function(hs_file, mm_file, primary_key) {
  # Accepts methods: scvi, scvi_rf, scvi_knn, seurat
  method_alt <- "(scvi_rf|scvi_knn|scvi|seurat)"
  pat_no_paren <- paste0("^(.+) ", method_alt, " / (.+) ", method_alt, "$")
  pat_parens   <- paste0("^\\((.+) ", method_alt, "\\) / \\((.+) ", method_alt, "\\)$")

  parse_contrast <- function(contrast) {
    m <- regmatches(contrast, regexec(pat_parens, contrast, perl = TRUE))[[1]]
    if (length(m) < 5) {
      m <- regmatches(contrast, regexec(pat_no_paren, contrast, perl = TRUE))[[1]]
    }
    if (length(m) < 5) return(c(NA_character_, NA_character_, NA_character_, NA_character_))
    c(trimws(m[2]), m[3], trimws(m[4]), m[5])
  }

  rows <- list()
  for (item in list(list(fp = hs_file, org = "Human"),
                    list(fp = mm_file, org = "Mouse"))) {
    fp <- item$fp; org <- item$org
    if (is.null(fp) || !file.exists(fp)) {
      message("  Note: no reference significance file for ", org)
      next
    }
    df <- read_tsv(fp, show_col_types = FALSE) %>%
      filter(key == primary_key)
    if (nrow(df) == 0) next

    parsed <- t(vapply(df$contrast, parse_contrast, character(4L)))
    df <- df %>%
      mutate(
        ref1     = parsed[, 1],
        method1  = parsed[, 2],
        ref2     = parsed[, 3],
        method2  = parsed[, 4],
        organism = org,
        sig      = sig_stars(p.value)
      ) %>%
      filter(!is.na(ref1), !is.na(ref2), ref1 == ref2, method1 != method2) %>%
      mutate(reference = ref1) %>%
      select(reference, method1, method2, organism, p_value = p.value, sig)
    if (nrow(df) == 0) next
    rows[[length(rows) + 1]] <- df
    message("  Loaded reference sig (", org, "): ", nrow(df), " within-ref method contrasts")
  }
  bind_rows(rows)
}

load_factor_significance <- function(hs_files, mm_files, primary_key) {
  # Normalise a raw contrast level name to match the plot row labels
  normalize_level <- function(raw, factor_name) {
    raw <- trimws(raw)
    if (!nzchar(raw)) raw <- "female"               # empty string = female (mouse sex baseline)
    raw <- sub("^subsample_ref", "", raw)            # strip numeric-prefix for subsample_ref
    if (factor_name == "sex") raw <- strsplit(raw, " ")[[1]][1]  # strip disease_state suffix (human sex)
    out <- str_to_title(str_replace_all(raw, "_", " "))
    if (factor_name == "region_match") {
      out <- dplyr::recode(out, "True" = "Same region", "False" = "Different region")
    }
    out
  }

  load_org_contrasts <- function(files, organism_name) {
    rows <- list()
    for (fp in files) {
      if (!file.exists(fp)) next
      base <- basename(fp)
      m <- regmatches(base, regexec("(.+)_emmeans_estimates\\.tsv", base))
      if (length(m[[1]]) < 2) next
      fct <- canonical_factor(m[[1]][2])

      df <- read_tsv(fp, show_col_types = FALSE) %>% filter(key == primary_key)
      if (nrow(df) == 0) next

      # Human sex: keep only the sex-within-disease contrast (contains both female and male)
      if (fct == "sex" && organism_name == "Human") {
        df <- df %>% filter(
          grepl("female", contrast, ignore.case = TRUE),
          grepl("male",   contrast, ignore.case = TRUE)
        )
      }
      if (nrow(df) == 0) next

      df <- df %>%
        mutate(
          raw1        = trimws(sub(" / .+$", "", contrast)),
          raw2        = trimws(sub("^.+ / ", "", contrast)),
          level1      = vapply(raw1, normalize_level, character(1L), factor_name = fct),
          level2      = vapply(raw2, normalize_level, character(1L), factor_name = fct),
          factor_name = fct,
          organism    = organism_name,
          sig         = sig_stars(p.value)
        ) %>%
        select(factor_name, organism, level1, level2, p_value = p.value, sig)

      rows[[length(rows) + 1]] <- df
    }
    bind_rows(rows)
  }

  bind_rows(
    load_org_contrasts(hs_files, "Human"),
    load_org_contrasts(mm_files, "Mouse")
  )
}

# -- CLI Arguments ------------------------------------------------------------

DEFAULT_HS_DIR <- paste0(
  "2024-07-01/homo_sapiens_three_classifier/100/dataset_id/SCT/gap_false/aggregated_models/",
  "macro_f1_~_reference_+_method_+_cutoff_+_subsample_ref_+_disease_state_+_sex_+_region_match_",
  "+_method:cutoff_+_reference:method/files"
)
DEFAULT_MM_DIR <- paste0(
  "2024-07-01/mus_musculus_census_map_fixes/100/dataset_id/SCT/gap_false/aggregated_models/",
  "macro_f1_~_reference_+_method_+_cutoff_+_subsample_ref_+_treatment_state_+_method:cutoff_+_",
  "reference:method/files"
)
DEFAULT_HS_SAMPLES <-
  "2024-07-01/homo_sapiens_three_classifier/100/dataset_id/SCT/gap_false/aggregated_results/files/sample_results.tsv.gz"
DEFAULT_MM_SAMPLES <-
  "2024-07-01/mus_musculus_census_map_fixes/100/dataset_id/SCT/gap_false/aggregated_results/files/sample_results.tsv.gz"

split_paths <- function(x) {
  if (is.null(x) || !nzchar(trimws(x))) return(character(0))
  strsplit(trimws(x), "\\s+")[[1]]
}

# Returns list(mode, orgs = list(Human = spec, Mouse = spec), primary_key, outdir, prefix, methods)
# where spec holds the file paths for one organism.
parse_args_cli <- function() {
  p <- ArgumentParser(description = "Combined / per-organism publication figures")

  p$add_argument("--organism", default = NULL,
                 help = "homo_sapiens or mus_musculus: single-organism composite mode (explicit files below). Omit for two-organism panel mode.")
  # Single-organism mode inputs
  p$add_argument("--cutoff_effects",    default = NULL)
  p$add_argument("--reference_emmeans", default = NULL)
  p$add_argument("--method_emmeans",    default = NULL)
  p$add_argument("--factor_emmeans",    default = "",
                 help = "Space-separated *_emmeans_summary.tsv paths")
  p$add_argument("--model_coefs",       default = NULL)
  # Two-organism mode inputs
  p$add_argument("--hs_model_dir", default = DEFAULT_HS_DIR,
                 help = "Path to HS aggregated_models/.../files directory")
  p$add_argument("--mm_model_dir", default = DEFAULT_MM_DIR,
                 help = "Path to MM aggregated_models/.../files directory")
  p$add_argument("--hs_sample_results", default = DEFAULT_HS_SAMPLES,
                 help = "HS sample_results.tsv.gz (optional; raw data overlays)")
  p$add_argument("--mm_sample_results", default = DEFAULT_MM_SAMPLES,
                 help = "MM sample_results.tsv.gz (optional; raw data overlays)")
  p$add_argument("--hs_factors", nargs = "+",
                 default = c("disease_state", "sex", "region_match"),
                 help = "Factor names for human Panel C (files derived from --hs_model_dir)")
  p$add_argument("--mm_factors", nargs = "+", default = c("treatment"),
                 help = "Factor names for mouse Panel C (files derived from --mm_model_dir)")
  p$add_argument("--primary_key",   default = "subclass")
  p$add_argument("--outdir",        default = "combined_orgs/knn")
  p$add_argument("--output_prefix", default = "combined_figure")
  p$add_argument("--print", action = "store_true",
                 help = "With --composite: draw the composite at print size (183 mm wide, text >= 10 pt, axis titles 12 pt) instead of the large-format layout")
  p$add_argument("--composite", action = "store_true",
                 help = "Two-organism mode: also write one <prefix>_combined.png (A | B | C | E on top, D faceted by organism below)")
  p$add_argument("--methods", nargs = "+", default = NULL,
                 help = "Methods in the legend. Default: scvi_rf scvi_knn seurat (two-organism mode); methods present in the data (single-organism mode)")

  a <- p$parse_args()

  from_dir <- function(dir, factors) {
    list(
      cutoff     = file.path(dir, "method_cutoff_effects.tsv"),
      reference  = file.path(dir, "reference_method_emmeans_summary.tsv"),
      method     = file.path(dir, "method_emmeans_summary.tsv"),
      factors    = file.path(dir, paste0(factors, "_emmeans_summary.tsv")),
      factor_est = file.path(dir, paste0(factors, "_emmeans_estimates.tsv")),
      ref_est    = file.path(dir, "reference_method_emmeans_estimates.tsv"),
      coefs      = file.path(dir, "model_coefs.tsv")
    )
  }

  if (is.null(a$organism)) {
    hs <- from_dir(a$hs_model_dir, a$hs_factors); hs$samples <- a$hs_sample_results
    mm <- from_dir(a$mm_model_dir, a$mm_factors); mm$samples <- a$mm_sample_results
    orgs <- list(Human = hs, Mouse = mm)
    methods <- if (is.null(a$methods)) c("scvi_rf", "scvi_knn", "seurat") else a$methods
  } else {
    label <- c(homo_sapiens = "Human", mus_musculus = "Mouse")[a$organism]
    if (is.na(label)) stop("--organism must be homo_sapiens or mus_musculus")
    fac <- split_paths(a$factor_emmeans)
    ref <- a$reference_emmeans
    spec <- list(
      cutoff     = a$cutoff_effects,
      reference  = ref,
      method     = a$method_emmeans,
      factors    = fac,
      # Estimates (significance brackets) are used when they sit next to the summaries
      factor_est = sub("_emmeans_summary\\.tsv$", "_emmeans_estimates.tsv", fac),
      ref_est    = if (is.null(ref)) NULL else sub("_emmeans_summary\\.tsv$", "_emmeans_estimates.tsv", ref),
      coefs      = a$model_coefs,
      samples    = NULL
    )
    orgs <- setNames(list(spec), label)
    methods <- a$methods
  }

  list(
    mode        = if (is.null(a$organism)) "both" else "single",
    orgs        = orgs,
    primary_key = a$primary_key,
    outdir      = a$outdir,
    prefix      = a$output_prefix,
    methods     = methods,
    composite   = isTRUE(a$composite),
    print       = isTRUE(a$print)
  )
}

# -- Composite layout ---------------------------------------------------------

# A | B | C | E on top, D below, one shared legend collected from panel A.
assemble_composite <- function(p_a, p_b, p_c, p_e, p_d) {
  # Only panel A shows its legend; patchwork collects it above the figure.
  none <- theme(legend.position = "none")
  p_a <- p_a + theme(legend.position = "top") +
    guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2),
           shape = guide_legend(order = 2))
  top <- if (!is.null(p_e)) {
    (p_a | p_b + none | p_c + none | p_e + none) + plot_layout(widths = c(1, 1, 2, 1.2))
  } else {
    (p_a | p_b + none | p_c + none) + plot_layout(widths = c(1, 1, 2))
  }
  tags <- if (!is.null(p_e)) c("A", "B", "C", "E", "D") else c("A", "B", "C", "D")
  (top / (p_d + none)) +
    plot_layout(heights = c(1, 1.1), guides = "collect") +
    plot_annotation(tag_levels = list(tags),
                    theme = theme(legend.position = "top")) &
    theme(legend.text  = element_text(size = 36),
          legend.title = element_text(size = 40),
          plot.tag     = element_text(size = 48, face = "bold"))
}

# Print-size composite (183 mm wide, Figure 4 standard): one legend line on top,
# A cutoff | B taxonomy | C effect sizes, then D covariates | E references (human
# and mouse stacked). Text >= 10 pt,
# axis titles 12 pt, tags 14 pt; C and D are zoomed to the estimates.
assemble_print <- function(p_a, p_b, p_c, p_e, p_d) {
  leg <- theme(legend.position = "top", legend.box = "horizontal",
               legend.justification = "left", legend.margin = margin(0, 6, 0, 0),
               legend.text = element_text(size = FIG_PT$text),
               legend.title = element_text(size = FIG_PT$text, face = "bold"),
               legend.key.width = unit(9, "mm"), legend.spacing.x = unit(1.5, "mm"))
  p_a <- p_a +
    scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75), labels = c("0", "0.25", "0.5", "0.75")) +
    labs(x = "Threshold", y = "Estimated F1") +
    guides(colour   = guide_legend(order = 1, nrow = 1,
                                   override.aes = list(linewidth = 1, linetype = "solid", shape = NA)),
           linetype = guide_legend(order = 2, nrow = 1, override.aes = list(linewidth = 0.7, colour = "black")),
           shape    = guide_legend(order = 2, nrow = 1, override.aes = list(size = 1.5, colour = "black"))) +
    leg
  p_b <- p_b + labs(x = "Taxonomy level", y = "Estimated F1") +
    scale_x_discrete(labels = c(subclass = "Subclass", class = "Class",
                                family = "Family", global = "Global")) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))
  p_c <- p_c + labs(x = "Estimated F1")
  p_d <- p_d + labs(x = "Estimated F1", y = NULL) +
    theme(axis.text.y = element_text(size = FIG_PT$text, colour = "black"),
          axis.text.x = element_text(size = FIG_PT$text, colour = "black"),
          axis.title  = element_text(size = FIG_PT$title),
          strip.text  = element_text(size = FIG_PT$text, face = "bold"),
          strip.background = element_rect(fill = "grey92", colour = NA),
          panel.spacing.y = unit(2, "mm"))
  p_e <- p_e + labs(x = "Effect size (logit)") +
    scale_x_continuous(breaks = c(0, 0.4, 0.8), expand = expansion(mult = c(0, 0.08)))
  th <- theme(plot.margin = margin(2, 10, 2, 2),
              plot.tag    = element_text(size = FIG_PT$tag, face = "bold"))
  none <- guides(colour = "none", linetype = "none", shape = "none")
  tag <- function(p, t) p + labs(tag = t) + th
  p_a <- p_a + theme(plot.margin = margin(2, 9, 2, 2))
  # tags follow reading order: effect sizes are C, covariates D, references E
  top <- (tag(p_a, "A") | tag(p_b, "B") + none | tag(p_e, "C") + none) +
    plot_layout(widths = c(1, 1, 1.05), guides = "collect") & leg
  bottom <- (tag(p_c, "D") + none | tag(p_d, "E") + none) + plot_layout(widths = c(1, 1.05))
  wrap_elements(full = top) / wrap_elements(full = bottom) +
    plot_layout(heights = c(1, 1.75))
}

# -- Main ---------------------------------------------------------------------

read_org <- function(path, label, pk, key_filter = TRUE) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  df <- read_tsv(path, show_col_types = FALSE)
  if (key_filter) df <- filter_key(df, pk)
  mutate(df, organism = label)
}

load_raw <- function(path, organism_label, pk) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  df <- read_tsv(path, show_col_types = FALSE, col_types = cols(.default = col_character()))
  if ("key" %in% colnames(df)) df <- df %>% filter(key == pk)
  # Filter to cutoff=0 (reference configuration for emmeans)
  if ("cutoff" %in% colnames(df)) df <- df %>% filter(as.numeric(cutoff) == 0)
  keep_cols <- intersect(
    c("macro_f1", "reference", "method", "key",
      "disease_state", "treatment_state", "treatment", "sex",
      "region_match", "subsample_ref"),
    colnames(df)
  )
  df %>%
    select(all_of(keep_cols)) %>%
    mutate(macro_f1 = as.numeric(macro_f1), organism = organism_label)
}

main <- function() {
  args <- parse_args_cli()
  dir.create(args$outdir, recursive = TRUE, showWarnings = FALSE)
  pk   <- args$primary_key
  orgs <- args$orgs

  message("Loading data (key=", pk, ")...")

  cutoff_data    <- bind_rows(lapply(names(orgs), function(o) read_org(orgs[[o]]$cutoff, o, pk)))
  taxonomy_data  <- bind_rows(lapply(names(orgs), function(o) read_org(orgs[[o]]$method, o, pk, key_filter = FALSE)))
  reference_data <- bind_rows(lapply(names(orgs), function(o) read_org(orgs[[o]]$reference, o, pk)))
  if (nrow(reference_data) == 0) stop("No reference emmeans found; cannot build panel D")
  message("  Cutoff rows: ", nrow(cutoff_data), "; taxonomy rows: ", nrow(taxonomy_data),
          "; reference rows: ", nrow(reference_data))

  # Methods: explicit, else those present in the data
  methods <- args$methods
  if (is.null(methods)) {
    methods <- names(METHOD_NAMES)[names(METHOD_NAMES) %in% unique(c(
      cutoff_data$method, taxonomy_data$method, reference_data$method))]
  }
  missing_methods <- setdiff(methods, names(METHOD_NAMES))
  if (length(missing_methods) > 0) {
    stop("Unknown method(s): ", paste(missing_methods, collapse = ", "),
         ". Known: ", paste(names(METHOD_NAMES), collapse = ", "))
  }
  METHOD_NAMES     <<- METHOD_NAMES[methods]
  METHOD_COLORS    <<- METHOD_COLORS[methods]

  # Raw sample results for the boxplot overlay (two-organism mode only)
  raw_data <- bind_rows(lapply(names(orgs), function(o) load_raw(orgs[[o]]$samples, o, pk)))
  if (nrow(raw_data) == 0) raw_data <- NULL else message("  Raw sample data: ", nrow(raw_data), " rows")

  message("Loading factor emmeans and significance (key=", pk, ")...")
  fac_files <- function(o) if (o %in% names(orgs)) orgs[[o]]$factors else character(0)
  fac_est   <- function(o) if (o %in% names(orgs)) orgs[[o]]$factor_est else character(0)
  factor_data <- load_factor_data(fac_files("Human"), fac_files("Mouse"), pk)
  factor_sig  <- load_factor_significance(fac_est("Human"), fac_est("Mouse"), pk)
  ref_sig     <- load_reference_significance(orgs$Human$ref_est, orgs$Mouse$ref_est, pk)
  message("  Factor rows: ", nrow(factor_data), "; factor sig: ", nrow(factor_sig),
          "; reference sig: ", nrow(ref_sig))

  # -- Build panels -----------------------------------------------------------
  if (args$print) {
    FIG_PT     <<- list(text = 10, title = 12, strip = 10, tag = 14, geom = 0.5)
    PRINT_MODE <<- TRUE
  }
  message("\nCreating panels...")
  p_a <- create_panel_a(cutoff_data)
  p_b <- create_panel_b(taxonomy_data)
  p_c <- create_panel_c(factor_data, factor_sig, raw_data = raw_data)
  p_e <- create_panel_e(orgs$Human$coefs, orgs$Mouse$coefs, pk)

  save_png <- function(p, path, width, height, dpi = 300) {
    message("Saving ", path, " ...")
    ggsave(path, p, width = width, height = height, dpi = dpi, bg = "white",
           limitsize = FALSE)
  }

  if (args$mode == "both") {
    p_d_human <- create_panel_d(reference_data, ref_sig, raw_data = raw_data,
                                organism_filter = "Human")
    p_d_mouse <- create_panel_d(reference_data, ref_sig, raw_data = raw_data,
                                organism_filter = "Mouse")
    if (!args$print) {   # per-panel PNGs only in the large format
      panel_path <- function(suffix) file.path(args$outdir, paste0(args$prefix, "_", suffix, ".png"))
      save_png(p_a, panel_path("panel_A_cutoff"),   13, 9)
      save_png(p_b, panel_path("panel_B_taxonomy"), 13, 12)
      save_png(p_c, panel_path("panel_C_factors"),  21, 18)
      save_png(p_d_human, panel_path("panel_D_reference_human"), 34, 40)
      save_png(p_d_mouse, panel_path("panel_D_reference_mouse"), 24, 16)
      if (!is.null(p_e)) save_png(p_e, panel_path("panel_E_variance"), 14, 10)
      save_png(make_legend_plot(), file.path(args$outdir, paste0(args$prefix, "_legend.png")), 12, 8)
    }
    if (args$composite) {
      p_d <- create_panel_d(reference_data, ref_sig, raw_data = raw_data)
      if (args$print) {
        save_png(assemble_print(p_a, p_b, p_c, p_e, p_d),
                 file.path(args$outdir, paste0(args$prefix, "_combined.png")),
                 width = 183 / 25.4, height = 8.4, dpi = 600)
        # Input hashes for the composite
        ins <- unique(unlist(lapply(orgs, function(o) c(o$cutoff, o$reference, o$method,
                                                         o$factors, o$factor_est, o$ref_est,
                                                         o$coefs))))
        ins <- c(ins[file.exists(ins)], PALETTE_TSV)
        jsonlite::write_json(list(
          script = "bin/plot_combined_figures.R --composite --print",
          git_commit = tryCatch(system("git rev-parse HEAD", intern = TRUE), error = function(e) NA),
          run_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
          data_version = "census 2024-07-01",
          inputs = setNames(lapply(ins, function(f) list(
            sha256 = digest::digest(file = f, algo = "sha256"), mtime = format(file.mtime(f)))), ins)
        ), file.path(args$outdir, paste0("manifest_", args$prefix, ".json")),
        auto_unbox = TRUE, pretty = TRUE)
      } else {
        save_png(assemble_composite(p_a, p_b, p_c, p_e, p_d),
                 file.path(args$outdir, paste0(args$prefix, "_combined.png")),
                 width = 52, height = 40, dpi = 150)
      }
    }
    message("Done! Panels saved to ", args$outdir)
  } else {
    # Single-organism composite: A | B | C | E on top, D below, one shared legend.
    p_d <- create_panel_d(reference_data, ref_sig, raw_data = raw_data)
    combined <- assemble_composite(p_a, p_b, p_c, p_e, p_d)
    save_png(combined, file.path(args$outdir, paste0(args$prefix, "_combined.png")),
             width = 64, height = 34, dpi = 150)
    message("Done!")
  }
}

main()
