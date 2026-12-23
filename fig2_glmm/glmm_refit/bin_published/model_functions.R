#library(multcomp)
library(patchwork)
`%||%` <- function(a, b) if (!is.null(a)) a else b

# Set global theme for background
theme <- theme_set(
  theme_bw(base_size = 45) +  # Base theme
    theme(
      plot.background = element_rect(fill = "white", color = NA),  # Plot background color
      panel.background = element_rect(fill = "white", color = NA), # Panel background color
      legend.background = element_rect(fill = "white", color = NA) # Legend background color

    )
)

plot_qq <- function(model, key_dir) {
  # Create a QQ plot using the DHARua package
  qq_residuals <- simulateResiduals(model, plot = FALSE)
  
  png(file.path(key_dir, "qq_plot.png"), width = 800, height = 800)
  plot(qq_residuals, quantreg = TRUE)
  dev.off()

  png(file.path(key_dir, "dispersion_plot.png"), width = 800, height = 800)
  testDispersion(qq_residuals,plot = TRUE)
  dev.off()

}


drop_single_level_terms <- function(formula, df) {
  formula_obj <- as.formula(formula)
  all_vars <- all.vars(formula_obj)
  outcome_var <- all_vars[1]

  single_level_vars <- character(0)
  for (var in all_vars[-1]) {
    if (var %in% colnames(df)) {
      col <- df[[var]]
      if (is.character(col) || is.factor(col)) {
        n_levels <- length(unique(col[!is.na(col)]))
        if (n_levels < 2) {
          single_level_vars <- c(single_level_vars, var)
          message("Dropping single-level variable from formula: ", var)
        }
      } else if (is.numeric(col)) {
        if (length(unique(col[!is.na(col)])) < 2) {
          single_level_vars <- c(single_level_vars, var)
          message("Dropping zero-variance numeric variable from formula: ", var)
        }
      }
    }
  }

  if (length(single_level_vars) == 0) return(formula)

  term_labels <- attr(terms(formula_obj), "term.labels")
  keep_terms <- term_labels[!sapply(term_labels, function(t) {
    any(sapply(single_level_vars, function(v) grepl(paste0("\\b", v, "\\b"), t)))
  })]

  if (length(keep_terms) == 0) return(paste(outcome_var, "~ 1"))
  paste(outcome_var, "~", paste(keep_terms, collapse = " + "))
}


run_beta_model <- function(df, formula, group_var = "study", type="weighted", mixed=TRUE) {
  formula <- drop_single_level_terms(formula, df)
  outcome_var <- all.vars(as.formula(formula))[1]

  if (mixed) {
    # add study as a random effect (intercept may vary)
    model_formula <- paste(formula, "+ (1 |", group_var, ")")
    nt <- 1L
  } else {
    # fixed-effects only beta regression (no random effect)
    model_formula <- formula
    nt <- 1L
  }

  # Ordered beta regression (Kubinec 2023, Political Analysis 31(4):519-536).
  # Handles F1 scores bounded [0,1] including exact 0s and 1s at boundaries,
  # which standard beta regression cannot model.
  model <- glmmTMB(as.formula(model_formula), data = df, family = ordbeta(),
              control=glmmTMBControl(parallel = nt, optCtrl = list(iter.max = 2000, eval.max = 2000)))

  # Extract coefficients and p-values
  summary_df <- tidy(model) %>%
    mutate(FDR = p.adjust(p.value, method = "fdr"))

  # Model fit statistics
  model_stats <- tibble(
    LogLik = logLik(model),
    AIC = AIC(model),
    BIC = BIC(model)
  )
  return(list(model = model, summary = summary_df, stats = model_stats, formula = model_formula))
}


run_emmeans_weighted <- function(model, key, cutoff_ref = 0, subsample_ref_emmeans = "500") {
  results <- list()

  # Global pin: factors held constant when estimating marginal means for any
  # other factor. When the target factor of an EMM call is itself in the pin,
  # drop it via at_for() so emmeans varies over its levels instead of pinning.
  pin <- list(cutoff = cutoff_ref)
  if ("subsample_ref" %in% colnames(model$frame)) {
    pin$subsample_ref <- subsample_ref_emmeans
  }
  at_for <- function(...) {
    targets <- c(...)
    pin[setdiff(names(pin), targets)]
  }

  # Estimate for reference * method (pin cutoff + subsample_ref)
  emm_reference_method <- emmeans(model, specs = ~ reference * method, at = at_for(), type = "response")
  results$reference_method_emmeans_summary <- as.data.frame(summary(emm_reference_method)) %>% mutate(key = key)
  results$reference_method_emmeans_estimates <- as.data.frame(pairs(emm_reference_method)) %>% mutate(key = key)

  # Estimate for method (pin cutoff + subsample_ref)
  emm_method <- emmeans(model, specs = ~ method, at = at_for(), type = "response")
  results$method_emmeans_summary <- as.data.frame(summary(emm_method)) %>% mutate(key = key)
  results$method_emmeans_estimates <- as.data.frame(pairs(emm_method)) %>% mutate(key = key)

  if ("subsample_ref" %in% colnames(model$frame)) {
    emm_subsample_ref <- emmeans(model, specs = ~ subsample_ref, at = at_for("subsample_ref"), type = "response")
    results$subsample_ref_emmeans_summary <- as.data.frame(summary(emm_subsample_ref)) %>% mutate(key = key)
    results$subsample_ref_emmeans_estimates <- as.data.frame(pairs(emm_subsample_ref)) %>% mutate(key = key)
  }

  if ("sex" %in% colnames(model$frame)) {
    emm_sex <- emmeans(model, specs = ~ sex, at = at_for(), type = "response")
    results$sex_emmeans_summary <- as.data.frame(summary(emm_sex)) %>% mutate(key = key)
    results$sex_emmeans_estimates <- as.data.frame(pairs(emm_sex)) %>% mutate(key = key)
  }

  if ("disease_state" %in% colnames(model$frame)) {
    emm_disease_state <- emmeans(model, specs = ~ disease_state, at = at_for(), type = "response")
    results$disease_state_emmeans_summary <- as.data.frame(summary(emm_disease_state)) %>% mutate(key = key)
    results$disease_state_emmeans_estimates <- as.data.frame(pairs(emm_disease_state)) %>% mutate(key = key)
  }

  if ("treatment_state" %in% colnames(model$frame)) {
    emm_treatment <- emmeans(model, specs = ~ treatment_state, at = at_for(), type = "response")
    results$treatment_emmeans_summary <- as.data.frame(summary(emm_treatment)) %>% mutate(key = key)
    results$treatment_emmeans_estimates <- as.data.frame(pairs(emm_treatment)) %>% mutate(key = key)
  }

  if ("region_match" %in% colnames(model$frame)) {
    emm_region_match <- emmeans(model, specs = ~ region_match, at = at_for(), type = "response")
    results$region_match_emmeans_summary <- as.data.frame(summary(emm_region_match)) %>% mutate(key = key)
    results$region_match_emmeans_estimates <- as.data.frame(pairs(emm_region_match)) %>% mutate(key = key)
  }

  results$summary_emmeans <- as.data.frame(summary(emmeans(model, type = "response", specs = ~1, at = at_for()))) %>% mutate(key = key)

  return(results)
}



run_and_store_model <- function(df, formula, fig_dir, key, type="label", group_var="study", mixed=TRUE, cutoff_ref=0, subsample_ref_emmeans="500", make_plots=TRUE) {
  all_results <- list()

  if (!dir.exists(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE)
  }

  # Run the beta model
  result <- run_beta_model(df, formula, group_var = group_var, type=type, mixed=mixed)

  # Extract model summary coefficients and add additional info
  model_summary_coefs <- result$summary
  model_summary_coefs$formula <- result$formula
  model_summary_coefs$key <- key
  model_summary_coefs$LogLik <- as.numeric(result$stats$LogLik)
  model_summary_coefs$AIC <- as.numeric(result$stats$AIC)
  model_summary_coefs$BIC <- as.numeric(result$stats$BIC)
  model <- result$model

  all_results$model_coefs <- model_summary_coefs

  if (make_plots) plot_qq(model, fig_dir)

  if (type == "weighted") {
    emmeans_results <- run_emmeans_weighted(model, key,
                                            cutoff_ref = cutoff_ref,
                                            subsample_ref_emmeans = subsample_ref_emmeans)
    all_results <- c(all_results, emmeans_results)

    if ("cutoff" %in% colnames(model$frame)) {
      cutoff_grid <- c(0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.5, 0.75)
      mc_at <- list(cutoff = if (is.factor(model$frame$cutoff)) as.character(cutoff_grid) else cutoff_grid)
      if ("subsample_ref" %in% colnames(model$frame)) {
        mc_at$subsample_ref <- subsample_ref_emmeans
      }
      emm_mc <- emmeans(model, specs = ~ method * cutoff,
                        at = mc_at,
                        type = "response")
      emm_mc_df <- as.data.frame(summary(emm_mc))
      names(emm_mc_df)[names(emm_mc_df) == "response"] <- "fit"
      names(emm_mc_df)[names(emm_mc_df) == "asymp.LCL"] <- "lower"
      names(emm_mc_df)[names(emm_mc_df) == "asymp.UCL"] <- "upper"
      all_results$method_cutoff_effects <- emm_mc_df %>% mutate(key = key)
    } else {
      message("Skipping cutoff sensitivity emmeans: cutoff was dropped from model (single value in data)")
    }

  }

  return(all_results)
}




