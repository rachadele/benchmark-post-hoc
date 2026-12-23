# Refit the Figure 2 ordered beta GLMM (subclass key) with a recoded region_match
# and/or a sample random effect. Preprocessing, formula, family, optimiser settings
# and emmeans pins are those of evaluation_summary.nf/bin/model_performance_aggregated.R
# (copied unchanged to bin_published/); model_functions.R is sourced from that copy and
# only run_beta_model is overridden, to append extra random-effect terms.
#
# Fits: H0 human published; H1 human recoded region_match; H2 = H1 + (1 | study:query);
#       M0 mouse published; M1 = M0 + (1 | study:query). "query" is the sample ID.
# Usage: Rscript refit.R --fit H2 --input <sample_results> --outdir fits/H2 --subsample_ref_emmeans 100 [--sample_frac 0.1]
# The published runs pinned subsample_ref at 100 (human, params.hs.cmc_only_relabel.json) and 500 (mouse).
suppressPackageStartupMessages({
  library(glmmTMB); library(dplyr); library(broom.mixed); library(argparse); library(readr)
  library(tidyr); library(ggplot2); library(stringr); library(DHARMa); library(emmeans); library(jsonlite)
})
SCRIPT_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(SCRIPT_DIR, "bin_published", "model_functions.R"))

p <- ArgumentParser()
p$add_argument("--fit", required = TRUE, choices = c("H0", "H1", "H2", "M0", "M1"))
p$add_argument("--input", required = TRUE)
p$add_argument("--outdir", required = TRUE)
p$add_argument("--recode_pairs", default = file.path(SCRIPT_DIR, "region_recode_pairs.tsv"))
p$add_argument("--recode_column", default = "pfc_as_dlpfc")
p$add_argument("--key", default = "subclass")
p$add_argument("--sample_frac", type = "double", default = 1)
p$add_argument("--seed", type = "integer", default = 1)
p$add_argument("--emmeans_cutoff", default = "0")
p$add_argument("--subsample_ref_emmeans", default = "500")
a <- p$parse_args()
dir.create(file.path(a$outdir, "files"), recursive = TRUE, showWarnings = FALSE)

# ---- preprocessing: identical to model_performance_aggregated.R ----
d <- as.data.frame(read_tsv(a$input, show_col_types = FALSE))
char_cols <- vapply(d, is.character, logical(1))
d[char_cols] <- lapply(d[char_cols], function(x) { x[is.na(x)] <- "None"; x })
d$macro_f1 <- as.numeric(d$macro_f1)
d <- d[!is.na(d$macro_f1), ]
d <- droplevels(d)
d$cutoff <- factor(d$cutoff)
organism <- unique(d$organism)[1]
f <- c("reference", "method", "cutoff", "subsample_ref")
all_factors <- if (organism == "homo_sapiens") c(f, "disease_state", "sex", "region_match") else c(f, "treatment_state")
formula <- paste("macro_f1 ~", paste(c(all_factors, "method:cutoff", "reference:method"), collapse = " + "))
d$subsample_ref <- factor(d$subsample_ref, levels = c("500", "100", "50"))
d <- d[d$key == a$key, ]
d$method <- factor(d$method, levels = c("seurat", "scvi_rf", "scvi_knn"))
stopifnot((organism == "homo_sapiens") == (a$fit %in% c("H0", "H1", "H2")))

# ---- recode region_match (H1, H2) ----
recode_info <- NULL
if (a$fit %in% c("H1", "H2")) {
  rp <- read_tsv(a$recode_pairs, show_col_types = FALSE, col_types = cols(.default = "c"))
  rp$new <- as.logical(rp[[a$recode_column]])
  n0 <- nrow(d)
  d <- left_join(d, rp[, c("study", "reference", "new")], by = c("study", "reference"))
  stopifnot(nrow(d) == n0, !any(is.na(d$new)))
  recode_info <- list(column = a$recode_column, pairs_true = sum(rp$new), pairs = nrow(rp),
                      rows_true_before = sum(d$region_match), rows_true_after = sum(d$new),
                      studies_true_after = length(unique(d$study[d$new])))
  d$region_match <- d$new; d$new <- NULL
}

# ---- optional sample subset (pilot): sample_frac of samples within each study ----
if (a$sample_frac < 1) {
  set.seed(a$seed)
  keep <- d %>% distinct(study, query) %>% group_by(study) %>%
    slice_sample(prop = a$sample_frac) %>% ungroup()
  miss <- setdiff(unique(d$study), keep$study)   # keep at least one sample per study
  if (length(miss)) keep <- bind_rows(keep, d %>% distinct(study, query) %>% filter(study %in% miss) %>%
                                        group_by(study) %>% slice_sample(n = 1) %>% ungroup())
  d <- semi_join(d, keep, by = c("study", "query"))
}
d <- droplevels(d)

# ---- override: append sample random intercept for H2/M1 ----
EXTRA_RE <- if (a$fit %in% c("H2", "M1")) " + (1 | study:query)" else ""
run_beta_model <- function(df, formula, group_var = "study", type = "weighted", mixed = TRUE) {
  formula <- drop_single_level_terms(formula, df)
  model_formula <- paste0(paste(formula, "+ (1 |", group_var, ")"), EXTRA_RE)
  model <- glmmTMB(as.formula(model_formula), data = df, family = ordbeta(),
                   control = glmmTMBControl(parallel = 1L, optCtrl = list(iter.max = 2000, eval.max = 2000)))
  summary_df <- tidy(model) %>% mutate(FDR = p.adjust(p.value, method = "fdr"))
  model_stats <- tibble(LogLik = logLik(model), AIC = AIC(model), BIC = BIC(model))
  FIT <<- model
  list(model = model, summary = summary_df, stats = model_stats, formula = model_formula)
}

t0 <- Sys.time()
res <- run_and_store_model(d, formula, fig_dir = file.path(a$outdir, "figures", a$key), key = a$key,
                           type = "weighted", cutoff_ref = a$emmeans_cutoff,
                           subsample_ref_emmeans = a$subsample_ref_emmeans, make_plots = FALSE)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
for (n in names(res)) write.table(res[[n]], file.path(a$outdir, "files", paste0(n, ".tsv")), sep = "\t", row.names = FALSE)

vc <- VarCorr(FIT)$cond
info <- list(fit = a$fit, input = normalizePath(a$input), key = a$key, organism = organism,
             formula = res$model_coefs$formula[1], rows = nrow(d), studies = length(unique(d$study)),
             samples = nrow(distinct(d, study, query)), sample_frac = a$sample_frac, seed = a$seed,
             seconds_fit_and_emmeans = secs, convergence = FIT$fit$convergence, message = FIT$fit$message,
             pdHess = FIT$sdr$pdHess, logLik = as.numeric(logLik(FIT)), AIC = AIC(FIT),
             re_sd = lapply(vc, function(m) as.numeric(attr(m, "stddev"))),
             recode = recode_info, glmmTMB = as.character(packageVersion("glmmTMB")),
             emmeans = as.character(packageVersion("emmeans")), R = R.version.string,
             finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
write_json(info, file.path(a$outdir, "fit_info.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
message("done ", a$fit, " in ", round(secs), " s; convergence ", FIT$fit$convergence, "; pdHess ", FIT$sdr$pdHess)
