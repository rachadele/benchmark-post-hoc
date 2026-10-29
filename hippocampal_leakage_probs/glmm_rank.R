#!/usr/bin/env Rscript
# GLMM-style ranking of classifiers and reference subsample sizes on family-level macro F1, under no-split and split.
# Same model as evaluation_summary.nf (bin/model_performance_aggregated.R, mouse): ordered beta glmmTMB,
# macro_f1 ~ reference + method + cutoff + subsample_ref + treatment_state + method:cutoff + reference:method + (1 | study),
# emmeans on the response scale pinned at cutoff 0 (and subsample_ref 500 for method).
# Input: family_f1_per_query.tsv (analyze.py). Output: glmm_rank.tsv.
suppressPackageStartupMessages({library(glmmTMB); library(emmeans); library(dplyr)})
dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
df <- read.delim(file.path(dir, "family_f1_per_query.tsv"))
controls <- c("saline", "vehicle", "veh", "sham", "control", "none", "na", "nan")
base <- tolower(trimws(sapply(strsplit(as.character(df$treatment), " - "), `[`, 1)))
df$treatment_state <- ifelse(is.na(df$treatment) | base %in% controls, "no treatment", "treatment")
df <- df %>% filter(!is.na(macro_f1)) %>%
  mutate(across(c(reference, method, study, treatment_state), factor),
         cutoff = factor(cutoff), subsample_ref = factor(subsample_ref))
out <- list()
for (tax in c("nosplit", "split")) {
  d <- droplevels(filter(df, taxonomy == tax))
  m <- glmmTMB(macro_f1 ~ reference + method + cutoff + subsample_ref + treatment_state + method:cutoff + reference:method + (1 | study),
               data = d, family = ordbeta(), control = glmmTMBControl(optCtrl = list(iter.max = 2000, eval.max = 2000)))
  em <- as.data.frame(summary(emmeans(m, ~ method, at = list(cutoff = "0", subsample_ref = "500"), type = "response")))
  es <- as.data.frame(summary(emmeans(m, ~ subsample_ref, at = list(cutoff = "0"), type = "response")))
  er <- as.data.frame(summary(emmeans(m, ~ reference, at = list(cutoff = "0", subsample_ref = "500"), type = "response")))
  fmt <- function(e, factor_name) {
    e %>% rename(level = 1) %>% mutate(level = as.character(level), factor = factor_name, taxonomy = tax) %>%
      arrange(desc(response)) %>% mutate(rank = row_number()) %>%
      select(taxonomy, factor, level, rank, emmean_f1 = response, lower = asymp.LCL, upper = asymp.UCL)
  }
  out[[tax]] <- bind_rows(fmt(em, "method"), fmt(es, "subsample_ref"), fmt(er, "reference"))
  cat(tax, "n =", nrow(d), "logLik =", as.numeric(logLik(m)), "\n")
}
res <- bind_rows(out)
write.table(res, file.path(dir, "glmm_rank.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
print(res, digits = 3)
