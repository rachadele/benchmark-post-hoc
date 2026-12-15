library(glmmTMB)
library(dplyr)
library(broom.mixed)
library(multcomp)
library(argparse)
library(dplyr)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(gridExtra)
library(stringr)
library(DHARMa)
library(emmeans)
SCRIPT_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(SCRIPT_DIR, "model_functions.R"))
#library(multcomp)
# Set global theme for background
theme_set(
  theme_minimal(base_size =30 ) +  # Base theme
    theme(
      plot.background = element_rect(fill = "white", color = NA),  # Plot background color
      panel.background = element_rect(fill = "white", color = NA), # Panel background color
      legend.background = element_rect(fill = "white", color = NA) # Legend background color
    )
)

parser <- argparse::ArgumentParser()
parser$add_argument("--aggregated_f1_results", help = "Path to the aggregated F1 results file",
  required = TRUE)
parser$add_argument("--emmeans_cutoff", type = "double", default = 0,
  help = "Cutoff value at which to evaluate emmeans (default: 0)")
parser$add_argument("--subsample_ref_emmeans", help = "subsample_ref level used for emmeans evaluation",
  default="500")
parser$add_argument("--plot_keys", default = "subclass",
  help = "Comma-separated taxonomy keys that get QQ and dispersion diagnostic PNGs, or 'all'. Tables are written for every key.")
args <- parser$parse_args()
plot_keys <- strsplit(args$plot_keys, ",")[[1]]


# Reading the aggregated F1 results file
aggregated_f1_results <- as.data.frame(read_tsv(args$aggregated_f1_results, show_col_types = FALSE))
# Fill NA only for character columns (avoid coercing numeric responses)
char_cols <- vapply(aggregated_f1_results, is.character, logical(1))
aggregated_f1_results[char_cols] <- lapply(
  aggregated_f1_results[char_cols],
  function(x) {
    x[is.na(x)] <- "None"
    x
  }
)

# Ensure response is numeric and remove rows with NA
aggregated_f1_results$macro_f1 <- as.numeric(aggregated_f1_results$macro_f1)
aggregated_f1_results <- aggregated_f1_results[!is.na(aggregated_f1_results$macro_f1), ]
aggregated_f1_results <- droplevels(aggregated_f1_results)
aggregated_f1_results$cutoff <- factor(aggregated_f1_results$cutoff)  # cutoff as factor: effect is flat then drops, not linear
# Extract organism (assuming only one unique value in the 'organism' column)
organism <- unique(aggregated_f1_results$organism)[1]

# Defining factor names
factor_names <- c("reference", "method", "cutoff", "subsample_ref")



if (organism == "homo_sapiens") {
  all_factors = c(factor_names, "disease_state","sex","region_match")
  # Defining the formulas
  formulas <- list( 
    paste("macro_f1 ~", paste(c(all_factors, "method:cutoff", "reference:method"), collapse = " + "))
    )
} else if (organism == "mus_musculus") {
    # full interactive model
  all_factors <- c(factor_names, "treatment_state")
  formulas <- list(
    paste("macro_f1 ~", paste(c(all_factors, "method:cutoff", "reference:method"), collapse = " + "))

    
  )
}


aggregated_f1_results$subsample_ref <- aggregated_f1_results$subsample_ref %>% factor(levels = c("500","100","50"))

# Grouping the data by 'key' column and creating a list of data frames
df_list <- split(aggregated_f1_results, aggregated_f1_results$key)

# Initialize list to collect all results across keys
all_collected_results <- list()

for (df in df_list) {
  for (formula in formulas) {
    formula_dir <- formula %>% gsub(" ", "_", .)
    dir.create(formula_dir, showWarnings = FALSE, recursive = TRUE)

    df$method <- factor(df$method, levels = c("seurat", "scvi_rf", "scvi_knn"))
    key <- df$key[1]

    # Create figures directory for this key
    fig_dir <- file.path(formula_dir, "figures", key)
    dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

    # QQ and dispersion diagnostics only for plot_keys
    make_plots <- "all" %in% plot_keys || key %in% plot_keys

    # Skip model fitting for "global": ordbeta fits this key badly (DHARMa
    # dispersion/outlier tests significant, QQ plot badly off the diagonal),
    # unlike the other keys, so its emmeans estimates are unreliable artifacts.
    if (key != "global") {
      # Run model and get results
      key_results <- run_and_store_model(df, formula, fig_dir = fig_dir, key = key, type = "weighted",
                                         cutoff_ref = as.character(args$emmeans_cutoff),
                                         subsample_ref_emmeans = args$subsample_ref_emmeans,
                                         make_plots = make_plots)

      # Collect results by name
      for (result_name in names(key_results)) {
        if (is.null(all_collected_results[[result_name]])) {
          all_collected_results[[result_name]] <- list()
        }
        all_collected_results[[result_name]][[key]] <- key_results[[result_name]]
      }
    }
  }
}

# Combine and write results
files_dir <- file.path(formula_dir, "files")
dir.create(files_dir, showWarnings = FALSE, recursive = TRUE)

for (result_name in names(all_collected_results)) {
  combined_df <- bind_rows(all_collected_results[[result_name]])
  write.table(combined_df, file = file.path(files_dir, paste0(result_name, ".tsv")), sep = "\t", row.names = FALSE)
}
