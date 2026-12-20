# ============================================
# 0. Setup, libraries, and data
# ============================================
setwd("E:/PROBBREED/")
RIZ <- read.csv("RIZ.csv")
MyData <- RIZ

library(ProbBreed)
library(ggplot2)
library(rstan)
library(dplyr)
library(openxlsx)   # Excel export (no Java dependency)

n_env <- length(unique(MyData$Environment))
cat("Number of environments:", n_env, "\n")

# ============================================
# 1. Fit the two models (corrected res.het)
#    NOTE: iter increased to 5000 for better MCMC convergence
# ============================================
mod_hom <- bayes_met(
  data    = MyData,
  gen     = "Genotype",
  loc     = "Environment",
  repl    = "Rep",
  year    = NULL,          # single-year data: no year effect
  reg     = NULL,
  res.het = FALSE,         # homogeneous residual variance
  trait   = "RY",
  iter    = 5000,          # <-- increased from 4000
  cores   = 2,
  chains  = 4
)

mod_het <- bayes_met(
  data    = MyData,
  gen     = "Genotype",
  loc     = "Environment",
  repl    = "Rep",
  year    = NULL,
  reg     = NULL,
  res.het = TRUE,          # heterogeneous residual variance
  trait   = "RY",
  iter    = 5000,          # <-- increased from 4000
  cores   = 2,
  chains  = 4
)

# ============================================
# 2. Extract extr_outs (ppcheck lives inside)
# ============================================
outs_hom <- extr_outs(model = mod_hom, probs = c(0.05, 0.95), verbose = TRUE)
outs_het <- extr_outs(model = mod_het, probs = c(0.05, 0.95), verbose = TRUE)

# ============================================
# 3. Read ppcheck directly (no name guessing)
# ============================================
get_ppcheck_df <- function(outs, model_label) {
  
  pp <- outs$ppcheck
  if (is.null(pp)) stop("ppcheck is empty; check that extr_outs() ran successfully.")
  
  if (is.matrix(pp)) {
    vals <- as.numeric(pp[, 1]); nms <- rownames(pp)
  } else if (is.data.frame(pp)) {
    vals <- as.numeric(pp[[1]]); nms <- rownames(pp)
  } else {
    vals <- as.numeric(pp); nms <- names(pp)
  }
  
  cat("\n--- ppcheck row names (", model_label, ") ---\n")
  print(nms)
  
  data.frame(Model = model_label, Metric = nms, Value = vals,
             stringsAsFactors = FALSE)
}

pp_hom <- get_ppcheck_df(outs_hom, "Homogeneous")
pp_het <- get_ppcheck_df(outs_het, "Heterogeneous")

# ============================================
# 4. Reshape to wide format (one column per metric)
# ============================================
to_wide <- function(pp_df) {
  w <- pp_df %>%
    select(Metric, Value) %>%
    tibble::column_to_rownames("Metric") %>%
    t() %>%
    as.data.frame(stringsAsFactors = FALSE)
  rownames(w) <- NULL
  w
}

wide_hom <- to_wide(pp_hom); wide_hom$Model <- "Homogeneous"
wide_het <- to_wide(pp_het); wide_het$Model <- "Heterogeneous"

Model_Metrics_Wide <- bind_rows(wide_hom, wide_het) %>%
  select(Model, everything()) %>%
  mutate(across(-Model, ~ as.numeric(as.character(.))))

# ============================================
# 5. Quality control: confirm all 9 metrics, no NA
# ============================================
cat("\n========================================\n")
cat("Columns of Model_Metrics_Wide:\n"); print(names(Model_Metrics_Wide))
cat("\nNA count per column:\n"); print(colSums(is.na(Model_Metrics_Wide)))
cat("========================================\n")
print(Model_Metrics_Wide)

# ============================================
# 6. Variance-component diagnostics (optional, from stanfit)
# ============================================
get_stanfit <- function(mod) {
  if (inherits(mod, "stanfit")) return(mod)
  if (isS4(mod)) {
    for (nm in slotNames(mod)) {
      obj <- tryCatch(slot(mod, nm), error = function(e) NULL)
      if (inherits(obj, "stanfit")) return(obj)
    }
  }
  if (is.list(mod)) {
    for (nm in names(mod)) {
      if (inherits(mod[[nm]], "stanfit")) return(mod[[nm]])
    }
  }
  stop("No stanfit object found.")
}

fit_hom <- get_stanfit(mod_hom)
fit_het <- get_stanfit(mod_het)

sigma_pars <- paste0("sigma[", seq_len(n_env), "]")
pars_common <- c("s_r", "s_g", "s_l", "s_gl", "s_sigma", sigma_pars)

extract_diagnostics <- function(fit, pars, model_label) {
  all_pars <- names(rstan::summary(fit)$summary[, "mean"])
  pars_exist <- pars[pars %in% all_pars]
  if (length(pars_exist) == 0) return(NULL)
  
  s <- as.data.frame(rstan::summary(fit, pars = pars_exist,
                                    probs = c(0.025, 0.5, 0.975))$summary)
  s$Parameter <- rownames(s); s$Model <- model_label
  
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  n_draws <- sum(sapply(sp, nrow))
  s$ESS_N <- s$n_eff / n_draws
  
  out <- s[, c("Model", "Parameter", "mean", "sd",
               "2.5%", "50%", "97.5%", "Rhat", "n_eff", "ESS_N")]
  names(out) <- c("Model", "Parameter", "Mean", "SD",
                  "CrI_2.5%", "Median", "CrI_97.5%",
                  "Rhat", "ESS_abs", "ESS_N")
  out
}

diag_hom <- extract_diagnostics(fit_hom, pars_common, "Homogeneous")
diag_het <- extract_diagnostics(fit_het, pars_common, "Heterogeneous")
diagnostics_table <- bind_rows(diag_hom, diag_het)

# ============================================
# 7. Excel export (multi-sheet workbook)
# ============================================
wb <- createWorkbook()

# Sheet 1: model metrics (wide)
addWorksheet(wb, "Model_Metrics_Wide")
writeData(wb, "Model_Metrics_Wide", Model_Metrics_Wide)
freezePane(wb, "Model_Metrics_Wide", firstRow = TRUE)
setColWidths(wb, "Model_Metrics_Wide",
             cols = 1:ncol(Model_Metrics_Wide), widths = "auto")

# Sheet 2: raw ppcheck (long)
addWorksheet(wb, "ppcheck_Raw")
writeData(wb, "ppcheck_Raw", bind_rows(pp_hom, pp_het))

# Sheet 3: variance-component diagnostics
addWorksheet(wb, "Variance_Diagnostics")
writeData(wb, "Variance_Diagnostics", diagnostics_table)

# Sheet 4: run metadata
meta <- data.frame(
  Item  = c("Trait", "n_env", "iter", "chains", "n_genotype", "n_row"),
  Value = c("RY", n_env, 5000, 4,
            length(unique(MyData$Genotype)), nrow(MyData))
)
addWorksheet(wb, "Meta")
writeData(wb, "Meta", meta)

# Save workbook
xlsx_file <- "Model_Metrics_Wide_HomHet_1Year.xlsx"
saveWorkbook(wb, xlsx_file, overwrite = TRUE)

cat("\nExcel file saved:", file.path(getwd(), xlsx_file), "\n")

# ============================================
# 8. Plots (optional)
# ============================================
waic_col <- grep("WAIC", names(Model_Metrics_Wide), value = TRUE, ignore.case = TRUE)
rhat_col <- grep("Rhat", names(Model_Metrics_Wide), value = TRUE, ignore.case = TRUE)

if (length(waic_col) > 0) {
  p_waic <- ggplot(Model_Metrics_Wide,
                   aes(x = Model, y = .data[[waic_col[1]]], fill = Model)) +
    geom_col(width = 0.5) +
    geom_text(aes(label = round(.data[[waic_col[1]]], 2)), vjust = -0.5) +
    labs(title = "WAIC2 Comparison", x = NULL, y = waic_col[1]) +
    theme_classic(base_size = 13) + theme(legend.position = "none")
  print(p_waic)
  ggsave("Model_Metrics_WAIC2_1Year.pdf", p_waic, width = 7, height = 5, dpi = 600)
}

if (length(rhat_col) > 0) {
  p_rhat <- ggplot(Model_Metrics_Wide,
                   aes(x = Model, y = .data[[rhat_col[1]]], fill = Model)) +
    geom_col(width = 0.5) +
    geom_hline(yintercept = 1.01, linetype = "dashed", color = "red") +
    geom_text(aes(label = round(.data[[rhat_col[1]]], 4)), vjust = -0.5) +
    labs(title = "Mean Rhat Comparison", x = NULL, y = rhat_col[1]) +
    theme_classic(base_size = 13) + theme(legend.position = "none")
  print(p_rhat)
  ggsave("Model_Metrics_MeanRhat_1Year.pdf", p_rhat, width = 7, height = 5, dpi = 600)
}

cat("\nDone.\n")


# ============================================
# Complete script: plot ALL available ProbBreed probsup figures
# Single-year data | Landscape | Big-font theme
# FIX: pair_perfo within returns a list -> store first, then iterate
# iter = 5000
# ============================================
library(ProbBreed)
library(ggplot2)

# ============================================
# 1) Read data (single year)
# ============================================
setwd("E:/PROBBREED/")
RIZ <- read.csv("RIZ.csv")
MyData <- RIZ

cat("Rows:", nrow(MyData), "\n")
cat("Genotypes:", length(unique(MyData$Genotype)), "\n")
cat("Environments:", length(unique(MyData$Environment)), "\n")

# ============================================
# 2) Fit Bayesian model (single year -> year = NULL)
#    iter increased to 5000
# ============================================
mod <- bayes_met(
  data    = MyData,
  gen     = "Genotype",
  loc     = "Environment",
  repl    = "Rep",
  year    = NULL,
  reg     = NULL,
  res.het = FALSE,
  trait   = "RY",
  iter    = 5000,          # <-- increased from 4500
  cores   = 2,
  chains  = 4
)

if (!inherits(mod, "stanfit")) {
  stop("Fitted model is not a stanfit object.")
}

# ============================================
# 3) Extract outputs and compute probabilities
# ============================================
outs <- extr_outs(model = mod, probs = c(0.05, 0.95), verbose = TRUE)

results <- prob_sup(
  extr     = outs,
  int      = 0.2,
  increase = TRUE,
  save.df  = FALSE,
  verbose  = FALSE
)

# ============================================
# 4) Big-font theme
# ============================================
bold_theme_big <- function(base_size = 18, base_family = "serif") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      text = element_text(family = base_family, face = "bold", color = "black"),
      plot.title = element_text(size = base_size + 6, face = "bold",
                                hjust = 0.5, family = base_family,
                                margin = margin(b = 10)),
      plot.subtitle = element_text(size = base_size + 2, face = "bold",
                                   hjust = 0.5, family = base_family,
                                   margin = margin(b = 14)),
      axis.title = element_text(size = base_size + 4, face = "bold",
                                family = base_family),
      axis.text = element_text(size = base_size, face = "bold",
                               family = base_family, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                 size = base_size, face = "bold",
                                 family = base_family),
      axis.text.y = element_text(size = base_size, face = "bold",
                                 family = base_family),
      axis.line = element_line(color = "black", linewidth = 0.7),
      axis.ticks = element_line(color = "black", linewidth = 0.7),
      legend.title = element_text(size = base_size + 2, face = "bold",
                                  family = base_family),
      legend.text = element_text(size = base_size, face = "bold",
                                 family = base_family),
      legend.position = "right",
      legend.background = element_rect(fill = "white", color = "gray80",
                                       linewidth = 0.5),
      panel.grid.major = element_line(color = "gray90", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(18, 18, 18, 18)
    )
}

# ============================================
# 5) Collect ALL available plots into a named list
# ============================================
all_plots <- list()

# --- 1: HPD ---
all_plots[["01_HPD"]] <- plot(results, category = "hpd") +
  labs(title = "HPD: Genotypic Main Effects",
       subtitle = "Highest Posterior Density Intervals") +
  bold_theme_big()

# --- 2: perfo across ---
all_plots[["02_Perfo_Across"]] <- plot(results, category = "perfo",
                                       level = "across") +
  labs(title = "Superior Performance (Across)",
       subtitle = "Probability of Superior Performance") +
  bold_theme_big()

# --- 3: perfo within ---
all_plots[["03_Perfo_Within"]] <- plot(results, category = "perfo",
                                       level = "within") +
  labs(title = "Superior Performance (Within)",
       subtitle = "Within-Environment Performance Heatmap") +
  bold_theme_big()

# --- 4: stabi across ---
all_plots[["04_Stabi_Across"]] <- plot(results, category = "stabi") +
  labs(title = "Superior Stability (Across)",
       subtitle = "Probability of Superior Stability") +
  bold_theme_big()

# --- 5: pair_perfo across ---
all_plots[["05_PairPerfo_Across"]] <- plot(results, category = "pair_perfo",
                                           level = "across") +
  labs(title = "Pairwise Superior Performance (Across)",
       subtitle = "Pr(x-axis genotype superior to y-axis)") +
  bold_theme_big()

# --- 6: pair_perfo within ---
# CRITICAL FIX: this returns a LIST of heatmaps (one per environment).
# ProbBreed forbids plotting them all at once; store first, then iterate.
ppw_list <- plot(results, category = "pair_perfo", level = "within")

if (is.list(ppw_list)) {
  for (i in seq_along(ppw_list)) {
    all_plots[[paste0("06_PairPerfo_Within_", i)]] <- ppw_list[[i]] +
      labs(title = paste0("Pairwise Performance Within (Env ", i, ")"),
           subtitle = "Within-Environment Pairwise Probability") +
      bold_theme_big()
  }
} else {
  all_plots[["06_PairPerfo_Within"]] <- ppw_list +
    labs(title = "Pairwise Performance Within",
         subtitle = "Within-Environment Pairwise Probability") +
    bold_theme_big()
}

# --- 7: pair_stabi across ---
all_plots[["07_PairStabi_Across"]] <- plot(results, category = "pair_stabi") +
  labs(title = "Pairwise Superior Stability",
       subtitle = "Pr(x-axis genotype more stable than y-axis)") +
  bold_theme_big()

# --- 8: joint ---
all_plots[["08_Joint"]] <- plot(results, category = "joint") +
  labs(title = "Joint Probability of Performance and Stability",
       subtitle = "Joint Probability") +
  bold_theme_big()

# ============================================
# 6) Print all plots ONE BY ONE
# ============================================
for (nm in names(all_plots)) {
  cat("\n--- Plot:", nm, "---\n")
  print(all_plots[[nm]])
}

# ============================================
# 7) Save all plots (Landscape 14 x 8 in, 600 dpi)
# ============================================
save_landscape <- function(plot_obj, filename_base) {
  ggsave(paste0(filename_base, ".pdf"), plot = plot_obj,
         width = 14, height = 8, dpi = 600)
  ggsave(paste0(filename_base, ".png"), plot = plot_obj,
         width = 14, height = 8, dpi = 600, bg = "white")
}

for (nm in names(all_plots)) {
  save_landscape(all_plots[[nm]], paste0("Fig_", nm, "_1Year_Landscape"))
}

# ============================================
# 8) Confirmation
# ============================================
cat("\n========================================\n")
cat("Total plots generated:", length(all_plots), "\n")
cat("iter = 5000\n")
cat("Files saved (each as .pdf and .png):\n")
for (nm in names(all_plots)) {
  cat("  Fig_", nm, "_1Year_Landscape\n", sep = "")
}
cat("Path: ", getwd(), "\n", sep = "")
cat("========================================\n")
