# Permutation null on Rivanna for the two adulthood models adjusted for childhood SES:
#   adult_neigh_covar_child : adulthood neighborhood SES, covariate = childhood neighborhood SES
#   adult_ses_covar_child   : adulthood individual SES,   covariate = childhood individual SES
#
# HPC version of null_perm_covar_child_mean100_laptop.R: same data, seeds and computation,
# so permutation p gives the same value on the laptop and on Rivanna.
# Same design as null_perm_rivanna_all.R, covariate model only:
#   - SES is shuffled ONCE per permutation, seeded by the permutation number
#   - the same 100 90/10 splits as the main analysis are run on the shuffled data,
#     with lambda tuned by 10-fold CV within each training set
#   - the MEAN r across the 100 splits is stored as one null value per permutation
#
# Two modes:
#   OBSERVED_CHECK=1 : runs the UNSHUFFLED data through the same 100 splits and saves the
#                      observed mean r. It must match the main analysis for that model;
#                      if it does, the splits, sample and covariate handling all match.
#                      Submit with --array=1-2 (task 1 = adult_neigh, task 2 = adult_ses).
#   default          : permutations. Tasks 1-100 adult_neigh, 101-200 adult_ses with per_task = 10.

library(caret)
library(plyr)
library(dplyr)
library(glmnet)

################### OPTIONS #############################

root <- paste0("/scratch/", Sys.getenv("USER"), "/")   # input files sit directly here

n_perm   <- 1000   # permutations per model
per_task <- 10     # permutations per array task; 1 for a test job
n_iter   <- 100    # splits per permutation, same as the main analysis
ICCthr   <- 0.75

observed_check <- Sys.getenv("OBSERVED_CHECK", "0") == "1"
task_id        <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))

run_configs <- data.frame(
  name           = c("adult_neigh", "adult_ses"),
  behavvar_idx   = c(5, 6),
  covariate_idx  = c(1, 2),
  filter_var1    = c("neighdep2645_factor", "ses_composite"),
  filter_var2    = c("ADI311", "SESchildhd"),
  folder_name    = c("adult_neigh_covar_child", "adult_ses_covar_child"),
  stringsAsFactors = FALSE
)

# ---- Seeds: MUST match the main analysis for these two models ----
# Split seed: the seed the main analysis set before createDataPartition() in split `split`.
# Taken from the main-analysis script for these two models (Updated_runs_CV_seeded_lambdasave):
#   set.seed(54321 + 100000 + cfg_row * 1000 + iter), with this same two-row config.
# The OBSERVED_CHECK run confirms it.
split_seed   <- function(cfg_row, split) 54321 + 100000 + cfg_row * 1000 + split
# Shuffle seed: offset by 100000 so these shuffles differ from the six-model run.
shuffle_seed <- function(cfg_row, perm)  12345 + 100000 + cfg_row * 10000 + perm

################### WHICH MODEL AND PERMUTATIONS #########

if (observed_check) {
  cfg_row    <- task_id
  perm_range <- integer(0)
} else {
  stopifnot(n_perm %% per_task == 0)
  blocks_per_cfg <- n_perm / per_task
  cfg_row    <- (task_id - 1) %/% blocks_per_cfg + 1
  block      <- (task_id - 1) %%  blocks_per_cfg + 1
  perm_range <- ((block - 1) * per_task + 1):(block * per_task)
}
stopifnot(cfg_row >= 1, cfg_row <= nrow(run_configs))

################### LOAD DATA #############################

# SES variables, defined exactly as in the main-analysis script for these models
behavvar_list <- data.frame(behavvar = c("ADI311", "SESchildhd",
                                         "PH45_AreaDeptot", "SESall45",
                                         "neighdep2645_factor", "ses_composite"))

load(paste0(root, "DBIS_GFC_N769_incSubcortex.Rdata"))   # loads FC_ALL
GFC <- FC_ALL
GFC$id <- as.numeric(sub("sub-", "", GFC$id)); names(GFC)[1] <- "snum"

ROIs_GFC <- names(GFC)[grepl("edge", names(GFC))]
ICCs_GFC <- read.csv(paste0(root, "DBIS_GFC_N769_incSubcortex_ICCs.csv"))$ICC

behavdata <- read.csv(paste0(root, "person_level_df_all_ses_comp.csv")) %>% select(-X)
behavdata$sex <- as.factor(behavdata$sex)

motion <- read.csv(paste0(root, "DBIS_GFC_N769_motion.csv"))
motion$snum <- as.numeric(sub("sub-", "", motion$id))

behav_merged_full <- join_all(list(behavdata, motion[, c("snum", "AverageFD")]), by = "snum", type = "full")

ROIs_full <- ROIs_GFC[ICCs_GFC > ICCthr]
# merge() sorts rows by snum, exactly as in the laptop script. Row order matters:
# it determines which participants createDataPartition() and sample() pick.
braindat <- merge(data.frame(snum = GFC$snum), GFC, by = "snum")
braindat_scaled <- braindat
braindat_scaled[, -1] <- atanh(braindat[, -1])   # Fisher z

lambdas <- 10^seq(-2, 2, length = 25)

################### SET UP THIS MODEL ######################

cfg         <- run_configs[cfg_row, ]
behavvar    <- behavvar_list[cfg$behavvar_idx, ]
covariate_1 <- behavvar_list[cfg$covariate_idx, ]

workdir <- paste0(root, "null_output/", cfg$folder_name, "/")
dir.create(workdir, recursive = TRUE, showWarnings = FALSE)

behav_merged <- behav_merged_full %>%
  filter(!is.na(.data[[cfg$filter_var1]]) & !is.na(.data[[cfg$filter_var2]]))

# `data` defines the rows the splits are drawn from, as in the main analysis
data <- dplyr::left_join(braindat_scaled[, c("snum", ROIs_full)],
                         behav_merged[, c("snum", "sex", "AverageFD", behavvar)], by = "snum")
data <- data[complete.cases(data), ]

data_covar <- dplyr::left_join(braindat_scaled[, c("snum", ROIs_full)],
                               behav_merged[, c("snum", "sex", "AverageFD", behavvar, covariate_1)], by = "snum")
data_covar <- data_covar[complete.cases(data_covar), ]
stopifnot(identical(data$snum, data_covar$snum))   # the shuffled outcome is copied across by row

################### ONE PASS OVER THE 100 SPLITS ###########
# Returns the mean r across the 100 splits for a given outcome vector.

mean_r_over_splits <- function(y) {
  dc <- data_covar
  dc[[behavvar]] <- y
  r_split <- numeric(n_iter)

  for (split in 1:n_iter) {

    # same seed as the main analysis, so createDataPartition gives the same splits.
    # caret::train() resets the global RNG, so this must stay inside the split loop.
    set.seed(split_seed(cfg_row, split))

    # split on the UNSHUFFLED outcome, as in the main analysis
    training.samples <- data[, paste(behavvar)] %>% createDataPartition(p = 0.9, list = FALSE)

    train.data.covar <- dc[training.samples, ]
    test.data.covar  <- dc[-training.samples, ]

    # regress sex, motion and the childhood SES covariate from the training set, apply to test set
    lm_covar <- lm(train.data.covar[, paste(behavvar)] ~ train.data.covar$sex +
                     train.data.covar$AverageFD + train.data.covar[, paste(covariate_1)])
    train.data.covar$behav_resids <- scale(lm_covar$residuals)
    coefs_covar <- lm_covar$coefficients # 1=intercept, 2=sex, 3=averageFD, 4=covariate
    test_fitted_covars <- coefs_covar[1] + coefs_covar[2] * (as.numeric(test.data.covar$sex) - 1) +
      coefs_covar[3] * test.data.covar$AverageFD + coefs_covar[4] * test.data.covar[, paste(covariate_1)]
    test.data.covar$behav_adj <- scale(test.data.covar[, paste(behavvar)] - test_fitted_covars)

    train.data.covar <- train.data.covar[, c("behav_resids", ROIs_full)]
    test.data.covar  <- test.data.covar[, c("behav_adj", ROIs_full)]

    ridge_covar <- train(
      as.formula("behav_resids ~ ."), data = train.data.covar, method = "glmnet",
      trControl = trainControl("cv", number = 10),
      tuneGrid = expand.grid(alpha = 0, lambda = lambdas)
    )
    predictions <- ridge_covar %>% predict(test.data.covar)
    r_split[split] <- cor(predictions, test.data.covar$behav_adj)
  }
  list(mean = mean(r_split), splits = r_split)
}

################### OBSERVED CHECK #########################

t0 <- Sys.time()

if (observed_check) {
  cat("Observed check |", cfg$folder_name, "| n =", nrow(data), "| edges =", length(ROIs_full), "\n")
  obs <- mean_r_over_splits(data[[behavvar]])
  obs_mean_r <- obs$mean
  obs_r_splits <- obs$splits
  save(obs_mean_r, obs_r_splits, file = paste0(workdir, "observed_mean_r_", cfg$folder_name, ".Rdata"))
  cat(sprintf("observed mean r = %.10f | elapsed %.1f min\n",
              obs_mean_r, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("Compare with the main analysis value for", cfg$folder_name, "\n")
  quit(save = "no")
}

################### PERMUTATIONS ###########################

cat("Task", task_id, "|", cfg$folder_name, "| permutations", min(perm_range), "to", max(perm_range),
    "| n =", nrow(data), "| edges =", length(ROIs_full), "\n")

r_null_covar  <- numeric(length(perm_range))
progress_file <- paste0(workdir, "INPROGRESS_task", task_id, "_", cfg$folder_name, ".Rdata")

for (k in seq_along(perm_range)) {
  perm <- perm_range[k]

  # shuffle SES once per permutation; the same shuffle is used for all 100 splits
  set.seed(shuffle_seed(cfg_row, perm))
  y_perm <- sample(data[[behavvar]])

  r_null_covar[k] <- mean_r_over_splits(y_perm)$mean

  cat(sprintf("permutation %d done: covar mean r = %.4f | elapsed %.1f min\n",
              perm, r_null_covar[k], as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  # checkpoint after every permutation
  save(r_null_covar, perm_range, k, file = progress_file)
}

################### SAVE ###################################

tag <- paste0("perm", sprintf("%04d", min(perm_range)), "-", sprintf("%04d", max(perm_range)))
save(r_null_covar, perm_range, cfg_row,
     file = paste0(workdir, "r_null_covar_mean100_", tag, "_", cfg$folder_name, ".Rdata"))

if (length(unique(r_null_covar)) != length(perm_range)) {
  stop(sprintf("%s: only %d / %d unique r_null_covar values",
               cfg$folder_name, length(unique(r_null_covar)), length(perm_range)))
}

file.remove(progress_file)
cat("Task", task_id, "finished.\n")
