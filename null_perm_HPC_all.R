# Permutation null on Rivanna: all six models, without and with the SES covariate.
#   - SES is shuffled ONCE per permutation, seeded by the permutation number;
#     the same shuffle is used for all 100 splits and both models
#   - the same 100 90/10 splits as the main analysis are run on the shuffled data,
#     with lambda tuned by 10-fold CV within each training set, as in the main analysis
#   - the MEAN r across the 100 splits is stored as one null value per permutation
#
# Each Slurm array task runs one block of permutations for one model:
#   tasks 1-100   -> cfg_row 1, permutations 1-1000 in blocks of per_task
#   tasks 101-200 -> cfg_row 2, and so on up to cfg_row 6.
# With per_task = 10, the full run is --array=1-600.
# Results do not depend on how permutations are divided among tasks.

library(caret)
library(plyr)
library(dplyr)
library(glmnet)

################### OPTIONS #############################

root <- paste0("/scratch/", Sys.getenv("USER"), "/")   # input files sit directly here

n_perm   <- 1000   # permutations per model
per_task <- 10     # permutations per array task; 1 for the test job; 10 for real job
n_iter   <- 100    # splits per permutation, same as the main analysis
ICCthr   <- 0.75

stopifnot(n_perm %% per_task == 0)
blocks_per_cfg <- n_perm / per_task

task_id    <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
cfg_row    <- (task_id - 1) %/% blocks_per_cfg + 1
block      <- (task_id - 1) %%  blocks_per_cfg + 1
perm_range <- ((block - 1) * per_task + 1):(block * per_task)
stopifnot(cfg_row >= 1, cfg_row <= 6)

behavvar_list <- read.csv(paste0(root, "behavvar_list.csv"))

run_configs <- data.frame(
  name           = c("chldhd_neigh", "chldhd_ses", "adult_neigh", "adult_ses", "age45_neigh", "age45_ses"),
  behavvar_idx   = c(1, 2, 5, 6, 3, 4),
  covariate_idx  = c(2, 1, 6, 5, 4, 3),
  filter_var1    = c("SESchildhd", "SESchildhd", "neighdep2645_factor", "neighdep2645_factor", "PH45_AreaDeptot", "PH45_AreaDeptot"),
  filter_var2    = c("ADI311", "ADI311", "ses_composite", "ses_composite", "SESall45", "SESall45"),
  folder_name    = c("chldhd_neigh_full", "chldhd_ses_full", "adult_neigh_full", "adult_ses_full", "age45_neigh_full", "age45_ses_full"),
  stringsAsFactors = FALSE
)

################### LOAD DATA #############################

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

data <- dplyr::left_join(braindat_scaled[, c("snum", ROIs_full)],
                         behav_merged[, c("snum", "sex", "AverageFD", behavvar)], by = "snum")
data <- data[complete.cases(data), ]

data_covar <- dplyr::left_join(braindat_scaled[, c("snum", ROIs_full)],
                               behav_merged[, c("snum", "sex", "AverageFD", behavvar, covariate_1)], by = "snum")
data_covar <- data_covar[complete.cases(data_covar), ]
stopifnot(identical(data$snum, data_covar$snum))   # the shuffled outcome is copied across by row

cat("Task", task_id, "|", cfg$name, "| permutations", min(perm_range), "to", max(perm_range),
    "| n =", nrow(data), "| edges =", length(ROIs_full), "\n")

################### PERMUTATIONS ###########################

r_null       <- numeric(length(perm_range))
r_null_covar <- numeric(length(perm_range))
progress_file <- paste0(workdir, "INPROGRESS_task", task_id, "_", cfg$folder_name, ".Rdata")
t0 <- Sys.time()

for (k in seq_along(perm_range)) {

  perm <- perm_range[k]

  # shuffle SES once per permutation; the same shuffle is used for all 100 splits and both models
  set.seed(12345 + cfg_row * 10000 + perm)
  data_perm <- data
  data_perm[[behavvar]] <- sample(data[[behavvar]])
  data_covar_perm <- data_covar
  data_covar_perm[[behavvar]] <- data_perm[[behavvar]]

  r_split       <- numeric(n_iter)
  r_split_covar <- numeric(n_iter)

  for (split in 1:n_iter) {

    # same seed as the main analysis, so createDataPartition gives the same 100 splits.
    # caret::train() resets the global RNG, so this must stay inside the split loop.
    set.seed(54321 + cfg_row * 1000 + split)

    # split on the UNSHUFFLED outcome, as in the main analysis
    training.samples <- data[, paste(behavvar)] %>% createDataPartition(p = 0.9, list = FALSE)

    #---------------- no covariate ----------------
    train.data.perm <- data_perm[training.samples, ]
    test.data.perm  <- data_perm[-training.samples, ]

    lm <- lm(train.data.perm[, paste(behavvar)] ~ train.data.perm$sex + train.data.perm$AverageFD)
    train.data.perm$behav_resids <- scale(lm$residuals)
    coefs <- lm$coefficients # 1=intercept, 2=sex, 3=averageFD
    test_fitted_covars <- coefs[1] + coefs[2] * (as.numeric(test.data.perm$sex) - 1) +
      coefs[3] * test.data.perm$AverageFD
    test.data.perm$behav_adj <- scale(test.data.perm[, paste(behavvar)] - test_fitted_covars)

    train.data.perm <- train.data.perm[, c("behav_resids", ROIs_full)]
    test.data.perm  <- test.data.perm[, c("behav_adj", ROIs_full)]

    ridge <- train(
      as.formula("behav_resids ~ ."), data = train.data.perm, method = "glmnet",
      trControl = trainControl("cv", number = 10),
      tuneGrid = expand.grid(alpha = 0, lambda = lambdas)
    )
    predictions_ridge_perm <- ridge %>% predict(test.data.perm)
    r_split[split] <- cor(predictions_ridge_perm, test.data.perm$behav_adj)

    #---------------- with covariate, same split ----------------
    train.data.covar.perm <- data_covar_perm[training.samples, ]
    test.data.covar.perm  <- data_covar_perm[-training.samples, ]

    lm_covar <- lm(train.data.covar.perm[, paste(behavvar)] ~ train.data.covar.perm$sex +
                     train.data.covar.perm$AverageFD + train.data.covar.perm[, paste(covariate_1)])
    train.data.covar.perm$behav_resids <- scale(lm_covar$residuals)
    coefs_covar <- lm_covar$coefficients # 1=intercept, 2=sex, 3=averageFD, 4=covariate
    test_fitted_covars <- coefs_covar[1] + coefs_covar[2] * (as.numeric(test.data.covar.perm$sex) - 1) +
      coefs_covar[3] * test.data.covar.perm$AverageFD + coefs_covar[4] * test.data.covar.perm[, paste(covariate_1)]
    test.data.covar.perm$behav_adj <- scale(test.data.covar.perm[, paste(behavvar)] - test_fitted_covars)

    train.data.covar.perm <- train.data.covar.perm[, c("behav_resids", ROIs_full)]
    test.data.covar.perm  <- test.data.covar.perm[, c("behav_adj", ROIs_full)]

    ridge_covar <- train(
      as.formula("behav_resids ~ ."), data = train.data.covar.perm, method = "glmnet",
      trControl = trainControl("cv", number = 10),
      tuneGrid = expand.grid(alpha = 0, lambda = lambdas)
    )
    predictions_ridge_covar_perm <- ridge_covar %>% predict(test.data.covar.perm)
    r_split_covar[split] <- cor(predictions_ridge_covar_perm, test.data.covar.perm$behav_adj)
  }

  # one null value per permutation: mean r across the 100 splits
  r_null[k]       <- mean(r_split)
  r_null_covar[k] <- mean(r_split_covar)

  cat(sprintf("permutation %d done: mean r = %.4f, covar mean r = %.4f | elapsed %.1f min\n",
              perm, r_null[k], r_null_covar[k], as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  # checkpoint after every permutation
  save(r_null, r_null_covar, perm_range, k, file = progress_file)
}

################### SAVE ###################################

tag <- paste0("perm", sprintf("%04d", min(perm_range)), "-", sprintf("%04d", max(perm_range)))
save(r_null, r_null_covar, perm_range, cfg_row,
     file = paste0(workdir, "r_null_mean100_", tag, "_", cfg$folder_name, ".Rdata"))

if (length(unique(r_null)) != length(perm_range) ||
    length(unique(r_null_covar)) != length(perm_range)) {
  stop(sprintf("%s: only %d / %d unique r_null and %d / %d unique r_null_covar",
               cfg$name, length(unique(r_null)), length(perm_range),
               length(unique(r_null_covar)), length(perm_range)))
}

file.remove(progress_file)
cat("Task", task_id, "finished.\n")
