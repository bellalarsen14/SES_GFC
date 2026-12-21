# Combine the HPC permutation nulls on your laptop and compute p values.
#
# Before running:
#   1. Download the null_output folder from /scratch/<your ID>/null_output on HPC
#      and put it in Box.
#   2. Set null_dir below to where you put it.

################### OPTIONS #############################

root <- "/parentfolder/"

# folder holding chldhd_neigh_full/, chldhd_ses_full/, ... downloaded from HPC
null_dir <- paste0(root, "yourfolderhere")

# main-analysis output, one performance file per split
main_dir <- paste0(root, "yourfolderhere")

out_dir  <- null_dir   # where the combined results are saved

n_perm_expected  <- 1000
n_split_expected <- 100

models <- c("chldhd_neigh", "chldhd_ses", "adult_neigh", "adult_ses", "age45_neigh", "age45_ses")

################### OBSERVED ACCURACY ####################
# Mean r across the 100 splits of the main analysis, without and with the covariate

load("savedpredictionaccuracyresults")


mean_pred_accuracy_wide <- mean_pred_accuracy |> 
  select(covariate,`mean(r)`) |> 
  pivot_wider(id_cols    = behavvar,
              names_from = covariate,
              values_from = `mean(r)`)

mean_pred_accuracy_wide <- mean_pred_accuracy_wide |> 
  mutate(model = case_when(behavvar == "ADI311" ~ "chldhd_neigh_full",
                           behavvar == "PH45_AreaDeptot" ~ "age45_neigh_full",
                           behavvar == "SESall45" ~ "age45_ses_full",
                           behavvar == "SESchildhd" ~ "chldhd_ses_full",
                           behavvar == "neighdep2645_factor" ~ "adult_neigh_full",
                           behavvar == "ses_composite" ~ "adult_ses_full")) |> 
  rename(obs_nocovar = nocovar, obs_covar = covar)

# Observed mean r from the main analysis: fill in before running.
obs <- mean_pred_accuracy_wide |> 
  ungroup() |> 
  select(model,obs_nocovar,obs_covar) 

obs <- obs[match(paste0(models, "_full"), obs$model), ]
obs$model <- models                      # drop the _full suffix so names line up
stopifnot(!anyNA(obs$obs_nocovar))       # fails if any model wasn't matched
obs

################### COMBINE NULLS ########################

nulls <- list()
for (m in models) {
  files <- list.files(paste0(null_dir, m, "_full"),
                      pattern = "^r_null_mean100_perm.*\\.Rdata$", full.names = TRUE)
  if (length(files) == 0) stop("No null files found for ", m, " in ", null_dir)
  
  r_all <- c(); rc_all <- c(); p_all <- c()
  for (f in files) {
    e <- new.env(); load(f, envir = e)
    r_all  <- c(r_all,  e$r_null)
    rc_all <- c(rc_all, e$r_null_covar)
    p_all  <- c(p_all,  e$perm_range)
  }
  
  # put in permutation order and check completeness
  ord <- order(p_all)
  r_all <- r_all[ord]; rc_all <- rc_all[ord]; p_all <- p_all[ord]
  if (anyDuplicated(p_all)) stop(m, ": duplicated permutations ", paste(p_all[duplicated(p_all)], collapse = ", "))
  missing <- setdiff(seq_len(n_perm_expected), p_all)
  if (length(missing) > 0)
    warning(m, ": ", length(missing), " permutations missing, for example ", paste(head(missing, 10), collapse = ", "))
  if (anyNA(r_all) || anyNA(rc_all)) warning(m, ": NA values in the null")
  
  nulls[[m]] <- list(nocovar = r_all, covar = rc_all, perm = p_all)
}

################### P VALUES #############################

# one-tailed: proportion of null means at least as large as the observed mean, with +1 correction
perm_p <- function(null, observed) (sum(null >= observed) + 1) / (length(null) + 1)

res <- data.frame(
  model          = models,
  n_perm         = sapply(models, function(m) length(nulls[[m]]$nocovar)),
  obs_nocovar    = obs$obs_nocovar,
  null_mean_nocovar = sapply(models, function(m) mean(nulls[[m]]$nocovar)),
  null_sd_nocovar   = sapply(models, function(m) sd(nulls[[m]]$nocovar)),
  p_nocovar      = mapply(function(m, o) perm_p(nulls[[m]]$nocovar, o), models, obs$obs_nocovar),
  obs_covar      = obs$obs_covar,
  null_mean_covar   = sapply(models, function(m) mean(nulls[[m]]$covar)),
  null_sd_covar     = sapply(models, function(m) sd(nulls[[m]]$covar)),
  p_covar        = mapply(function(m, o) perm_p(nulls[[m]]$covar, o), models, obs$obs_covar),
  row.names = NULL
)

# BH-FDR across the six models, separately for each version.

res$p_fdr_nocovar <- p.adjust(res$p_nocovar, method = "BH")
res$p_fdr_covar   <- p.adjust(res$p_covar,   method = "BH")

res$p_floor <- 1 / (res$n_perm + 1)   # smallest attainable p for that number of permutations

print(res, digits = 4)

res_simple <- res |> 
  select(model,obs_nocovar,p_nocovar,p_fdr_nocovar,obs_covar,p_covar,p_fdr_covar)

################### SAVE #################################

save(nulls, obs, res, file = paste0(out_dir, "null_results_all.Rdata"))
write.csv(res, paste0(out_dir, "null_results_all.csv"), row.names = FALSE)
write.csv(res_simple, paste0(out_dir, "null_results_all_simple.csv"), row.names = FALSE)

#-------------------------------------------------------------------------------

# Combine the HPC nulls for the two childhood-SES-adjusted adulthood models, on your laptop.
#
# Before running: download /scratch/<your ID>/null_output from HPC into Box and set
# null_dir below. The observed mean r is read from the OBSERVED_CHECK output in the same
# folders, which you have already confirmed matches the main analysis.

root     <- "parentfolder"
null_dir <- paste0(root, "yourfolder")
out_dir  <- null_dir

n_perm_expected <- 1000
models <- c("adult_neigh_covar_child", "adult_ses_covar_child")

nulls <- list(); obs <- c()
for (m in models) {
  # observed
  e <- new.env()
  load(paste0(null_dir, m, "/observed_mean_r_", m, ".Rdata"), envir = e)
  obs[m] <- e$obs_mean_r
  
  # nulls
  files <- list.files(paste0(null_dir, m), pattern = "^r_null_covar_mean100_perm.*\\.Rdata$", full.names = TRUE)
  if (length(files) == 0) stop("No null files found for ", m)
  r_all <- c(); p_all <- c()
  for (f in files) {
    e <- new.env(); load(f, envir = e)
    r_all <- c(r_all, e$r_null_covar)
    p_all <- c(p_all, e$perm_range)
  }
  ord <- order(p_all); r_all <- r_all[ord]; p_all <- p_all[ord]
  if (anyDuplicated(p_all)) stop(m, ": duplicated permutations")
  missing <- setdiff(seq_len(n_perm_expected), p_all)
  if (length(missing) > 0) warning(m, ": ", length(missing), " permutations missing")
  nulls[[m]] <- list(covar = r_all, perm = p_all)
}

perm_p <- function(null, observed) (sum(null >= observed) + 1) / (length(null) + 1)

res_cchild <- data.frame(
  model      = models,
  n_perm     = sapply(models, function(m) length(nulls[[m]]$covar)),
  obs_covar  = as.numeric(obs[models]),
  null_mean  = sapply(models, function(m) mean(nulls[[m]]$covar)),
  null_sd    = sapply(models, function(m) sd(nulls[[m]]$covar)),
  p_covar    = sapply(models, function(m) perm_p(nulls[[m]]$covar, obs[m])),
  row.names  = NULL
)
res_cchild$p_floor <- 1 / (res_cchild$n_perm + 1)

# FDR within these two only:
res_cchild$p_fdr_within2 <- p.adjust(res_cchild$p_covar, method = "BH")

print(res_cchild, digits = 4)

nulls_cchild <- nulls
save(nulls_cchild, res_cchild, file = paste0(out_dir, "null_results_covar_child.Rdata"))
write.csv(res_cchild, paste0(out_dir, "null_results_covar_child.csv"), row.names = FALSE)
