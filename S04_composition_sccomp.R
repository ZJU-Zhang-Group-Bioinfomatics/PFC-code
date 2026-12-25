# S04 -- Donor-level composition differences (PD vs NPH) with sccomp: cell classes and SST subclusters
# Supplementary Methods S4 (Fig. 1D, 3F, 3G).
# In : data/counts/nuclei_per_donor_subclass.tsv (R/S05_pseudobulk.R),
#       data/counts/sst_subcluster_counts_per_donor.csv (R/S07b_sst_subcluster_pseudobulk.R)
# Out: output/S04_composition/sccomp_class_estimates.csv, output/S04_composition/sccomp_sst_subcluster_estimates.csv,
#       output/S04_composition/sccomp_diagnostics.csv
# Run: Rscript --vanilla R/S04_composition_sccomp.R      (needs CmdStan; ~20 min)

source("R/00_setup.R")
suppressMessages({ library(sccomp); library(dplyr); library(tidyr); library(tibble); library(data.table) })

## sccomp keeps its compiled Stan models in a cache directory (SCCOMP_MODEL_CACHE, or a user cache directory)
cache <- Sys.getenv("SCCOMP_MODEL_CACHE", tools::R_user_dir("PFC-code", "cache"))
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
draws <- file.path(tempdir(), "sccomp_draws"); dir.create(draws, showWarnings = FALSE)
ns <- asNamespace("sccomp")
unlockBinding("sccomp_stan_models_cache_dir", ns)
assign("sccomp_stan_models_cache_dir", cache, envir = ns)
lockBinding("sccomp_stan_models_cache_dir", ns)
ensure_model <- function(m) {
  f <- file.path(cache, as.character(packageVersion("sccomp")), paste0(m, ".rds"))
  if (file.exists(f)) return(invisible(TRUE))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  stan <- system.file("stan", paste0(m, ".stan"), package = "sccomp")
  cmdstanr::cmdstan_model(stan, compile = TRUE, cpp_options = list(stan_threads = TRUE))
  inst <- instantiate::stan_package_model(name = m, package = "sccomp", compile = FALSE)
  saveRDS(inst, f)
  invisible(TRUE)
}
ensure_model("glm_multi_beta_binomial")
ensure_model("glm_multi_beta_binomial_generate_data")
options(cmdstanr_warn_inits = FALSE)

CORES <- 4L; N_DRAWS <- 4000L
GRP_LVL <- c("NPH", "PD")

## divergences and E-BFMI of the Hamiltonian Monte Carlo fit
hmc_diagnostics <- function(fit) {
  out <- list(chains = NA_integer_, divergences = NA_real_, ebfmi = NA_real_)
  out$chains <- tryCatch(as.integer(fit$num_chains()), error = function(e) NA_integer_)
  ds <- tryCatch(fit$diagnostic_summary(quiet = TRUE), error = function(e) NULL)
  if (!is.null(ds)) {
    s <- function(x) if (length(x) == 0) NA_real_ else sum(as.numeric(x))
    m <- function(x) if (length(x) == 0) NA_real_ else min(as.numeric(x))
    out$divergences <- tryCatch(s(unlist(ds$num_divergent)), error = function(e) NA_real_)
    out$ebfmi <- tryCatch(m(unlist(ds$e_bfmi)), error = function(e) NA_real_)
  }
  out
}

## one sccomp model per cell grouping: fit, outlier removal, test, proportion-scale effect
composition_test <- function(dat, min_pd, min_nph) {
  types <- unique(dat$cell_type)                       # display order
  t0 <- Sys.time()
  fit <- sccomp::sccomp_estimate(dat[, .(sample, group, cell_type, n_nuclei)], formula_composition = ~group,
    formula_variability = ~group, sample = "sample", cell_group = "cell_type", abundance = "n_nuclei",
    cores = CORES, bimodal_mean_variability_association = TRUE, percent_false_positive = 5,
    inference_method = "hmc", mcmc_seed = SEED, cache_stan_model = cache, output_directory = draws, verbose = FALSE)
  fit_o <- sccomp::sccomp_remove_outliers(fit, cores = CORES, inference_method = "hmc", mcmc_seed = SEED,
                                          cache_stan_model = cache, output_directory = draws, verbose = FALSE)
  res <- sccomp::sccomp_test(fit_o, test_composition_above_logit_fold_change = 0.1)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  st <- tibble::as_tibble(res)
  mi <- attr(res, "model_input")
  gpar <- mi$factor_parameter_dictionary$design_matrix_col[mi$factor_parameter_dictionary$factor == "group"]
  stopifnot(length(gpar) >= 1L)

  ## PD minus NPH difference in proportion: 4,000 paired posterior draws
  newd <- tibble::tibble(sample = c("PD", "NPH"), group = factor(c("PD", "NPH"), levels = GRP_LVL))
  pred <- sccomp::sccomp_predict(res, formula_composition = ~group, new_data = newd, number_of_draws = N_DRAWS,
                                 mcmc_seed = SEED, summary_instead_of_draws = FALSE)
  pw <- tidyr::pivot_wider(dplyr::select(pred, cell_type, sample, .draw, proportion), names_from = sample, values_from = proportion)
  propd <- pw %>% dplyr::group_by(cell_type) %>%
    dplyr::summarise(c_effect_prop = median(PD - NPH),
                     c_lower_prop = as.numeric(quantile(PD - NPH, 0.025)),
                     c_upper_prop = as.numeric(quantile(PD - NPH, 0.975)), .groups = "drop")

  support <- dat[, .(n_nuclei = sum(n_nuclei), n_pd = sum(n >= MIN_NUCLEI & group == "PD"),
                     n_nph = sum(n >= MIN_NUCLEI & group == "NPH")), by = cell_type]
  out <- tibble::tibble(cell_type = types) %>%
    dplyr::left_join(st[st$parameter %in% gpar, c("cell_type", "c_effect", "c_lower", "c_upper", "c_pH0", "c_FDR", "c_rhat")], by = "cell_type") %>%
    dplyr::left_join(as.data.frame(propd), by = "cell_type") %>%
    dplyr::left_join(as.data.frame(support), by = "cell_type") %>%
    dplyr::mutate(tested = n_pd >= min_pd & n_nph >= min_nph)
  out$c_FDR_family <- NA_real_                            # cumulative mean of the sorted posterior H0 probability
  out$c_FDR_family[out$tested] <- dplyr::cummean(sort(out$c_pH0[out$tested]))[order(order(out$c_pH0[out$tested]))]
  out$effect_pp <- 100 * out$c_effect_prop; out$lower_pp <- 100 * out$c_lower_prop; out$upper_pp <- 100 * out$c_upper_prop
  dg <- hmc_diagnostics(attr(res, "fit"))
  list(estimate = as.data.table(out),
       diagnostics = data.table(nuclei_in_model = sum(dat$n_nuclei), n_tested = sum(out$tested), max_c_rhat = suppressWarnings(max(out$c_rhat)),
                                divergences = dg$divergences, e_bfmi_min = dg$ebfmi, n_chains = dg$chains, run_minutes = round(minutes, 2)))
}

## ---- cell classes: all seven tested (Fig. 1D) ----
cls <- read_csv(path("counts", "nuclei_per_donor_subclass.tsv"))[, .(n = sum(n_nuclei)), by = .(donor, group, cell_type = class)]
cls <- cls[cell_type %in% CLASS_ORDER,
           .(sample = donor, group = factor(ifelse(group == "PD", "PD", "NPH"), levels = GRP_LVL), cell_type,
             n = as.integer(n), n_nuclei = as.integer(n))][order(match(cell_type, CLASS_ORDER), sample)]
stopifnot(!anyDuplicated(cls[, .(sample, cell_type)]), all(cls$cell_type %in% CLASS_ORDER))
log_step("sccomp: cell classes (", sum(cls$n_nuclei), " nuclei)")
res_cls <- composition_test(cls, MIN_PD, MIN_NPH)
est <- res_cls$estimate[order(match(cell_type, CLASS_ORDER))]
fwrite(est[, .(class = cell_type, n_nuclei, n_pd, n_nph, tested, effect_pp, lower_pp, upper_pp, c_effect, c_pH0, c_FDR, c_FDR_family, c_rhat)],
       out_path("S04_composition", "sccomp_class_estimates.csv"))
print(est[, .(class = cell_type, effect_pp = round(effect_pp, 1), lower_pp = round(lower_pp, 1), upper_pp = round(upper_pp, 1), c_pH0, c_FDR_family)])
diag_cls <- res_cls$diagnostics[, model := "cell_classes"]

## ---- SST subclusters: tested when >= 3 PD and >= 3 NPH donors have >= 20 nuclei (Fig. 3F) ----
sst <- read_csv(path("counts", "sst_subcluster_counts_per_donor.csv"))[, .(n = sum(n_nuclei)), by = .(donor, group, subcluster)]
sst <- sst[subcluster %in% SST_SUBCLUSTERS$subcluster,
           .(sample = donor, group = factor(ifelse(group == "PD", "PD", "NPH"), levels = GRP_LVL), cell_type = subcluster,
             n = as.integer(n), n_nuclei = as.integer(n))][order(match(cell_type, SST_SUBCLUSTERS$subcluster), sample)]
stopifnot(!anyDuplicated(sst[, .(sample, cell_type)]))
log_step("sccomp: SST subclusters (", sum(sst$n_nuclei), " nuclei)")
res_sub <- composition_test(sst, 3L, 3L)
est <- res_sub$estimate[order(match(cell_type, SST_SUBCLUSTERS$subcluster))]
est[, subcluster := SST_SUBCLUSTERS$name[match(cell_type, SST_SUBCLUSTERS$subcluster)]]
fwrite(est[, .(subcluster, n_nuclei, n_pd, n_nph, tested, effect_pp, lower_pp, upper_pp, c_effect, c_pH0, c_FDR, c_FDR_family, c_rhat)],
       out_path("S04_composition", "sccomp_sst_subcluster_estimates.csv"))
print(est[, .(subcluster, n_pd, n_nph, tested, effect_pp = round(effect_pp, 1), lower_pp = round(lower_pp, 1),
              upper_pp = round(upper_pp, 1), c_pH0, c_FDR_family)])

fwrite(rbind(diag_cls, res_sub$diagnostics[, model := "sst_subclusters"]), out_path("S04_composition", "sccomp_diagnostics.csv"))
