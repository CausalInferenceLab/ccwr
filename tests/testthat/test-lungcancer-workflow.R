make_lungcancer_workflow <- function() {
  data(lungcancer, package = "ccwr")

  arms <- c("Control", "Surgery")
  clones <- clone_arms(lungcancer, arms)
  policies <- create_policy_A(
    arms,
    treatment = "surgery",
    time_to_treatment = "timetosurgery",
    grace_period = 182.62,
    outcome = "death",
    followup = "fup_obs",
    clone_outcome = "outcome",
    clone_followup = "fup"
  )
  clones_policy <- apply_logics(clones, policies)
  censoring_logics <- create_censoring_logics_A(
    arms,
    treatment = "surgery",
    time_to_treatment = "timetosurgery",
    grace_period = 182.62,
    followup = "fup_obs",
    clone_censoring = "censoring",
    clone_uncensored_followup = "fup_uncensored"
  )
  clones_censored <- apply_logics(clones_policy, censoring_logics)
  clones_final <- create_final_data(
    clones_censored,
    clone_followup = "fup",
    clone_outcome = "outcome",
    clone_censoring = "censoring",
    col_ids = "id"
  )
  clones_estimated <- estimate_censoring(
    clones_final,
    predictors = c("age", "sex"),
    method = "pooled_logit"
  )
  clones_weighted <- weight_cases(clones_estimated)

  list(
    data = lungcancer,
    clones = clones,
    clones_final = clones_final,
    clones_estimated = clones_estimated,
    clones_weighted = clones_weighted
  )
}

test_that("lungcancer data runs through clone-censor-weighting workflow", {
  workflow <- make_lungcancer_workflow()

  expect_named(workflow$clones, c("Control", "Surgery"))
  expect_equal(vapply(workflow$clones, nrow, integer(1)), c(Control = 200L, Surgery = 200L))
  expect_equal(
    vapply(workflow$clones_final, nrow, integer(1)),
    c(Control = 8792L, Surgery = 13980L)
  )

  required_final_columns <- c("id", "Tstart", "Tstop", "outcome", "censoring", "ID_t")
  expect_true(all(required_final_columns %in% names(workflow$clones_final$Control)))
  expect_true(all(c("p_cens_den", "P_uncens") %in% names(workflow$clones_estimated$Control)))
  expect_true(all(c("weight_Cox") %in% names(workflow$clones_weighted$Control)))
  expect_true(all(is.finite(workflow$clones_weighted$Control$weight_Cox)))
  expect_true(all(workflow$clones_weighted$Control$weight_Cox > 0))
})

test_that("lungcancer weighted data supports emulated trial estimation", {
  workflow <- make_lungcancer_workflow()

  cox_fit <- emul_estimate(
    workflow$clones_weighted,
    method = "Cox",
    weights = "weight_Cox",
    predictors = c("age", "sex")
  )
  km_fit <- emul_estimate(
    workflow$clones_weighted,
    method = "KM",
    weights = "weight_Cox"
  )
  boot <- emul_estimate_bootstrap(
    workflow$data,
    arms = c("Control", "Surgery"),
    id = "id",
    treatment = "surgery",
    time_to_treatment = "timetosurgery",
    grace_period = 182.62,
    outcome = "death",
    followup = "fup_obs",
    censoring_predictors = c("age", "sex"),
    method = "Cox",
    predictors = c("age", "sex"),
    n_bootstrap = 3,
    seed = 1
  )

  expect_s3_class(cox_fit, "coxph")
  expect_true(all(is.finite(stats::coef(cox_fit))))
  expect_s3_class(km_fit, "survfit")
  expect_equal(boot$estimate, 0.4905093388, tolerance = 1e-7)
  expect_length(boot$estimates, 3)
  expect_true(all(is.finite(boot$estimates)))
  expect_true(is.finite(boot$ci_lower))
  expect_true(is.finite(boot$ci_upper))
})

test_that("full-covariate lungcancer workflow estimates 1-year survival difference", {
  data(lungcancer, package = "ccwr")
  arms <- c("Control", "Surgery")
  grace_period <- 182.62
  covariates <- c(
    "age", "sex", "emergency", "stage",
    "deprivation", "charlson", "perf"
  )

  estimate_surv_diff <- function(dat, id_col = "id") {
    clones <- clone_arms(dat, arms)
    policies <- create_policy_A(
      arms,
      treatment = "surgery",
      time_to_treatment = "timetosurgery",
      grace_period = grace_period,
      outcome = "death",
      followup = "fup_obs",
      clone_outcome = "outcome",
      clone_followup = "fup"
    )
    clones_policy <- apply_logics(clones, policies)
    censoring_logics <- create_censoring_logics_A(
      arms,
      treatment = "surgery",
      time_to_treatment = "timetosurgery",
      grace_period = grace_period,
      followup = "fup_obs",
      clone_censoring = "censoring",
      clone_uncensored_followup = "fup_uncensored"
    )
    clones_censored <- apply_logics(clones_policy, censoring_logics)
    clones_final <- create_final_data(
      clones_censored,
      clone_followup = "fup",
      clone_outcome = "outcome",
      clone_censoring = "censoring",
      col_ids = id_col
    )
    clones_estimated <- estimate_censoring(
      clones_final,
      predictors = covariates,
      method = "pooled_logit",
      id = id_col
    )
    clones_weighted <- weight_cases(clones_estimated)
    km_fit <- emul_estimate(clones_weighted, method = "KM", weights = "weight_Cox")
    km_summary <- summary(km_fit, times = 365, extend = TRUE)
    arm_names <- sub("^arms=", "", as.character(km_summary$strata))
    surv <- stats::setNames(km_summary$surv, arm_names)
    cox_fit <- emul_estimate(
      clones_weighted,
      method = "Cox",
      cluster = id_col,
      weights = "weight_Cox",
      predictors = covariates
    )
    list(
      surv = surv,
      diff_pp = unname((surv[["Surgery"]] - surv[["Control"]]) * 100),
      hr = unname(exp(stats::coef(cox_fit)[[1]]))
    )
  }

  point <- estimate_surv_diff(lungcancer)
  expect_equal(unname(point$surv[["Surgery"]]), 0.8129112, tolerance = 1e-6)
  expect_equal(unname(point$surv[["Control"]]), 0.6889214, tolerance = 1e-6)
  expect_equal(point$diff_pp, 12.39899, tolerance = 1e-5)
  expect_equal(point$hr, 0.6818863, tolerance = 1e-6)

  set.seed(1)
  boot_diffs <- replicate(3, {
    idx <- sample.int(nrow(lungcancer), size = nrow(lungcancer), replace = TRUE)
    boot_data <- lungcancer[idx, , drop = FALSE]
    boot_data$boot_id <- seq_len(nrow(boot_data))
    estimate_surv_diff(boot_data, id_col = "boot_id")$diff_pp
  })
  expect_length(boot_diffs, 3)
  expect_true(all(is.finite(boot_diffs)))
})

test_that("vignette addresses covariates, survival-difference bootstrap, and adherence", {
  vignette_path <- testthat::test_path("..", "..", "vignettes", "ccwr.Rmd")
  if (file.exists(vignette_path)) {
    lines <- readLines(vignette_path, warn = FALSE)
    vignette_text <- paste(lines, collapse = "\n")

    # 1. All seven baseline covariates are included in the vignette workflow.
    full_covs <- c("age", "sex", "emergency", "stage", "deprivation", "charlson", "perf")
    expect_true(all(vapply(full_covs, grepl, logical(1), x = vignette_text, fixed = TRUE)))
    expect_true(grepl("predictors\\s*=\\s*covariates", vignette_text))

    # 2. Survival-difference bootstrap example is present.
    expect_true(grepl("surv-diff-boot", vignette_text, fixed = TRUE))
    expect_true(grepl("boot_id", vignette_text, fixed = TRUE))

    # 3. Hand-trace chunk defines adherent == !deviates consistently in both arms.
    start_idx <- grep("^```\\{r patients13-hand-trace", lines)[[1]]
    end_rel <- grep("^```\\s*$", lines[(start_idx + 1):length(lines)])[[1]]
    chunk_code <- lines[(start_idx + 1):(start_idx + end_rel - 1)]

    env <- new.env(parent = globalenv())
    data(patients13, package = "ccwr", envir = env)
    env$grace_period <- 182.62
    utils::capture.output(eval(parse(text = chunk_code), envir = env))

    expect_true(all(c("adherent", "deviates") %in% names(env$surg_clone)))
    expect_true(all(c("adherent", "deviates") %in% names(env$ctrl_clone)))
    expect_equal(env$surg_clone$adherent, !env$surg_clone$deviates)
    expect_equal(env$ctrl_clone$adherent, !env$ctrl_clone$deviates)

    kl_surg <- env$surg_clone[env$surg_clone$id %in% c("K", "L"), ]
    kl_ctrl <- env$ctrl_clone[env$ctrl_clone$id %in% c("K", "L"), ]
    expect_equal(kl_surg$deviates, c(FALSE, FALSE))
    expect_equal(kl_surg$adherent, c(TRUE, TRUE))
    expect_equal(kl_ctrl$deviates, c(FALSE, FALSE))
    expect_equal(kl_ctrl$adherent, c(TRUE, TRUE))
  } else {
    succeed("Vignette source not present in installed check directory.")
  }
})
