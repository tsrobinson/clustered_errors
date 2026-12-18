test_that("two-arm estimator satisfies deterministic identities and formula parity", {
  set.seed(101)
  N <- 60L; J <- 4L
  df <- expand.grid(round = seq_len(J), respondent = seq_len(N))
  a_i <- rnorm(N, 0, 1.5)
  tau_i <- rnorm(N, 0.4, 0.5)
  df$treatment <- rbinom(nrow(df), 1L, 0.5)
  df$outcome <- a_i[df$respondent] + tau_i[df$respondent] * df$treatment + rnorm(nrow(df), 0, 0.4)

  r_col <- estimate_two_arm(df, q = 0.25)
  r_frm <- estimate_two_arm(df, outcome ~ treatment, q = 0.25)
  expect_equal(r_col$tau_hat, r_frm$tau_hat, tolerance = 1e-14)
  expect_equal(r_col$V_sharp_q, r_frm$V_sharp_q, tolerance = 1e-14)
  expect_equal(r_col$sigma_tau_sq_hat, r_frm$sigma_tau_sq_hat, tolerance = 1e-14)
  expect_equal(r_col$V_cr0 - r_col$V_hc0, r_col$C, tolerance = 1e-14)
  expect_gte(r_col$V_sharp_q, r_col$V_hc2 - r_col$V_hc0 - 1e-14)

  # variance_at matches direct refit at q = 0 and q = 1
  v0 <- variance_at(r_col, 0)
  v1 <- variance_at(r_col, 1)
  r0 <- estimate_pate(df)
  r1 <- estimate_sate(df)
  expect_equal(v0$V_sharp_q, r0$V_sharp_q, tolerance = 1e-14)
  expect_equal(v1$V_sharp_q, r1$V_sharp_q, tolerance = 1e-14)

  # S3 methods run cleanly
  expect_s3_class(tidy(r_col), "data.frame")
  expect_output(print(r_col), "Two-Arm Repeated-Measures Audit")
})

test_that("unbalanced two-arm and factorial match identically for single binary attribute", {
  set.seed(202)
  N <- 40L
  J_vec <- sample(c(1L, 2L, 3L, 5L), N, replace = TRUE)
  rows <- lapply(seq_len(N), function(i) {
    data.frame(respondent = i, round = seq_len(J_vec[i]))
  })
  df <- do.call(rbind, rows)
  df$treatment <- rbinom(nrow(df), 1L, 0.4)
  df$outcome <- rnorm(N)[df$respondent] + 0.5 * df$treatment + rnorm(nrow(df), 0, 0.5)

  r2 <- estimate_two_arm(df, q = 0.5)
  rf <- estimate_factorial(df, attributes = "treatment", pre_encoded = TRUE, q = 0.5)

  expect_equal(rf$table$estimate[1L], r2$tau_hat, tolerance = 1e-12)
  expect_equal(rf$table$V_hc2[1L], r2$V_hc2, tolerance = 1e-12)
  expect_equal(rf$table$V_cr0[1L], r2$V_cr0, tolerance = 1e-12)
  expect_equal(rf$table$C[1L], r2$C, tolerance = 1e-12)
  expect_equal(rf$table$C_sharp[1L], r2$C_sharp, tolerance = 1e-12)
  expect_equal(rf$table$V_sharp_q[1L], r2$V_sharp_q, tolerance = 1e-12)
  expect_equal(rf$table$sigma_tau_sq_hat[1L], r2$sigma_tau_sq_hat, tolerance = 1e-12)
  expect_equal(rf$table$T[1L], r2$T, tolerance = 1e-12)
})

test_that("CR2 and survey-weighted estimators run and preserve scale invariance", {
  set.seed(303)
  N <- 30L; J <- 4L
  df <- expand.grid(round = seq_len(J), respondent = seq_len(N))
  df$treatment <- rbinom(nrow(df), 1L, 0.5)
  df$outcome <- rnorm(N)[df$respondent] + 0.3 * df$treatment + rnorm(nrow(df))
  w_r <- runif(N, 0.5, 2.5)
  df$w <- w_r[df$respondent]
  df$w2 <- 7.5 * df$w

  rcr2 <- estimate_cr2(df, outcome ~ treatment, q = 0.2)
  expect_true(is.finite(rcr2$V_cr2))
  expect_true(rcr2$V_cr2 >= rcr2$V_hc2 - abs(rcr2$C_cr2) - 1e-12)

  rw1 <- estimate_weighted(df, outcome ~ treatment, weight = "w", q = 0.3)
  rw2 <- estimate_weighted(df, outcome ~ treatment, weight = "w2", q = 0.3)
  expect_equal(rw1$tau_hat_w, rw2$tau_hat_w, tolerance = 1e-12)
  expect_equal(rw1$V_sharp_w_pi, rw2$V_sharp_w_pi, tolerance = 1e-12)
  expect_equal(rw1$sigma_tau_sq_w, rw2$sigma_tau_sq_w, tolerance = 1e-12)
  expect_equal(rw1$T_w, rw2$T_w, tolerance = 1e-12)
})

test_that("forced-choice cross-task estimator, Lin moderators, and carryover work cleanly", {
  set.seed(404)
  N <- 100L; Tn <- 5L; K <- 2L
  df <- expand.grid(profile = seq_len(K), task = seq_len(Tn), respondent = seq_len(N))
  df$a1 <- sample(c("A", "B"), nrow(df), replace = TRUE)
  df$a2 <- sample(c("Low", "Mid", "High"), nrow(df), replace = TRUE)
  z_r <- rnorm(N)
  df$z <- z_r[df$respondent]
  latent <- (0.5 + 0.8 * df$z) * (df$a1 == "B") + 0.3 * (df$a2 == "High") + rnorm(nrow(df), 0, 0.5)
  df$outcome <- ave(latent, df$respondent, df$task,
                    FUN = function(v) as.numeric(seq_along(v) == which.max(v)))

  fc_base <- estimate_forced_choice(df, outcome ~ a1 + a2, q = 0)
  fc_lin <- estimate_forced_choice(df, outcome ~ a1 + a2, covariates = "z", lin = TRUE, q = 0)
  r2_tab <- moderator_r2(fc_base, fc_lin)

  expect_true(fc_base$table$sigma_tau_task_sq_hat[1L] > 0)
  expect_true(r2_tab$r2_het[r2_tab$term == "a1[B]"] > 0.3)
  expect_equal(nrow(tidy(fc_lin)), 3L)

  co <- diagnose_carryover(df, outcome ~ a1 + a2, forced_choice = TRUE)
  expect_s3_class(co, "ce_multi_carryover")
  expect_equal(nrow(tidy(co)), 3L)

  expect_equal(scale_no_tie_profile_diff(0.2, 3L), 0.3, tolerance = 1e-14)
  expect_equal(scale_no_tie_profile_diff(0.04, 3L, is_variance = TRUE), 0.09, tolerance = 1e-14)
})
