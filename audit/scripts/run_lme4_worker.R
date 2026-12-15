#!/usr/bin/env Rscript
# Parallel R lme4 Mixed-Effects Random-Slopes & 50:50 Boundary-Mixture LRT Worker
# Strictly implements frozen audit/analysis_plan.md Section 5 (seed = 20261207).

suppressPackageStartupMessages({
  library(lme4)
  library(data.table)
  library(jsonlite)
})

set.seed(20261207)

args <- commandArgs(trailingOnly = TRUE)
manifest_path <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("LME4_WORKDIR", "lme4_tmp"), "lme4_inputs/manifest.json")

idx <- as.integer(Sys.getenv("VMPARALLEL_INSTANCE_INDEX", "0"))
out_dir <- Sys.getenv("VMPARALLEL_INSTANCE_DIR", "")
if (out_dir == "") {
  out_dir <- file.path(Sys.getenv("LME4_WORKDIR", "lme4_tmp"), "lme4_local")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

man <- fromJSON(manifest_path, simplifyVector = FALSE)
my_studies <- man$bins[[idx + 1]]

clean_name <- function(s) {
  gsub("[^A-Za-z0-9_]", "_", as.character(s))
}

has_conv_warning <- function(fit) {
  if (is.null(fit)) return(TRUE)
  msgs <- fit@optinfo$conv$lme4$messages
  if (is.null(msgs) || length(msgs) == 0) return(FALSE)
  any(grepl("failed to converge|unable to evaluate|degenerate Hessian|Model is nearly unidentifiable", msgs, ignore.case = TRUE))
}

fit_lmer_safe <- function(fml, data, REML = TRUE, weights_vec = NULL, optimizer = "bobyqa") {
  ctrl <- if (optimizer == "nloptwrap") {
    lmerControl(optimizer = "nloptwrap", calc.derivs = FALSE, optCtrl = list(maxeval = 200000))
  } else {
    lmerControl(optimizer = optimizer, calc.derivs = FALSE, optCtrl = list(maxfun = 200000))
  }
  tryCatch({
    suppressWarnings(suppressMessages({
      if (!is.null(weights_vec)) {
        data$.__w__ <- weights_vec
        lmer(fml, data = data, REML = REML, weights = .__w__, control = ctrl)
      } else {
        lmer(fml, data = data, REML = REML, control = ctrl)
      }
    }))
  }, error = function(e) NULL)
}

extract_slope_sd <- function(fit, term_name) {
  if (is.null(fit)) return(NA_real_)
  vc <- as.data.frame(VarCorr(fit))
  row <- vc[vc$grp == "respondent" & vc$var1 == term_name & is.na(vc$var2), ]
  if (nrow(row) == 0) {
    # Check uncorrelated random-slope group (respondent.1, etc.)
    row <- vc[grepl("^respondent", vc$grp) & vc$var1 == term_name & is.na(vc$var2), ]
  }
  if (nrow(row) == 0) return(NA_real_)
  as.numeric(row$sdcor[1])
}

build_dummy_matrix <- function(dt, attrs, refs, levels_map, use_ss_fe = FALSE) {
  # Returns list(df_num, col_map[[attr]][[lvl]] = col_name, ss_cols = ...)
  out <- data.frame(
    respondent = as.character(dt$respondent),
    outcome = as.numeric(dt$outcome),
    stringsAsFactors = FALSE
  )
  if ("task" %in% names(dt)) out$task <- dt$task
  if ("profile" %in% names(dt)) out$profile <- dt$profile
  if ("weight" %in% names(dt)) out$weight <- as.numeric(dt$weight)

  col_map <- list()
  all_x_cols <- character(0)
  for (a in attrs) {
    col_map[[a]] <- list()
    vals <- as.character(dt[[a]])
    lvls <- unlist(levels_map[[a]])
    for (lvl in lvls) {
      cname <- paste0("x_", clean_name(a), "__", clean_name(lvl))
      if (cname %in% names(out)) cname <- paste0(cname, "_", length(all_x_cols) + 1)
      out[[cname]] <- as.numeric(vals == as.character(lvl))
      col_map[[a]][[as.character(lvl)]] <- cname
      all_x_cols <- c(all_x_cols, cname)
    }
  }
  ss_cols <- character(0)
  if (use_ss_fe && "sample_stratum" %in% names(dt)) {
    svals <- as.character(dt$sample_stratum)
    u <- sort(unique(svals))
    if (length(u) >= 2) {
      for (sv in u[-1]) {
        cname <- paste0("ss_", clean_name(sv))
        if (cname %in% names(out)) cname <- paste0(cname, "_", length(ss_cols) + 1)
        out[[cname]] <- as.numeric(svals == sv)
        ss_cols <- c(ss_cols, cname)
      }
    }
  }
  list(df = out, col_map = col_map, all_x_cols = all_x_cols, ss_cols = ss_cols)
}

build_fc_task_diff <- function(df_num, x_cols, ss_cols, has_weights) {
  # Construct one row per complete (respondent, task) with outcome_p1 and delta_X = X_p1 - X_p2
  dt <- as.data.table(df_num)
  p1 <- dt[profile == 1]
  p2 <- dt[profile == 2]
  setkey(p1, respondent, task)
  setkey(p2, respondent, task)
  # Inner join on complete pairs
  m <- merge(p1, p2, by = c("respondent", "task"), suffixes = c("_1", "_2"))
  res <- data.frame(
    respondent = m$respondent,
    outcome = as.numeric(m$outcome_1),
    stringsAsFactors = FALSE
  )
  if (has_weights) res$weight <- as.numeric(m$weight_1)
  keep_x <- character(0)
  for (xc in x_cols) {
    d <- as.numeric(m[[paste0(xc, "_1")]]) - as.numeric(m[[paste0(xc, "_2")]])
    res[[xc]] <- d
    if (sd(d, na.rm = TRUE) > 1e-12) keep_x <- c(keep_x, xc)
  }
  keep_ss <- character(0)
  for (sc in ss_cols) {
    v <- as.numeric(m[[paste0(sc, "_1")]])
    res[[sc]] <- v
    if (sd(v, na.rm = TRUE) > 1e-12) keep_ss <- c(keep_ss, sc)
  }
  list(df = res, active_x = keep_x, active_ss = keep_ss)
}

run_one_study <- function(sp) {
  sid <- sp$study_id
  dt_raw <- as.data.table(read.csv(sp$csv_path, stringsAsFactors = FALSE, check.names = FALSE))
  attrs <- unlist(sp$attrs)
  refs <- sp$refs
  levels_map <- sp$levels_map
  is_fc <- isTRUE(sp$is_fc)
  has_weights <- isTRUE(sp$has_weights)
  use_ss_fe <- isTRUE(sp$use_ss_fe)
  no_tie_attrs <- unlist(sp$per_attr_no_tie)

  # Task-constant FC attributes (cannot be modeled in task-difference form; skip with status)
  task_const <- character(0)
  if (sid == "jiang2026_apsr") task_const <- c("attr_dimension")
  if (sid == "driscoll2022_jop") task_const <- c("attr_court_type")

  rows_out <- list()

  for (focal_attr in attrs) {
    lvls <- unlist(levels_map[[focal_attr]])
    m_ell <- length(lvls) + 1

    # Handle task-constant FC attributes cleanly
    if (focal_attr %in% task_const) {
      for (lvl in lvls) {
        rows_out[[length(rows_out) + 1]] <- data.frame(
          study_id = sid, attribute = focal_attr, level = as.character(lvl),
          lme4_model_type = "task_constant_fc_skipped",
          lme4_status = "task_constant_fc",
          lme4_is_singular = NA,
          lme4_sigma_tau_hat = NA_real_,
          lme4_sigma_tau_sq_hat = NA_real_,
          lme4_lrt_stat = NA_real_,
          lme4_p_val_lrt = NA_real_,
          lme4_runtime_sec = 0.0,
          lme4_stacked_sigma_tau_hat = NA_real_,
          stringsAsFactors = FALSE
        )
      }
      next
    }

    # Determine attribute block (avoiding exact rank deficiency in gift2026_jeps, castanhosilva2023_jeps)
    if (sid == "gift2026_jeps") {
      cand <- c("attr_cand_genderage", "attr_cand_party", "attr_cand_race")
      block_attrs <- unique(c(cand, focal_attr))
    } else if (sid == "castanhosilva2023_jeps") {
      a_at <- attrs[grepl("^attr_a", attrs)]
      block_attrs <- unique(c(a_at, focal_attr))
    } else if (sid == "vecchiato2025_jeps") {
      if (focal_attr %in% c("attr_profession", "attr_education")) {
        block_attrs <- c(focal_attr)
      } else {
        block_attrs <- setdiff(attrs, c("attr_profession", "attr_education"))
      }
    } else {
      block_attrs <- setdiff(attrs, task_const)
    }

    # Helper to process a given subset (for vecchiato2025_jeps education levels separately)
    sub_tasks <- list()
    if (sid == "vecchiato2025_jeps" && focal_attr == "attr_profession") {
      sub_tasks[[1]] <- list(dt = dt_raw[attr_education %in% c("College", "Ivy League")], lvls = lvls, extra_fe = "attr_education")
    } else if (sid == "vecchiato2025_jeps" && focal_attr == "attr_education") {
      sub_tasks[[1]] <- list(dt = dt_raw[attr_profession %in% c("Entrepreneur", "Farmer", "Used Car Dealer")], lvls = c("High School"), extra_fe = "attr_profession")
      sub_tasks[[2]] <- list(dt = dt_raw[attr_education %in% c("College", "Ivy League")], lvls = c("Ivy League"), extra_fe = "attr_profession")
    } else {
      sub_tasks[[1]] <- list(dt = dt_raw, lvls = lvls, extra_fe = NULL)
    }

    for (st in sub_tasks) {
      t0 <- proc.time()[["elapsed"]]
      dt_sub <- copy(st$dt)
      target_lvls <- st$lvls
      local_levels_map <- levels_map
      if (!is.null(st$extra_fe)) {
        dt_sub$sample_stratum <- as.character(dt_sub[[st$extra_fe]])
      }
      local_use_ss <- use_ss_fe || !is.null(st$extra_fe)

      # Build numeric dummy frame
      built <- build_dummy_matrix(dt_sub, block_attrs, refs, local_levels_map, use_ss_fe = local_use_ss)
      df_prof <- built$df
      col_map <- built$col_map
      x_all <- built$all_x_cols
      ss_all <- built$ss_cols

      focal_cols <- unlist(col_map[[focal_attr]][target_lvls])
      # Keep only columns with positive variance
      if (is_fc) {
        td <- build_fc_task_diff(df_prof, x_all, ss_all, has_weights)
        df_fit <- td$df
        fe_cols <- c(td$active_x, td$active_ss)
        model_type <- "fc_task_diff"
      } else {
        df_fit <- df_prof
        fe_cols <- c(x_all, ss_all)
        fe_cols <- fe_cols[sapply(fe_cols, function(cc) sd(df_fit[[cc]], na.rm = TRUE) > 1e-12)]
        model_type <- if (sp$K >= 2) "paired_rating_profile" else "profile_reml"
      }
      w_vec <- if (has_weights) df_fit$weight else NULL
      fe_rhs <- paste(fe_cols, collapse = " + ")

      # Note: no-tie scale factor for K=2 per-attribute no-tie: m/(m-1) if raw diff vs AMCE
      # Wait: in our binary delta_X in {-1, +1} with Y_p1 in {0, 1}, E[Y_p1 | X1=1, X2=0] - E[Y_p1 | X1=0, X2=1] = 2 * beta_diff,
      # and beta_diff = (Y(1,0) - Y(0,1))/2 = AMCE directly! Check empirically on driscoll/jiang:
      # In forced choice, Y_{i,t,1} = 0.5 + tau_i * (X1 - X2)/2 when X1-X2 in {-1, +1} => slope on (X1-X2) is tau_i/2?
      # NO! Verify carefully: for standard binary forced choice with independent profiles:
      # When X1=1, X2=0: delta=1, E[Y1] = 0.5 + tau/2? Wait: AMCE = E[Y1|X1=1] - E[Y1|X1=0]
      # = (0.5*E[Y1|1,1] + 0.5*E[Y1|1,0]) - (0.5*E[Y1|0,1] + 0.5*E[Y1|0,0])
      # = 0.5*(0.5 + E[Y1|1,0]) - 0.5*(E[Y1|0,1] + 0.5) = 0.5*(E[Y1|1,0] - E[Y1|0,1]) = E[Y1|1,0] - 0.5!
      # And in Y1 = 0.5 + beta * (X1 - X2), at (1,0) delta=+1 -> E[Y1]=0.5+beta, so beta = E[Y1|1,0] - 0.5 = EXACT AMCE!
      # What about per-attribute NO-TIE binary (m=2), where (1,1) and (0,0) NEVER occur?
      # Then AMCE_notie = E[Y1|1,0] - E[Y1|0,1] = 2 * (E[Y1|1,0] - 0.5) = 2 * beta! (m/(m-1) = 2/1 = 2!)
      # Matches analysis_plan.md §5.1(3) verbatim: scale sigma_hat by m_ell / (m_ell - 1) for per-attribute no_tie!
      scale_fac <- if (is_fc && (focal_attr %in% no_tie_attrs)) (m_ell / (m_ell - 1)) else 1.0

      # Fit primary REML model per attribute (if m_ell <= 6 and length(target_lvls) >= 1)
      use_joint_block <- (length(focal_cols) <= 5) && (nrow(df_fit) <= 250000)
      fit_joint <- NULL
      joint_ok <- FALSE
      if (use_joint_block) {
        re_rhs <- paste0("(1 + ", paste(focal_cols, collapse = " + "), " | respondent)")
        fml_joint <- as.formula(paste0("outcome ~ ", fe_rhs, " + ", re_rhs))
        fit_joint <- fit_lmer_safe(fml_joint, df_fit, REML = TRUE, weights_vec = w_vec, optimizer = "bobyqa")
        if (!is.null(fit_joint) && !has_conv_warning(fit_joint)) {
          joint_ok <- TRUE
        }
      }

      # Fit null ML model ONCE per attribute block for level-specific 1-param LRT
      fml_m0 <- as.formula(paste0("outcome ~ ", fe_rhs, " + (1 | respondent)"))
      fit_m0 <- fit_lmer_safe(fml_m0, df_fit, REML = FALSE, weights_vec = w_vec, optimizer = "bobyqa")
      ll_m0 <- if (!is.null(fit_m0)) as.numeric(logLik(fit_m0)) else NA_real_

      # Optional stacked-profile diagnostic for K=2 forced choice (single-slope uncorrelated per contrast for speed & convergence)
      w_prof <- if (has_weights) df_prof$weight else NULL
      fe_prof_cols <- c(x_all, ss_all)
      fe_prof_cols <- fe_prof_cols[sapply(fe_prof_cols, function(cc) sd(df_prof[[cc]], na.rm = TRUE) > 1e-12)]
      fe_prof_rhs <- paste(fe_prof_cols, collapse = " + ")

      t_block_end <- proc.time()[["elapsed"]]
      block_share <- (t_block_end - t0) / max(length(target_lvls), 1)

      for (lvl in target_lvls) {
        t_c0 <- proc.time()[["elapsed"]]
        xc <- col_map[[focal_attr]][[as.character(lvl)]]
        status_str <- "converged_joint"
        is_sing <- NA
        sig_hat <- NA_real_

        if (joint_ok && (xc %in% focal_cols)) {
          sig_hat <- extract_slope_sd(fit_joint, xc)
          is_sing <- isSingular(fit_joint, tol = 1e-4)
        } else {
          # Fallback 1: uncorrelated single-slope REML (1 | respondent) + (0 + xc | respondent)
          fml_fb1 <- as.formula(paste0("outcome ~ ", fe_rhs, " + (1 | respondent) + (0 + ", xc, " | respondent)"))
          fit_fb <- fit_lmer_safe(fml_fb1, df_fit, REML = TRUE, weights_vec = w_vec, optimizer = "bobyqa")
          if (!is.null(fit_fb) && !has_conv_warning(fit_fb)) {
            status_str <- "converged_fallback_uncorr"
            sig_hat <- extract_slope_sd(fit_fb, xc)
            is_sing <- isSingular(fit_fb, tol = 1e-4)
          } else {
            # Fallback 2: Nelder_Mead then nloptwrap
            fit_fb2 <- fit_lmer_safe(fml_fb1, df_fit, REML = TRUE, weights_vec = w_vec, optimizer = "Nelder_Mead")
            if (!is.null(fit_fb2) && !has_conv_warning(fit_fb2)) {
              status_str <- "converged_fallback_nelder_mead"
              sig_hat <- extract_slope_sd(fit_fb2, xc)
              is_sing <- isSingular(fit_fb2, tol = 1e-4)
            } else {
              fit_fb3 <- fit_lmer_safe(fml_fb1, df_fit, REML = TRUE, weights_vec = w_vec, optimizer = "nloptwrap")
              if (!is.null(fit_fb3) && !has_conv_warning(fit_fb3)) {
                status_str <- "converged_fallback_nloptwrap"
                sig_hat <- extract_slope_sd(fit_fb3, xc)
                is_sing <- isSingular(fit_fb3, tol = 1e-4)
              } else if (!is.null(fit_fb)) {
                # Keep best converged-with-warning only if strictly failed all clean retries
                status_str <- "convergence_failed"
              } else {
                status_str <- "convergence_failed"
              }
            }
          }
        }

        if (!is.na(sig_hat)) {
          if (sig_hat < 1e-6) {
            sig_hat <- 0.0
          }
          sig_hat <- sig_hat * scale_fac
        }

        # Level-specific ML 50:50 boundary LRT
        lrt_stat <- NA_real_
        p_lrt <- NA_real_
        if (!is.na(ll_m0) && (xc %in% fe_cols)) {
          fml_m1 <- as.formula(paste0("outcome ~ ", fe_rhs, " + (1 | respondent) + (0 + ", xc, " | respondent)"))
          fit_m1 <- fit_lmer_safe(fml_m1, df_fit, REML = FALSE, weights_vec = w_vec, optimizer = "bobyqa")
          if (!is.null(fit_m1)) {
            ll_m1 <- as.numeric(logLik(fit_m1))
            lrt_stat <- max(0.0, 2.0 * (ll_m1 - ll_m0))
            p_lrt <- if (lrt_stat <= 1e-12) 1.0 else 0.5 * pchisq(lrt_stat, df = 1, lower.tail = FALSE)
          }
        }

        # Stacked-profile diagnostic for K=2 forced choice
        stacked_sig <- NA_real_
        if (is_fc && (xc %in% fe_prof_cols)) {
          fml_st <- as.formula(paste0("outcome ~ ", fe_prof_rhs, " + (1 | respondent) + (0 + ", xc, " | respondent)"))
          fit_st <- fit_lmer_safe(fml_st, df_prof, REML = TRUE, weights_vec = w_prof, optimizer = "bobyqa")
          if (!is.null(fit_st)) {
            s_val <- extract_slope_sd(fit_st, xc)
            if (!is.na(s_val)) stacked_sig <- ifelse(s_val < 1e-6, 0.0, s_val)
          }
        }

        t_c_elapsed <- block_share + (proc.time()[["elapsed"]] - t_c0)

        rows_out[[length(rows_out) + 1]] <- data.frame(
          study_id = sid,
          attribute = focal_attr,
          level = as.character(lvl),
          lme4_model_type = model_type,
          lme4_status = status_str,
          lme4_is_singular = is_sing,
          lme4_sigma_tau_hat = sig_hat,
          lme4_sigma_tau_sq_hat = if (!is.na(sig_hat)) sig_hat^2 else NA_real_,
          lme4_lrt_stat = lrt_stat,
          lme4_p_val_lrt = p_lrt,
          lme4_runtime_sec = t_c_elapsed,
          lme4_stacked_sigma_tau_hat = stacked_sig,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  do.call(rbind, rows_out)
}

t_start <- proc.time()[["elapsed"]]
all_res <- list()
for (sp in my_studies) {
  res_df <- run_one_study(sp)
  all_res[[length(all_res) + 1]] <- res_df
}
final_df <- if (length(all_res) > 0) do.call(rbind, all_res) else data.frame()
out_path <- file.path(out_dir, sprintf("lme4_worker_%02d.csv", idx))
write.csv(final_df, out_path, row.names = FALSE)
elapsed <- proc.time()[["elapsed"]] - t_start
cat(sprintf("worker %02d: %d studies, %d contrasts done in %.1fs -> %s\n",
            idx, length(my_studies), nrow(final_df), elapsed, out_path))
