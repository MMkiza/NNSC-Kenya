# ==============================================================================
# 00_functions.R  —  shared model functions for 03_synthesis.R and 04_evidence_gaps.R
# Sourced by both scripts so that every estimate is computed the same way.
# Requires: metafor, clubSandwich, dplyr, tibble. Uses MIN_STUDIES and MIN_ES
# from the calling script.
# ==============================================================================
# ---- Helpers -----------------------------------------------------------------
# Block variance-covariance matrix: shared controls -> correlated sampling errors
make_V <- function(df) {
  V <- diag(df$vi, nrow(df))
  for (g in split(seq_len(nrow(df)), df$control_group)) if (length(g) > 1)
    for (i in g) for (j in g) if (i != j) V[i, j] <- min(df$cov_shared[i], df$cov_shared[j])   # symmetric; arms may report different n
  V
}

# Fit one three-level model and return a one-row summary.
# y = column holding the effect size (lnRR_bc or lnRR_benefit)
fit_ml <- function(df, y = "lnRR_bc", V_fun = make_V, robust = TRUE) {
  df <- df %>% distinct(Index, .keep_all = TRUE) %>% filter(is.finite(.data[[y]]), is.finite(vi), vi > 0)
  k <- nrow(df); s <- n_distinct(df$study)
  base <- tibble(k = k, studies = s,
                 median_pct = 100 * (exp(median(df[[y]])) - 1),
                 pct_positive = 100 * mean(df[[y]] > 0),
                 sign_consistency = 100 * max(mean(df[[y]] > 0), mean(df[[y]] < 0)))
  if (s < MIN_STUDIES || k < MIN_ES) return(base %>% mutate(note = "insufficient evidence"))
  df$es_id <- seq_len(k); df$yy <- df[[y]]
  m <- tryCatch(rma.mv(yy, V_fun(df), random = list(~ 1 | study, ~ 1 | es_id), data = df,
                       method = "REML", sparse = TRUE),
                error = function(e) NULL)
  if (is.null(m)) return(base %>% mutate(note = "model did not converge"))
  if (robust) {
    rb <- conf_int(m, vcov = "CR2", cluster = df$study)
    tt <- coef_test(m, vcov = "CR2", cluster = df$study)
    est <- rb$beta; lo <- rb$CI_L; hi <- rb$CI_U; p <- tt$p_Satt; dfs <- tt$df_Satt
  } else { est <- m$b[1]; lo <- m$ci.lb; hi <- m$ci.ub; p <- m$pval; dfs <- NA }
  pr <- predict(m)
  # multilevel I2 (share of total variance not due to sampling error)
  W <- solve(V_fun(df)); X <- model.matrix(m)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  i2 <- 100 * sum(m$sigma2) / (sum(m$sigma2) + (m$k - m$p) / sum(diag(P)))
  base %>% mutate(lnRR = est, ci_lb = lo, ci_ub = hi, p = p, df_robust = dfs,
                  pct = 100 * (exp(est) - 1), pct_lb = 100 * (exp(lo) - 1), pct_ub = 100 * (exp(hi) - 1),
                  pi_lb_pct = 100 * (exp(pr$pi.lb) - 1), pi_ub_pct = 100 * (exp(pr$pi.ub) - 1),
                  tau2_study = m$sigma2[1], tau2_es = m$sigma2[2], I2 = i2, QE_p = m$QEp,
                  note = if_else(!is.na(dfs) & dfs < 4, "robust df < 4: interpret with caution", NA_character_))
}

# Run fit_ml over groups
by_group <- function(df, groups, ...) {
  args <- list(...)
  df %>% group_by(across(all_of(groups))) %>%
    group_modify(function(x, key) do.call(fit_ml, c(list(x), args))) %>% ungroup()
}


# Constraint-status moderator test.
# Is the crop-yield effect of practices that DIRECTLY address a constraint
# different where the constraint is present than where it is absent?
# DECISION: contrast type (A/B) and intervention family enter as covariates, so
# the comparison is made within contrast types and families rather than between
# groups with different practice mixes. Inference: CR2 Wald test by study.
status_test <- function(d, min_per_group = 3) {
  d <- d %>% filter(is.finite(lnRR_bc), is.finite(vi), vi > 0) %>% distinct(Index, .keep_all = TRUE)
  n_p <- n_distinct(d$study[d$status == "present"]); n_a <- n_distinct(d$study[d$status == "absent"])
  res <- tibble(studies_present = n_p, studies_absent = n_a,
                k_present = sum(d$status == "present"), k_absent = sum(d$status == "absent"))
  if (n_p < min_per_group || n_a < min_per_group)
    return(res %>% mutate(note = sprintf("fewer than %d studies in a group: not testable", min_per_group)))
  d$es_id <- seq_len(nrow(d)); d$status <- factor(d$status, levels = c("absent", "present"))
  covs <- c("status", if (n_distinct(d$contrast_type) > 1) "contrast_type",
            if (n_distinct(d$intervention_family) > 1) "intervention_family")
  fit <- function(cv) tryCatch(rma.mv(lnRR_bc, make_V(d), mods = reformulate(cv), random = list(~ 1 | study, ~ 1 | es_id),
                                      data = d, sparse = TRUE), error = function(e) NULL)
  m <- fit(covs); if (is.null(m)) { covs <- c("status", setdiff(covs, c("status", "intervention_family"))); m <- fit(covs) }
  if (is.null(m)) return(res %>% mutate(note = "model did not converge"))
  j <- which(rownames(m$b) == "statuspresent")
  ct <- coef_test(m, vcov = "CR2", cluster = d$study)
  res %>% mutate(diff_pct_present_vs_absent = 100 * (exp(m$b[j]) - 1),
                 diff_lb = 100 * (exp(m$b[j] - qt(.975, ct$df_Satt[j]) * ct$SE[j]) - 1),
                 diff_ub = 100 * (exp(m$b[j] + qt(.975, ct$df_Satt[j]) * ct$SE[j]) - 1),
                 p = ct$p_Satt[j], covariates = paste(covs, collapse = " + "),
                 note = if_else(ct$df_Satt[j] < 4, "robust df < 4: interpret with caution", NA_character_))
}
