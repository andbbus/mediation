context("fixest models (feols and fepois) in mediate()")

skip_if_not_installed("fixest")

make_panel <- function(G = 20, T_len = 10, seed = 2026,
                       zero_y_groups = integer(0),
                       zero_m_groups = integer(0)) {
  set.seed(seed)
  N <- G * T_len
  id <- factor(rep(seq_len(G), each = T_len))
  period <- factor(rep(seq_len(T_len), times = G))
  time_num <- rep(seq_len(T_len), times = G)
  tr <- rbinom(N, 1, 0.5)
  x <- rnorm(N)
  z <- rnorm(N)
  w <- runif(N, 0.5, 1.5)
  off <- rnorm(N, 0, 0.2)

  fe_m <- rnorm(G, 0, 0.35)[as.integer(id)] + rnorm(T_len, 0, 0.2)[as.integer(period)]
  fe_y <- rnorm(G, 0, 0.40)[as.integer(id)] + rnorm(T_len, 0, 0.2)[as.integer(period)]

  m_lin <- 0.7 * tr + 0.3 * x - 0.15 * z + fe_m + rnorm(N, sd = 0.5)

  lam_m <- exp(0.5 * tr + 0.2 * x + 0.4 * fe_m - 0.2)
  if (length(zero_m_groups) > 0L) {
    lam_m[as.integer(id) %in% zero_m_groups] <- 0
  }
  m_cnt <- rpois(N, lam_m)

  y_lin <- 0.6 * m_lin + 0.5 * tr + 0.25 * m_lin * tr - 0.2 * x + 0.3 * z + fe_y + rnorm(N, sd = 0.5)
  y_lin_noint <- 0.6 * m_lin + 0.5 * tr - 0.2 * x + 0.3 * z + fe_y + rnorm(N, sd = 0.5)

  lam_y <- exp(0.35 * m_lin + 0.45 * tr + 0.15 * m_lin * tr - 0.15 * x + fe_y - 0.3)
  if (length(zero_y_groups) > 0L) {
    lam_y[as.integer(id) %in% zero_y_groups] <- 0
  }
  y_cnt <- rpois(N, lam_y)

  y_bin <- rbinom(N, 1, plogis(0.5 * m_lin + 0.4 * tr - 0.2 * x + fe_y))
  y_ord <- factor(cut(y_lin_noint, breaks = c(-Inf, -0.3, 0.6, Inf),
                      labels = c("low", "mid", "high")), ordered = TRUE)

  data.frame(
    id = id,
    period = period,
    time_num = time_num,
    tr = tr,
    f_tr = factor(ifelse(tr == 1, "trt", "ctrl"), levels = c("ctrl", "trt")),
    x = x,
    z = z,
    w = w,
    off = off,
    m_lin = m_lin,
    m_cnt = m_cnt,
    y_lin = y_lin,
    y_lin_noint = y_lin_noint,
    y_cnt = y_cnt,
    y_bin = y_bin,
    y_ord = y_ord
  )
}

test_that("feols + feols matches lm + lm with factor FEs (no interaction and with interaction)", {
  df <- make_panel(G = 15, T_len = 10, seed = 101)
  sims <- 400

  # 1. No interaction
  m_lm <- lm(m_lin ~ tr + x + z + id + period, data = df)
  y_lm <- lm(y_lin_noint ~ m_lin + tr + x + z + id + period, data = df)
  m_fe <- fixest::feols(m_lin ~ tr + x + z | id + period, data = df,
                        vcov = "iid", ssc = fixest::ssc(K.adj = TRUE),
                        fixef.tol = 1e-10, notes = FALSE)
  y_fe <- fixest::feols(y_lin_noint ~ m_lin + tr + x + z | id + period, data = df,
                        vcov = "iid", ssc = fixest::ssc(K.adj = TRUE),
                        fixef.tol = 1e-10, notes = FALSE)

  set.seed(1)
  res_lm <- mediate(m_lm, y_lm, treat = "tr", mediator = "m_lin", sims = sims)
  set.seed(1)
  res_fe <- mediate(m_fe, y_fe, treat = "tr", mediator = "m_lin", sims = sims)

  expect_s3_class(res_fe, "mediate")
  expect_false(res_fe$INT)
  expect_equal(res_fe$nobs, nrow(df))
  expect_equal(res_fe$d0, res_fe$d1, tolerance = 1e-12)
  expect_equal(res_fe$z0, res_fe$z1, tolerance = 1e-12)
  expect_equal(res_fe$d0, res_lm$d0, tolerance = 0.03)
  expect_equal(res_fe$z0, res_lm$z0, tolerance = 0.03)
  expect_equal(res_fe$tau.coef, res_lm$tau.coef, tolerance = 0.04)
  expect_equal(unname(res_fe$d0.ci), unname(res_lm$d0.ci), tolerance = 0.06)
  expect_equal(unname(res_fe$z0.ci), unname(res_lm$z0.ci), tolerance = 0.06)

  # summary() for feols without interaction should print single ACME/ADE rows
  s_txt <- capture.output(print(summary(res_fe)))
  expect_true(any(grepl("^ACME\\s", s_txt)))
  expect_false(any(grepl("ACME \\(control\\)", s_txt)))

  # plot() runs cleanly
  tf <- tempfile(fileext = ".pdf")
  grDevices::pdf(tf)
  on.exit({ grDevices::dev.off(); unlink(tf) }, add = TRUE)
  expect_silent(plot(res_fe))

  # 2. With T-M interaction + test.TMint() + test.modmed()
  m_lm_i <- lm(m_lin ~ tr * x + z + id + period, data = df)
  y_lm_i <- lm(y_lin ~ m_lin * tr + m_lin * x + tr * x + z + id + period, data = df)
  m_fe_i <- fixest::feols(m_lin ~ tr * x + z | id + period, data = df,
                          vcov = "iid", fixef.tol = 1e-10, notes = FALSE)
  y_fe_i <- fixest::feols(y_lin ~ m_lin * tr + m_lin * x + tr * x + z | id + period, data = df,
                          vcov = "iid", fixef.tol = 1e-10, notes = FALSE)

  set.seed(2)
  res_lm_i <- mediate(m_lm_i, y_lm_i, treat = "tr", mediator = "m_lin", sims = sims)
  set.seed(2)
  res_fe_i <- mediate(m_fe_i, y_fe_i, treat = "tr", mediator = "m_lin", sims = sims)

  expect_true(res_fe_i$INT)
  expect_equal(res_fe_i$d0, res_lm_i$d0, tolerance = 0.04)
  expect_equal(res_fe_i$d1, res_lm_i$d1, tolerance = 0.04)
  expect_equal(res_fe_i$z0, res_lm_i$z0, tolerance = 0.04)
  expect_equal(res_fe_i$z1, res_lm_i$z1, tolerance = 0.04)

  s_txt_i <- capture.output(print(summary(res_fe_i)))
  expect_true(any(grepl("ACME \\(control\\)", s_txt_i)))

  tm <- test.TMint(res_fe_i)
  expect_s3_class(tm, "htest")
  expect_true(is.finite(tm$p.value))

  mm <- test.modmed(res_fe_i, covariates.1 = list(x = -1), covariates.2 = list(x = 1), sims = 100)
  expect_s3_class(mm, "test.modmed.mediate")
  expect_equal(length(mm), 4L)
})

test_that("feols + fepois with all-zero separated FE groups matches lm + glm(poisson) with dummies", {
  df <- make_panel(G = 16, T_len = 10, seed = 202, zero_y_groups = c(1L, 2L, 3L))
  sims <- 400

  # Active-subset lm + glm(poisson) avoids glm's infinite-variance Hessian on separated zero dummies;
  # multiplying active-subset effects by (N_act / N_full) gives the exact full-sample benchmark
  # where separated zero groups have mu_i = 0 identically.
  df_act <- droplevels(df[!(df$id %in% c("1", "2", "3")), ])
  share_act <- nrow(df_act) / nrow(df)

  m_lm_act <- lm(m_lin ~ tr + x + id + period, data = df_act)
  y_glm_act <- glm(y_cnt ~ m_lin * tr + x + id + period,
                   family = poisson(link = "log"), data = df_act)

  m_fe <- fixest::feols(m_lin ~ tr + x | id + period, data = df,
                        vcov = "iid", fixef.tol = 1e-10, notes = FALSE)
  y_fep <- fixest::fepois(y_cnt ~ m_lin * tr + x | id + period, data = df,
                          vcov = "iid", fixef.tol = 1e-10, glm.tol = 1e-10, notes = FALSE)

  # Confirm fepois dropped separated all-zero groups while feols kept all rows
  expect_lt(nobs(y_fep), nobs(m_fe))
  expect_equal(nobs(m_fe), nrow(df))
  expect_equal(nobs(y_fep), nrow(df_act))

  # Should succeed automatically with dropobs = FALSE and treat separated rows as mu = 0
  set.seed(10)
  res_glm_act <- mediate(m_lm_act, y_glm_act, treat = "tr", mediator = "m_lin", sims = sims)
  set.seed(10)
  res_fep <- mediate(m_fe, y_fep, treat = "tr", mediator = "m_lin", sims = sims)

  expect_s3_class(res_fep, "mediate")
  expect_equal(res_fep$nobs, nrow(df))
  expect_equal(res_fep$d0, res_glm_act$d0 * share_act, tolerance = 0.08)
  expect_equal(res_fep$d1, res_glm_act$d1 * share_act, tolerance = 0.12)
  expect_equal(res_fep$z0, res_glm_act$z0 * share_act, tolerance = 0.08)
  expect_equal(res_fep$z1, res_glm_act$z1 * share_act, tolerance = 0.12)
  expect_equal(res_fep$tau.coef, res_glm_act$tau.coef * share_act, tolerance = 0.12)

  # fepois is nonlinear so summary() must show control/treated even without explicit T:M interaction
  y_fep_noint <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + period, data = df,
                                vcov = "iid", notes = FALSE)
  res_noint <- mediate(m_fe, y_fep_noint, treat = "tr", mediator = "m_lin", sims = 50)
  expect_false(res_noint$INT)
  s_txt <- capture.output(print(summary(res_noint)))
  expect_true(any(grepl("ACME \\(control\\)", s_txt)))
})

test_that("fepois + fepois and fepois + feols work including separated mediator groups", {
  df <- make_panel(G = 16, T_len = 10, seed = 303,
                   zero_y_groups = c(1L, 2L),
                   zero_m_groups = c(3L, 4L))

  m_fep <- fixest::fepois(m_cnt ~ tr + x | id + period, data = df, notes = FALSE)
  y_fep <- fixest::fepois(y_cnt ~ m_cnt + tr + x | id + period, data = df, notes = FALSE)
  y_fe  <- fixest::feols(y_lin_noint ~ m_cnt + tr + x | id + period, data = df, notes = FALSE)

  expect_lt(nobs(m_fep), nrow(df))
  expect_lt(nobs(y_fep), nrow(df))

  set.seed(20)
  res_pp <- mediate(m_fep, y_fep, treat = "tr", mediator = "m_cnt", sims = 100)
  expect_s3_class(res_pp, "mediate")
  expect_equal(res_pp$nobs, nrow(df))
  expect_true(all(is.finite(c(res_pp$d0, res_pp$d1, res_pp$z0, res_pp$z1, res_pp$tau.coef))))

  set.seed(21)
  res_po <- mediate(m_fep, y_fe, treat = "tr", mediator = "m_cnt", sims = 100)
  expect_s3_class(res_po, "mediate")
  expect_equal(res_po$nobs, nrow(df))
  expect_true(all(is.finite(c(res_po$d0, res_po$d1, res_po$z0, res_po$z1, res_po$tau.coef))))
  expect_equal(res_po$d0, res_po$d1, tolerance = 1e-12)
})

test_that("mixed stats and fixest pairs work (lm+fepois, feols+glm, feols+polr)", {
  df <- make_panel(G = 15, T_len = 10, seed = 404, zero_y_groups = c(1L))

  m_lm <- lm(m_lin ~ tr + x + id + period, data = df)
  y_fep <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + period, data = df, notes = FALSE)
  set.seed(30)
  r1 <- mediate(m_lm, y_fep, treat = "tr", mediator = "m_lin", sims = 80)
  expect_s3_class(r1, "mediate")
  expect_equal(r1$nobs, nrow(df))
  expect_true(is.finite(r1$tau.coef))

  m_fe <- fixest::feols(m_lin ~ tr + x | id + period, data = df, notes = FALSE)
  y_bin <- glm(y_bin ~ m_lin + tr + x, family = binomial("logit"), data = df)
  set.seed(31)
  r2 <- mediate(m_fe, y_bin, treat = "tr", mediator = "m_lin", sims = 80)
  expect_s3_class(r2, "mediate")
  expect_true(is.finite(r2$tau.coef))

  y_ord <- MASS::polr(y_ord ~ m_lin + tr + x, data = df, Hess = TRUE)
  set.seed(32)
  r3 <- suppressWarnings(
    mediate(m_fe, y_ord, treat = "tr", mediator = "m_lin", boot = TRUE, sims = 15)
  )
  expect_s3_class(r3, "mediate.order")
  expect_equal(length(r3$d0), 3L)
  expect_true(all(is.finite(r3$d0)))
})

test_that("single-regressor fixest models (K = 1, no intercept) work cleanly", {
  df <- make_panel(G = 15, T_len = 10, seed = 505)
  m1 <- fixest::feols(m_lin ~ tr | id + period, data = df, notes = FALSE)
  y1 <- fixest::feols(y_lin_noint ~ m_lin + tr | id + period, data = df, notes = FALSE)
  expect_equal(length(coef(m1)), 1L)

  set.seed(40)
  r <- mediate(m1, y1, treat = "tr", mediator = "m_lin", sims = 80)
  expect_s3_class(r, "mediate")
  expect_true(is.finite(r$d0) && is.finite(r$z0) && is.finite(r$tau.coef))

  # Also single-regressor outcome (K = 1 in model.y)
  y_only_m <- fixest::feols(y_lin_noint ~ m_lin | id + period, data = df, notes = FALSE)
  expect_equal(length(coef(y_only_m)), 1L)
  r_m <- mediate(m1, y_only_m, treat = "tr", mediator = "m_lin", sims = 60)
  expect_equal(r_m$z0, 0, tolerance = 1e-12)
  expect_true(is.finite(r_m$d0))
})

test_that("complex fixest features: combined ^ FEs, varying slopes, i(), weights, offsets, data.table", {
  df <- make_panel(G = 16, T_len = 10, seed = 606, zero_y_groups = c(1L))
  df$region <- factor(ifelse(as.integer(df$id) <= 8, "N", "S"))

  # 1. Combined FE (region^period) without fixef.keep_names = TRUE + varying slope (id[time_num])
  m_c <- fixest::feols(m_lin ~ tr + x | id[time_num] + region^period, data = df, notes = FALSE)
  y_c <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + region^period, data = df, notes = FALSE)

  set.seed(50)
  rc_qb <- mediate(m_c, y_c, treat = "tr", mediator = "m_lin", sims = 60)
  expect_s3_class(rc_qb, "mediate")
  expect_true(is.finite(rc_qb$tau.coef))

  set.seed(51)
  rc_bt <- mediate(m_c, y_c, treat = "tr", mediator = "m_lin", boot = TRUE, sims = 12)
  expect_s3_class(rc_bt, "mediate")
  expect_true(is.finite(rc_bt$tau.coef))

  # 2. fixest::i() factor treatment and i(f_tr, m_lin) interaction
  m_i <- fixest::feols(m_lin ~ i(f_tr, ref = "ctrl") + x | id + period, data = df, notes = FALSE)
  y_i <- fixest::feols(y_lin ~ i(f_tr, ref = "ctrl") + i(f_tr, m_lin, ref = "ctrl") + m_lin + x | id + period,
                       data = df, notes = FALSE)
  set.seed(52)
  ri <- mediate(m_i, y_i, treat = "f_tr", mediator = "m_lin",
                control.value = "ctrl", treat.value = "trt", sims = 80)
  expect_true(ri$INT)
  expect_true(is.finite(ri$d0) && is.finite(ri$d1))
  expect_gt(abs(ri$d1 - ri$d0), 1e-4)

  # 3. Prior weights and offset (both boot = FALSE and boot = TRUE)
  m_wo <- fixest::feols(m_lin ~ tr + x | id + period, data = df,
                        weights = ~w, offset = ~off, notes = FALSE)
  y_wo <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + period, data = df,
                         weights = ~w, offset = ~off, notes = FALSE)
  set.seed(53)
  rwo_qb <- mediate(m_wo, y_wo, treat = "tr", mediator = "m_lin", sims = 60)
  expect_true(all(is.finite(c(rwo_qb$d0, rwo_qb$z0, rwo_qb$tau.coef))))
  set.seed(54)
  rwo_bt <- mediate(m_wo, y_wo, treat = "tr", mediator = "m_lin", boot = TRUE, sims = 12)
  expect_true(all(is.finite(c(rwo_bt$d0, rwo_bt$z0, rwo_bt$tau.coef))))

  # 4. Non-affine mediator term (poly) exercises non-affine fallback cleanly
  y_poly <- fixest::feols(y_lin ~ poly(m_lin, 2) + tr + x | id + period, data = df, notes = FALSE)
  r_poly <- mediate(m_c, y_poly, treat = "tr", mediator = "m_lin", sims = 40)
  expect_true(all(is.finite(c(r_poly$d0, r_poly$z0, r_poly$tau.coef))))

  # 5. data.table input
  if (requireNamespace("data.table", quietly = TRUE)) {
    dt <- data.table::as.data.table(df)
    m_dt <- fixest::feols(m_lin ~ tr + x | id + period, data = dt, notes = FALSE)
    y_dt <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + period, data = dt, notes = FALSE)
    r_dt <- mediate(m_dt, y_dt, treat = "tr", mediator = "m_lin", sims = 50)
    expect_s3_class(r_dt, "mediate")
    expect_true(is.finite(r_dt$tau.coef))
  }
})

test_that("vcov options (stored cluster, two-way cluster, robustSE, cluster arg) and bootstrap perc/bca work", {
  df <- make_panel(G = 20, T_len = 10, seed = 707, zero_y_groups = c(1L, 2L))

  # Stored model-level clustering & two-way clustering
  m_cl1 <- fixest::feols(m_lin ~ tr + x | id + period, data = df, cluster = ~id, notes = FALSE)
  y_cl1 <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + period, data = df, cluster = ~id, notes = FALSE)

  m_cl2 <- fixest::feols(m_lin ~ tr + x | id + period, data = df, vcov = ~id + period, notes = FALSE)
  y_cl2 <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + period, data = df, vcov = ~id + period, notes = FALSE)

  set.seed(60)
  r_cl1 <- mediate(m_cl1, y_cl1, treat = "tr", mediator = "m_lin", sims = 100)
  set.seed(60)
  r_cl2 <- mediate(m_cl2, y_cl2, treat = "tr", mediator = "m_lin", sims = 100)
  expect_true(all(is.finite(c(r_cl1$d0.ci, r_cl2$d0.ci))))

  # robustSE = TRUE and cluster = vector / formula
  set.seed(61)
  r_hc <- mediate(m_cl1, y_cl1, treat = "tr", mediator = "m_lin", sims = 80, robustSE = TRUE)
  set.seed(61)
  r_vec <- mediate(m_cl1, y_cl1, treat = "tr", mediator = "m_lin", sims = 80, cluster = df$id)
  set.seed(61)
  r_fml <- mediate(m_cl1, y_cl1, treat = "tr", mediator = "m_lin", sims = 80, cluster = ~id)
  expect_equal(r_vec$d0, r_fml$d0, tolerance = 1e-12)
  expect_equal(unname(r_vec$d0.ci), unname(r_fml$d0.ci), tolerance = 1e-12)
  expect_true(all(is.finite(r_hc$d0.ci)))

  # Bootstrap perc and bca
  set.seed(62)
  r_perc <- mediate(m_cl1, y_cl1, treat = "tr", mediator = "m_lin",
                    boot = TRUE, boot.ci.type = "perc", sims = 20)
  set.seed(62)
  r_bca <- mediate(m_cl1, y_cl1, treat = "tr", mediator = "m_lin",
                   boot = TRUE, boot.ci.type = "bca", sims = 20)
  expect_true(all(is.finite(c(r_perc$d0, r_perc$d0.ci, r_perc$tau.coef))))
  expect_true(all(is.finite(c(r_bca$d0, r_bca$d0.ci, r_bca$tau.coef))))
})

test_that("dropobs = TRUE aligns mismatched NAs and cascading FE singletons", {
  df <- make_panel(G = 16, T_len = 8, seed = 808, zero_y_groups = c(1L))
  # Introduce NAs in y_cnt that leave one group with only 1 non-NA row (a cascading singleton)
  df$y_cnt[df$id == "2"][-1] <- NA
  df$m_lin[50] <- NA

  m_fe <- fixest::feols(m_lin ~ tr + x | id + period, data = df, notes = FALSE)
  y_fep <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + period, data = df, notes = FALSE)

  # Should error with dropobs = FALSE
  expect_error(
    mediate(m_fe, y_fep, treat = "tr", mediator = "m_lin", sims = 30),
    "dropobs = TRUE"
  )

  # Should succeed with dropobs = TRUE (preserving all-zero id==1 while dropping NA/singleton id==2 and row 50)
  set.seed(70)
  res <- mediate(m_fe, y_fep, treat = "tr", mediator = "m_lin", sims = 60,
                 dropobs = TRUE, cluster = df$id)
  expect_s3_class(res, "mediate")
  expect_equal(res$nobs, nrow(df) - 8L - 1L)
  expect_true(all(is.finite(c(res$d0, res$z0, res$tau.coef))))
})

test_that("unsupported fixest variants and collinearity raise informative errors/warnings", {
  df <- make_panel(G = 12, T_len = 8, seed = 909)
  m_ok <- fixest::feols(m_lin ~ tr + x | id + period, data = df, notes = FALSE)

  # fixest_multi
  m_multi <- fixest::feols(m_lin ~ tr + sw(x, z) | id + period, data = df, notes = FALSE)
  expect_error(mediate(m_multi, m_ok, treat = "tr", mediator = "m_lin"), "fixest_multi")

  # IV model
  m_iv <- fixest::feols(y_lin ~ x | id + period | m_lin ~ z, data = df, notes = FALSE)
  expect_error(mediate(m_ok, m_iv, treat = "tr", mediator = "m_lin"), "IV")

  # Unsupported fixest method (fenegbin)
  m_nb <- suppressWarnings(fixest::fenegbin(y_cnt ~ m_lin + tr + x | id, data = df, notes = FALSE))
  expect_error(mediate(m_ok, m_nb, treat = "tr", mediator = "m_lin"), "unsupported fixest method")

  # Treatment inside fixed-effects part
  m_fe_tr <- fixest::feols(m_lin ~ x | id[tr] + period, data = df, notes = FALSE)
  expect_error(mediate(m_fe_tr, m_ok, treat = "tr", mediator = "m_lin"), "fixed-effects part")

  # Missing interaction treatment not in model coefficients raises clear error
  y_ok <- fixest::feols(y_lin ~ m_lin + tr + x | id + period, data = df, notes = FALSE)
  expect_error(mediate(m_ok, y_ok, treat = "tr:x", mediator = "m_lin"), "not found in model coefficients")
  expect_error(mediate(m_ok, y_ok, treat = "nonexistent_col", mediator = "m_lin"), "not found as a column")

  # Collinear treatment absorbed by FE triggers warning and returns cleanly (no NaN pval crash)
  df$tr_id <- as.numeric(as.integer(df$id) <= 6)
  m_col <- suppressMessages(fixest::feols(m_lin ~ tr_id + x | id + period, data = df, notes = FALSE))
  y_col <- suppressMessages(fixest::feols(y_lin ~ m_lin + tr_id + x | id + period, data = df, notes = FALSE))
  res_col <- expect_warning(
    mediate(m_col, y_col, treat = "tr_id", mediator = "m_lin", sims = 20),
    "collinearity"
  )
  expect_equal(res_col$d0, 0)
  expect_equal(res_col$z0, 0)
  expect_true(is.na(res_col$n0.p))
})

test_that("shift-share interacted treatment ('ln_tin:orig_ln_n_3t') matches explicit product column", {
  set.seed(1111)
  G <- 18; T_len <- 12; N <- G * T_len
  id <- factor(rep(seq_len(G), each = T_len))
  period <- factor(rep(seq_len(T_len), times = G))
  ln_tin <- rep(rnorm(T_len, 2.5, 0.4), times = G)
  ln_gold <- rep(rnorm(T_len, 4.0, 0.3), times = G)
  orig_ln_n_3t <- rep(runif(G, 0, 2), each = T_len)
  orig_ln_n_gold <- rep(runif(G, 0, 2), each = T_len)
  tin_exp <- ln_tin * orig_ln_n_3t
  gold_exp <- ln_gold * orig_ln_n_gold
  fe_m <- rnorm(G, 0, 0.3)[as.integer(id)] + rnorm(T_len, 0, 0.2)[as.integer(period)]
  fe_y <- rnorm(G, 0, 0.3)[as.integer(id)] + rnorm(T_len, 0, 0.2)[as.integer(period)]

  orig_ln_violciv <- 0.55 * tin_exp + 0.25 * gold_exp + 0.1 * ln_tin * orig_ln_n_gold + fe_m + rnorm(N, sd = 0.4)
  movement <- 0.45 * orig_ln_violciv + 0.30 * tin_exp + 0.15 * gold_exp + 0.05 * ln_gold * orig_ln_n_3t + fe_y + rnorm(N, sd = 0.4)
  lam_y <- exp(0.35 * orig_ln_violciv + 0.30 * tin_exp + 0.15 * tin_exp * orig_ln_violciv +
                 0.10 * gold_exp + fe_y - 0.5)
  lam_y[as.integer(id) <= 2L] <- 0
  n_idps <- rpois(N, lam_y)

  df <- data.frame(
    id = id, period = period,
    ln_tin = ln_tin, ln_gold = ln_gold,
    orig_ln_n_3t = orig_ln_n_3t, orig_ln_n_gold = orig_ln_n_gold,
    tin_exp = tin_exp,
    orig_ln_violciv = orig_ln_violciv,
    movement = movement,
    n_idps = n_idps
  )

  # 1. feols + feols: matches explicit column AND exact Baron-Kenny decomposition (c - c' = a * b)
  m_exp <- fixest::feols(orig_ln_violciv ~ tin_exp + ln_gold:orig_ln_n_gold +
                           ln_tin:orig_ln_n_gold + ln_gold:orig_ln_n_3t | id + period,
                         data = df, cluster = ~id, notes = FALSE)
  y_exp <- fixest::feols(movement ~ orig_ln_violciv + tin_exp + ln_gold:orig_ln_n_gold +
                           ln_tin:orig_ln_n_gold + ln_gold:orig_ln_n_3t | id + period,
                         data = df, cluster = ~id, notes = FALSE)

  m_int <- fixest::feols(orig_ln_violciv ~ ln_tin:orig_ln_n_3t + ln_gold:orig_ln_n_gold +
                           ln_tin:orig_ln_n_gold + ln_gold:orig_ln_n_3t | id + period,
                         data = df, cluster = ~id, notes = FALSE)
  y_int <- fixest::feols(movement ~ orig_ln_violciv + ln_tin:orig_ln_n_3t + ln_gold:orig_ln_n_gold +
                           ln_tin:orig_ln_n_gold + ln_gold:orig_ln_n_3t | id + period,
                         data = df, cluster = ~id, notes = FALSE)
  y_tot <- fixest::feols(movement ~ ln_tin:orig_ln_n_3t + ln_gold:orig_ln_n_gold +
                           ln_tin:orig_ln_n_gold + ln_gold:orig_ln_n_3t | id + period,
                         data = df, cluster = ~id, notes = FALSE)

  set.seed(101)
  r_exp <- mediate(m_exp, y_exp, treat = "tin_exp", mediator = "orig_ln_violciv", sims = 200)
  set.seed(101)
  r_int <- mediate(m_int, y_int, treat = "ln_tin:orig_ln_n_3t", mediator = "orig_ln_violciv", sims = 200)
  set.seed(101)
  r_rev <- mediate(m_int, y_int, treat = "orig_ln_n_3t:ln_tin", mediator = "orig_ln_violciv", sims = 200)

  expect_equal(r_int$d0, r_exp$d0, tolerance = 1e-12)
  expect_equal(r_int$z0, r_exp$z0, tolerance = 1e-12)
  expect_equal(r_int$tau.coef, r_exp$tau.coef, tolerance = 1e-12)
  expect_equal(unname(r_int$d0.ci), unname(r_exp$d0.ci), tolerance = 1e-12)
  expect_equal(r_rev$d0, r_exp$d0, tolerance = 1e-12)

  # Exact Baron-Kenny / Gelbach check (total = direct + a * b)
  a_hat <- unname(coef(m_int)[["ln_tin:orig_ln_n_3t"]])
  b_hat <- unname(coef(y_int)[["orig_ln_violciv"]])
  dir_hat <- unname(coef(y_int)[["ln_tin:orig_ln_n_3t"]])
  tot_hat <- unname(coef(y_tot)[["ln_tin:orig_ln_n_3t"]])
  expect_equal(r_int$d0, a_hat * b_hat, tolerance = 0.03)
  expect_equal(r_int$z0, dir_hat, tolerance = 0.03)
  expect_equal(r_int$tau.coef, tot_hat, tolerance = 0.03)

  # 2. feols + fepois with 3-way T:M interaction (ln_tin:orig_ln_n_3t:orig_ln_violciv) & separated zeros
  yp_exp <- fixest::fepois(n_idps ~ orig_ln_violciv + tin_exp + ln_gold:orig_ln_n_gold +
                             ln_tin:orig_ln_n_gold + ln_gold:orig_ln_n_3t +
                             tin_exp:orig_ln_violciv | id + period,
                           data = df, cluster = ~id, notes = FALSE)
  yp_int <- fixest::fepois(n_idps ~ orig_ln_violciv + ln_tin:orig_ln_n_3t + ln_gold:orig_ln_n_gold +
                             ln_tin:orig_ln_n_gold + ln_gold:orig_ln_n_3t +
                             ln_tin:orig_ln_n_3t:orig_ln_violciv | id + period,
                           data = df, cluster = ~id, notes = FALSE)

  set.seed(102)
  rp_exp <- mediate(m_exp, yp_exp, treat = "tin_exp", mediator = "orig_ln_violciv", sims = 150)
  set.seed(102)
  rp_int <- mediate(m_int, yp_int, treat = "ln_tin:orig_ln_n_3t", mediator = "orig_ln_violciv", sims = 150)

  expect_true(rp_int$INT)
  expect_equal(rp_int$d0, rp_exp$d0, tolerance = 1e-11)
  expect_equal(rp_int$d1, rp_exp$d1, tolerance = 1e-11)
  expect_equal(rp_int$z0, rp_exp$z0, tolerance = 1e-11)
  expect_equal(rp_int$z1, rp_exp$z1, tolerance = 1e-11)

  # Bootstrap also matches for interacted treatment
  set.seed(103)
  rpb_exp <- mediate(m_exp, yp_exp, treat = "tin_exp", mediator = "orig_ln_violciv",
                     boot = TRUE, sims = 10)
  set.seed(103)
  rpb_int <- mediate(m_int, yp_int, treat = "ln_tin:orig_ln_n_3t", mediator = "orig_ln_violciv",
                     boot = TRUE, sims = 10)
  expect_equal(rpb_int$d0, rpb_exp$d0, tolerance = 1e-11)
  expect_equal(rpb_int$z0, rpb_exp$z0, tolerance = 1e-11)
  expect_equal(rpb_int$tau.coef, rpb_exp$tau.coef, tolerance = 1e-11)
})

test_that("group-level zone-month mediator (o0) + dyadic outcome (d0) works with shift-share treat", {
  set.seed(2026)
  n_orig <- 12
  n_dest <- 10
  n_t <- 10
  origins <- sprintf("O%02d", seq_len(n_orig))
  dests <- sprintf("D%02d", seq_len(n_dest))
  months <- sprintf("2022-%02d", seq_len(n_t))

  # Zone x month panel o0 (120 rows)
  o0 <- expand.grid(origin = origins, year_month = months, stringsAsFactors = FALSE)
  o0$t <- match(o0$year_month, months)
  o0$ln_tin <- rep(rnorm(n_t, 2.5, 0.35), each = n_orig)
  o0$ln_gold <- rep(rnorm(n_t, 4.0, 0.25), each = n_orig)
  o0$orig_ln_n_3t <- rep(runif(n_orig, 0, 2), times = n_t)
  o0$orig_ln_n_gold <- rep(runif(n_orig, 0, 2), times = n_t)
  o0$orig_ln_n_sites <- log1p(exp(o0$orig_ln_n_3t) + exp(o0$orig_ln_n_gold))
  fe_o <- rnorm(n_orig, 0, 0.3)[match(o0$origin, origins)]
  fe_t <- rnorm(n_t, 0, 0.2)[o0$t]
  o0$orig_ln_violciv <- 0.6 * o0$ln_tin * o0$orig_ln_n_3t +
    0.2 * o0$ln_gold * o0$orig_ln_n_gold + fe_o + fe_t + rnorm(nrow(o0), sd = 0.35)

  # Dyadic origin x destination x month panel d0 (1,200 rows)
  d0 <- expand.grid(origin = origins, destination = dests, year_month = months,
                    stringsAsFactors = FALSE)
  d0$dyad_id <- paste(d0$origin, d0$destination, sep = "_")
  idx_o <- match(paste(d0$origin, d0$year_month), paste(o0$origin, o0$year_month))
  for (col in c("t", "ln_tin", "ln_gold", "orig_ln_n_3t", "orig_ln_n_gold",
                "orig_ln_n_sites", "orig_ln_violciv")) {
    d0[[col]] <- o0[[col]][idx_o]
  }
  dyad_fe <- rnorm(n_orig * n_dest, 0, 0.4)
  names(dyad_fe) <- unique(d0$dyad_id)
  lam_d <- exp(0.45 * d0$orig_ln_violciv + 0.35 * d0$ln_tin * d0$orig_ln_n_3t +
                 0.15 * d0$ln_gold * d0$orig_ln_n_gold + dyad_fe[d0$dyad_id] - 0.6)
  # Separate 20% of dyads (all-zero flows)
  zero_dyads <- unique(d0$dyad_id)[seq_len(24)]
  lam_d[d0$dyad_id %in% zero_dyads] <- 0
  d0$n_idps <- rpois(nrow(d0), lam_d)

  m_o0 <- fixest::feols(
    orig_ln_violciv ~ ln_tin:orig_ln_n_3t + ln_gold:orig_ln_n_gold |
      origin[t] + year_month[orig_ln_n_sites],
    data = o0, cluster = ~origin + year_month, notes = FALSE
  )
  y_d0 <- fixest::fepois(
    n_idps ~ ln_tin:orig_ln_n_3t + ln_gold:orig_ln_n_gold + orig_ln_violciv |
      dyad_id + destination^year_month + year_month[orig_ln_n_sites],
    data = d0, cluster = ~origin, notes = FALSE
  )

  expect_lt(nobs(m_o0), nobs(y_d0))
  expect_lt(nobs(y_d0), nrow(d0))

  # 1. Auto-detected keys (origin, year_month) from m_o0 fixed effects
  set.seed(201)
  res_auto <- expect_message(
    mediate(m_o0, y_d0, treat = "ln_tin:orig_ln_n_3t", mediator = "orig_ln_violciv", sims = 80),
    "Mapping group-level mediator"
  )
  # 2. Explicit group.out keys give identical result
  set.seed(201)
  res_expl <- mediate(m_o0, y_d0, treat = "ln_tin:orig_ln_n_3t", mediator = "orig_ln_violciv",
                      group.out = c("origin", "year_month"), sims = 80)

  expect_s3_class(res_auto, "mediate")
  expect_equal(res_auto$nobs, nrow(d0))
  expect_equal(res_auto$d0, res_expl$d0, tolerance = 1e-12)
  expect_equal(res_auto$z0, res_expl$z0, tolerance = 1e-12)
  expect_equal(res_auto$tau.coef, res_expl$tau.coef, tolerance = 1e-12)
  expect_true(all(is.finite(c(res_auto$d0, res_auto$d1, res_auto$z0, res_auto$z1, res_auto$tau.coef))))
  expect_gt(res_auto$d.avg, 0)

  # 3. Group-level bootstrap (boot = TRUE)
  set.seed(202)
  res_bt <- mediate(m_o0, y_d0, treat = "ln_tin:orig_ln_n_3t", mediator = "orig_ln_violciv",
                    group.out = ~origin + year_month, boot = TRUE, sims = 10)
  expect_s3_class(res_bt, "mediate")
  expect_true(all(is.finite(c(res_bt$d0, res_bt$z0, res_bt$tau.coef))))

  # 4. dropobs = TRUE when an origin-month has NA in o0
  o0_na <- o0
  o0_na$orig_ln_violciv[1L] <- NA
  m_o0_na <- fixest::feols(
    orig_ln_violciv ~ ln_tin:orig_ln_n_3t + ln_gold:orig_ln_n_gold |
      origin + year_month,
    data = o0_na, notes = FALSE
  )
  expect_error(
    mediate(m_o0_na, y_d0, treat = "ln_tin:orig_ln_n_3t", mediator = "orig_ln_violciv",
            group.out = c("origin", "year_month"), sims = 20),
    "dropobs = TRUE"
  )
  res_drop <- mediate(m_o0_na, y_d0, treat = "ln_tin:orig_ln_n_3t", mediator = "orig_ln_violciv",
                      group.out = c("origin", "year_month"), dropobs = TRUE, sims = 40)
  expect_equal(res_drop$nobs, nrow(d0) - n_dest)
  expect_true(is.finite(res_drop$tau.coef))
})

test_that("large panel (100k rows x 30 unused cols) runs fast with minimal-column extraction", {
  set.seed(3030)
  G <- 200; T_len <- 500; N <- G * T_len
  id <- rep(seq_len(G), each = T_len)
  period <- rep(seq_len(T_len), times = G)
  tr <- rbinom(N, 1, 0.5)
  x <- rnorm(N)
  m_lin <- 0.5 * tr + 0.2 * x + rnorm(N, sd = 0.5)
  lam <- exp(0.3 * m_lin + 0.4 * tr - 0.5)
  lam[id <= 100L] <- 0  # 50% separated zeros
  y_cnt <- rpois(N, lam)

  big_df <- data.frame(id = id, period = period, tr = tr, x = x, m_lin = m_lin, y_cnt = y_cnt)
  # Add 30 unused columns to verify minimal-column extraction avoids copying them
  for (k in seq_len(30L)) {
    big_df[[paste0("unused_", k)]] <- numeric(N)
  }

  m_big <- fixest::feols(m_lin ~ tr + x | id + period, data = big_df, cluster = ~id, notes = FALSE)
  y_big <- fixest::fepois(y_cnt ~ m_lin + tr + x | id + period, data = big_df, cluster = ~id, notes = FALSE)

  t0 <- proc.time()[["elapsed"]]
  res_big <- mediate(m_big, y_big, treat = "tr", mediator = "m_lin", sims = 100, long = FALSE)
  elapsed <- proc.time()[["elapsed"]] - t0

  expect_s3_class(res_big, "mediate")
  expect_equal(res_big$nobs, N)
  expect_true(all(is.finite(c(res_big$d0, res_big$d1, res_big$z0, res_big$z1, res_big$tau.coef))))
  expect_lt(elapsed, 30)
})

test_that("fixest i() double-colon treatment and l(log(M+1), 1L) panel lag work with gaps and separated zeros", {
  set.seed(4040)
  `%notin%` <- Negate(`%in%`)
  origins <- sprintf("O%02d", 1:8)
  dests <- sprintf("D%02d", 1:6)
  ym_all <- c(
    "Jan 2022", "Feb 2022", "Mar 2022", "Apr 2022", "May 2022", "Jun 2022",
    "Jul 2022", "Aug 2022", "Sep 2022", "Oct 2022", "Nov 2022", "Dec 2022",
    "Jan 2023", "Feb 2023", "Mar 2023", "Apr 2023", "May 2023"
  )
  n_o <- length(origins); n_d <- length(dests); n_t <- length(ym_all)

  o0 <- expand.grid(origin = origins, year_month = ym_all, stringsAsFactors = FALSE)
  o0$t <- match(o0$year_month, ym_all) - 1L
  o0$orig_3t_q3 <- rep(c(0L, 0L, 1L, 1L, 2L, 2L, 2L, 1L), times = n_t)
  o0$orig_gold_q3 <- rep(c(0L, 1L, 2L, 0L, 1L, 2L, 0L, 1L), times = n_t)
  ln_tin_t <- rnorm(n_t, 2.5, 0.35)
  ln_gold_t <- rnorm(n_t, 4.0, 0.25)
  o0$ln_tin <- ln_tin_t[o0$t + 1L]
  o0$ln_gold <- ln_gold_t[o0$t + 1L]
  lam_m <- exp(
    0.35 * o0$ln_tin * (o0$orig_3t_q3 == 2L) +
      0.15 * o0$ln_tin * (o0$orig_3t_q3 == 1L) +
      0.20 * o0$ln_gold * (o0$orig_gold_q3 == 2L) +
      0.2
  )
  o0$orig_total_events <- rpois(nrow(o0), lam_m)

  d0 <- expand.grid(origin = origins, destination = dests, year_month = ym_all,
                    stringsAsFactors = FALSE)
  d0$dyad_id <- paste(d0$origin, d0$destination, sep = "_")
  idx_o <- match(paste(d0$origin, d0$year_month), paste(o0$origin, o0$year_month))
  for (col in c("t", "orig_3t_q3", "orig_gold_q3", "ln_tin", "ln_gold", "orig_total_events")) {
    d0[[col]] <- o0[[col]][idx_o]
  }
  # Construct lagged mediator for true DGP
  d0 <- d0[order(d0$dyad_id, d0$t), ]
  lag_m <- ave(d0$orig_total_events, d0$dyad_id, FUN = function(z) c(NA_real_, z[-length(z)]))
  lam_y <- exp(
    0.55 * log(ifelse(is.na(lag_m), 0, lag_m) + 1) +
      0.40 * d0$ln_tin * (d0$orig_3t_q3 == 2L) +
      0.15 * d0$ln_gold * (d0$orig_gold_q3 == 2L) - 0.3
  )
  # Separate 20% of dyads (all-zero outcome)
  zero_dyads <- unique(d0$dyad_id)[1:10]
  lam_y[d0$dyad_id %in% zero_dyads] <- 0
  d0$n_idps <- rpois(nrow(d0), lam_y)
  # Shuffle row order to ensure panel lag indexing does not assume sorted input
  d0 <- d0[sample(nrow(d0)), ]
  rownames(d0) <- NULL

  d_filt <- d0[d0$year_month %notin% c("Oct 2022", "Nov 2022", "Dec 2022"), ]
  o_filt <- o0[o0$year_month %notin% c("Oct 2022", "Nov 2022", "Dec 2022"), ]

  m_mediator <- fixest::fepois(
    orig_total_events ~
      ln_tin:i(orig_3t_q3, ref = 0) +
      ln_gold:i(orig_gold_q3, ref = 0) |
      origin^destination + destination^year_month + year_month,
    data = d_filt,
    cluster = ~origin,
    panel.id = ~dyad_id + t,
    notes = FALSE
  )

  m_out <- fixest::fepois(
    n_idps ~
      ln_tin:i(orig_3t_q3, ref = 0) +
      ln_gold:i(orig_gold_q3, ref = 0) + l(log(orig_total_events + 1), 1L) |
      origin^destination + destination^year_month + year_month,
    data = d_filt,
    cluster = ~origin,
    panel.id = ~dyad_id + t,
    notes = FALSE
  )

  expect_lt(nobs(m_out), nobs(m_mediator))

  # 1. Same-level dyadic models with dropobs = FALSE and dropobs = TRUE
  set.seed(401)
  res <- mediate(
    m_mediator, m_out,
    treat = "ln_tin:orig_3t_q3::2",
    mediator = "orig_total_events",
    control.value = 0, treat.value = 1,
    sims = 100
  )
  set.seed(401)
  res_drop <- mediate(
    m_mediator, m_out,
    treat = "ln_tin:orig_3t_q3::2",
    mediator = "orig_total_events",
    control.value = 0, treat.value = 1,
    dropobs = TRUE,
    sims = 100
  )

  expect_s3_class(res, "mediate")
  expect_false(res$INT)
  # Excluded periods in m_out: t = 0 (Jan 2022) and post-gap Jan 2023 => 12 valid months
  expect_equal(res$nobs, n_o * n_d * 12L)
  expect_true(all(is.finite(c(res$d0, res$d1, res$z0, res$z1, res$tau.coef))))
  expect_gt(res$d.avg, 0)
  expect_equal(res_drop$d0, res$d0, tolerance = 1e-12)
  expect_equal(res_drop$z0, res$z0, tolerance = 1e-12)
  expect_equal(res_drop$tau.coef, res$tau.coef, tolerance = 1e-12)
  expect_output(print(summary(res)), "Causal Mediation Analysis")

  # 2. Group-level mediator (o_filt) paired with lagged dyadic outcome (d_filt)
  m_med_o0 <- fixest::fepois(
    orig_total_events ~
      ln_tin:i(orig_3t_q3, ref = 0) +
      ln_gold:i(orig_gold_q3, ref = 0) |
      origin + year_month,
    data = o_filt,
    cluster = ~origin,
    notes = FALSE
  )
  set.seed(402)
  res_grp <- mediate(
    m_med_o0, m_out,
    treat = "ln_tin:orig_3t_q3::2",
    mediator = "orig_total_events",
    group.out = c("origin", "year_month"),
    control.value = 0, treat.value = 1,
    sims = 80
  )
  set.seed(402)
  res_grp_drop <- mediate(
    m_med_o0, m_out,
    treat = "ln_tin:orig_3t_q3::2",
    mediator = "orig_total_events",
    group.out = c("origin", "year_month"),
    control.value = 0, treat.value = 1,
    dropobs = TRUE,
    sims = 80
  )
  expect_s3_class(res_grp, "mediate")
  expect_equal(res_grp$nobs, n_o * n_d * 12L)
  expect_true(all(is.finite(c(res_grp$d0, res_grp$d1, res_grp$z0, res_grp$z1, res_grp$tau.coef))))
  expect_equal(res_grp_drop$d0, res_grp$d0, tolerance = 1e-12)
  expect_equal(res_grp_drop$tau.coef, res_grp$tau.coef, tolerance = 1e-12)

  # 3. Clear error on boot = TRUE with l()/f() panel lags
  expect_error(
    mediate(m_mediator, m_out, treat = "ln_tin:orig_3t_q3::2",
            mediator = "orig_total_events", boot = TRUE, sims = 5),
    "boot = FALSE"
  )

  # 4. Exact numerical equivalence: fast lag basis vs manual pre-lagged column on fixest::panel()
  d_pan <- fixest::panel(d_filt, ~dyad_id + t)
  m_out_pan <- fixest::fepois(
    n_idps ~
      ln_tin:i(orig_3t_q3, ref = 0) +
      ln_gold:i(orig_gold_q3, ref = 0) + l(log(orig_total_events + 1), 1L) |
      origin^destination + destination^year_month + year_month,
    data = d_pan,
    cluster = ~origin,
    notes = FALSE
  )
  set.seed(401)
  res_pan <- mediate(
    m_mediator, m_out_pan,
    treat = "ln_tin:orig_3t_q3::2",
    mediator = "orig_total_events",
    control.value = 0, treat.value = 1,
    sims = 100
  )
  expect_equal(res_pan$d0, res$d0, tolerance = 1e-12)
  expect_equal(res_pan$z0, res$z0, tolerance = 1e-12)

  # 5. Multi-lag fallback (l(log(M+1), 1L) + l(log(M+1), 2L)) and T:M interaction detection
  m_out_2lag <- fixest::fepois(
    n_idps ~
      ln_tin:i(orig_3t_q3, ref = 0) +
      ln_gold:i(orig_gold_q3, ref = 0) +
      l(log(orig_total_events + 1), 1L) + l(log(orig_total_events + 1), 2L) |
      origin^destination + destination^year_month + year_month,
    data = d_filt,
    cluster = ~origin,
    panel.id = ~dyad_id + t,
    notes = FALSE
  )
  set.seed(403)
  res_2lag <- mediate(
    m_mediator, m_out_2lag,
    treat = "ln_tin:orig_3t_q3::2",
    mediator = "orig_total_events",
    control.value = 0, treat.value = 1,
    sims = 20
  )
  expect_s3_class(res_2lag, "mediate")
  expect_true(all(is.finite(c(res_2lag$d0, res_2lag$d1, res_2lag$z0, res_2lag$z1, res_2lag$tau.coef))))

  # 6. T:M interaction with i() and l(log(M+1), 1L) sets INT = TRUE
  m_out_tm <- fixest::fepois(
    n_idps ~
      ln_tin:i(orig_3t_q3, ref = 0) * l(log(orig_total_events + 1), 1L) +
      ln_gold:i(orig_gold_q3, ref = 0) |
      origin^destination + destination^year_month + year_month,
    data = d_filt,
    cluster = ~origin,
    panel.id = ~dyad_id + t,
    notes = FALSE
  )
  set.seed(404)
  res_tm <- mediate(
    m_mediator, m_out_tm,
    treat = "ln_tin:orig_3t_q3::2",
    mediator = "orig_total_events",
    control.value = 0, treat.value = 1,
    sims = 40
  )
  expect_true(res_tm$INT)
  expect_true(all(is.finite(c(res_tm$d0, res_tm$d1, res_tm$z0, res_tm$z1))))
})

test_that("concentrated-FE demeaning makes Quasi-Bayesian simulation invariant to covariate level shifts", {
  set.seed(5051)
  G <- 18L; T_p <- 10L; N <- G * T_p
  df <- data.frame(
    id = factor(rep(seq_len(G), each = T_p)),
    tt = factor(rep(seq_len(T_p), times = G)),
    s1 = rnorm(N),
    s2 = rnorm(N, 2, 1),
    tr = rbinom(N, 1, 0.5),
    x_zero = rnorm(N, 0, 0.3)
  )
  df$x_big <- df$x_zero + 100  # pure level shift absorbed by fixed effects
  df$m <- 0.5 * df$tr + 0.3 * df$x_zero + rnorm(N, 0, 0.4)
  df$y <- rpois(N, exp(0.4 * df$m + 0.5 * df$tr + 0.2 * df$x_zero - 0.3))

  # 1. Two-way FE: exact invariance to +100 shift and agreement with LSDV lm + glm
  fm0 <- fixest::feols(m ~ tr + x_zero | id + tt, data = df, notes = FALSE)
  fy0 <- fixest::fepois(y ~ m + tr + x_zero | id + tt, data = df, notes = FALSE)
  fm100 <- fixest::feols(m ~ tr + x_big | id + tt, data = df, notes = FALSE)
  fy100 <- fixest::fepois(y ~ m + tr + x_big | id + tt, data = df, notes = FALSE)

  set.seed(501)
  r_fx0 <- mediate(fm0, fy0, treat = "tr", mediator = "m", sims = 200)
  set.seed(501)
  r_fx100 <- mediate(fm100, fy100, treat = "tr", mediator = "m", sims = 200)

  expect_equal(r_fx100$d0, r_fx0$d0, tolerance = 1e-8)
  expect_equal(r_fx100$d1, r_fx0$d1, tolerance = 1e-8)
  expect_equal(r_fx100$z0, r_fx0$z0, tolerance = 1e-8)
  expect_equal(r_fx100$z1, r_fx0$z1, tolerance = 1e-8)
  expect_equal(r_fx100$tau.coef, r_fx0$tau.coef, tolerance = 1e-8)
  expect_equal(unname(r_fx100$d0.ci), unname(r_fx0$d0.ci), tolerance = 1e-8)
  expect_equal(unname(r_fx100$z0.ci), unname(r_fx0$z0.ci), tolerance = 1e-8)

  gm0 <- lm(m ~ tr + x_zero + id + tt, data = df)
  gy0 <- glm(y ~ m + tr + x_zero + id + tt, family = poisson, data = df)
  set.seed(501)
  r_glm0 <- mediate(gm0, gy0, treat = "tr", mediator = "m", sims = 200)
  expect_equal(r_fx100$d0, r_glm0$d0, tolerance = 0.08)
  expect_equal(r_fx100$z0, r_glm0$z0, tolerance = 0.15)
  expect_equal(r_fx100$tau.coef, r_glm0$tau.coef, tolerance = 0.15)

  # 2. Two varying slopes (reordered by fixest): exact invariance to +100 shift
  fm_s0 <- fixest::feols(m ~ tr + x_zero | tt[s1] + id[s2], data = df, notes = FALSE)
  fy_s0 <- fixest::fepois(y ~ m + tr + x_zero | tt[s1] + id[s2], data = df, notes = FALSE)
  fm_s100 <- fixest::feols(m ~ tr + x_big | tt[s1] + id[s2], data = df, notes = FALSE)
  fy_s100 <- fixest::fepois(y ~ m + tr + x_big | tt[s1] + id[s2], data = df, notes = FALSE)

  set.seed(502)
  r_s0 <- mediate(fm_s0, fy_s0, treat = "tr", mediator = "m", sims = 100)
  set.seed(502)
  r_s100 <- mediate(fm_s100, fy_s100, treat = "tr", mediator = "m", sims = 100)
  expect_equal(r_s100$d0, r_s0$d0, tolerance = 1e-7)
  expect_equal(r_s100$z0, r_s0$z0, tolerance = 1e-7)
  expect_equal(r_s100$tau.coef, r_s0$tau.coef, tolerance = 1e-7)
  expect_equal(unname(r_s100$d0.ci), unname(r_s0$d0.ci), tolerance = 1e-7)
})

test_that("plot.mediate succeeds on fepois + i() + l() models, zero effects, and extreme out-of-support warnings", {
  set.seed(6060)
  n_o <- 8L; n_d <- 5L; n_t <- 10L
  d <- expand.grid(origin = sprintf("O%02d", seq_len(n_o)),
                   destination = sprintf("D%02d", seq_len(n_d)),
                   t = seq_len(n_t), stringsAsFactors = FALSE)
  d$dyad_id <- paste(d$origin, d$destination, sep = "_")
  d$year_month <- sprintf("2022-%02d", d$t)
  d$orig_3t_q3 <- rep(c(0L, 0L, 1L, 1L, 2L, 2L, 2L, 1L), times = n_d * n_t)
  d$orig_gold_q3 <- rep(c(0L, 1L, 2L, 0L, 1L, 2L, 0L, 1L), times = n_d * n_t)
  ln_tin_t <- rnorm(n_t, 5.4, 0.2)
  ln_gold_t <- rnorm(n_t, 5.4, 0.2)
  d$ln_tin <- ln_tin_t[d$t]
  d$ln_gold <- ln_gold_t[d$t]
  d$orig_total_events <- rpois(nrow(d), exp(0.4 * (d$ln_tin - 5.4) * (d$orig_3t_q3 == 2L) +
                                              0.2 * (d$ln_gold - 5.4) * (d$orig_gold_q3 == 2L) + 0.5))
  d <- d[order(d$dyad_id, d$t), ]
  lag_m <- ave(d$orig_total_events, d$dyad_id, FUN = function(z) c(NA_real_, z[-length(z)]))
  d$n_idps <- rpois(nrow(d), exp(0.4 * log(ifelse(is.na(lag_m), 0, lag_m) + 1) +
                                   0.6 * (d$ln_tin - 5.4) * (d$orig_3t_q3 == 2L) + 0.2))

  m_med <- fixest::fepois(
    orig_total_events ~ ln_tin:i(orig_3t_q3, ref = 0) + ln_gold:i(orig_gold_q3, ref = 0) |
      origin^destination + destination^year_month + year_month,
    data = d, cluster = ~origin, panel.id = ~dyad_id + t, notes = FALSE
  )
  m_out <- fixest::fepois(
    n_idps ~ ln_tin:i(orig_3t_q3, ref = 0) + ln_gold:i(orig_gold_q3, ref = 0) +
      l(log(orig_total_events + 1), 1L) |
      origin^destination + destination^year_month + year_month,
    data = d, cluster = ~origin, panel.id = ~dyad_id + t, notes = FALSE
  )

  # 1. In-support shift via treat = "ln_tin" plots cleanly
  set.seed(601)
  res_in <- mediate(m_med, m_out, treat = "ln_tin", mediator = "orig_total_events",
                    control.value = 5.3, treat.value = 5.5, sims = 50)
  expect_true(all(is.finite(c(res_in$d0.ci, res_in$d1.ci, res_in$z0.ci, res_in$z1.ci, res_in$tau.ci))))

  tmp_pdf <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp_pdf)
  on.exit({ grDevices::dev.off(); unlink(tmp_pdf) }, add = TRUE)
  expect_no_error(plot(res_in))
  expect_no_error(plot(res_in, treatment = "treated"))

  # 2. Extreme out-of-support counterfactual warns once and remains finite & plottable
  set.seed(602)
  res_ext <- expect_warning(
    mediate(m_med, m_out, treat = "ln_tin:orig_3t_q3::2", mediator = "orig_total_events",
            control.value = -500, treat.value = 500, sims = 10),
    "extreme linear predictor values"
  )
  expect_true(all(is.finite(c(res_ext$d0.ci, res_ext$d1.ci, res_ext$z0.ci, res_ext$z1.ci, res_ext$tau.ci))))
  expect_no_error(plot(res_ext))
  expect_no_error(plot(res_ext, treatment = "treated"))

  # 3. Degenerate zero-width xlim (control.value == treat.value) plots cleanly
  set.seed(603)
  res_zero <- mediate(m_med, m_out, treat = "ln_tin", mediator = "orig_total_events",
                      control.value = 5.4, treat.value = 5.4, sims = 20)
  expect_no_error(plot(res_zero))

  # 4. Inline factor()*factor() interaction works with both treat = "ln_tin" and sub-interaction treat
  m_med_f <- fixest::fepois(
    orig_total_events ~ ln_tin:(factor(orig_3t_q3) * factor(orig_gold_q3)) +
      ln_gold:(factor(orig_3t_q3) * factor(orig_gold_q3)) |
      origin^destination + destination^year_month,
    data = d, cluster = ~origin, notes = FALSE
  )
  m_out_f <- fixest::fepois(
    n_idps ~ ln_tin:(factor(orig_3t_q3) * factor(orig_gold_q3)) +
      ln_gold:(factor(orig_3t_q3) * factor(orig_gold_q3)) +
      log(orig_total_events + 1) |
      origin^destination + destination^year_month,
    data = d, cluster = ~origin, notes = FALSE
  )
  set.seed(604)
  res_f1 <- suppressWarnings(mediate(m_med_f, m_out_f, treat = "ln_tin",
                                     mediator = "orig_total_events",
                                     control.value = 5.3, treat.value = 5.5, sims = 20))
  expect_true(all(is.finite(c(res_f1$d0, res_f1$z0, res_f1$tau.coef))))
  set.seed(605)
  res_f2 <- suppressWarnings(mediate(m_med_f, m_out_f, treat = "ln_tin:factor(orig_3t_q3)1",
                                     mediator = "orig_total_events",
                                     control.value = 5.3, treat.value = 5.5, sims = 20))
  expect_true(all(is.finite(c(res_f2$d0, res_f2$z0, res_f2$tau.coef))))
})
