#libraries ##########
library(dplyr);library(irr);library(boot)
library(ICC.Sample.Size);library(car)
library(pROC);library(DescTools)


ba_stats <- function(x, y) {
  d  <- y - x
  n  <- length(d)
  if (n < 3) return(tibble(n = n, bias = NA_real_, sd_diff = NA_real_,
                           loa_lower = NA_real_, loa_upper = NA_real_))
  md <- mean(d)
  sd <- stats::sd(d)
  tibble(
    n = n,
    bias = md,
    sd_diff = sd,
    loa_lower = md - 1.96 * sd,
    loa_upper = md + 1.96 * sd
  )
}

mae_boot <- function(x, y, B = 10000, seed = 1) {
  e <- abs(x - y)
  n <- length(e)
  if (n < 3) return(tibble(mae = NA_real_, mae_ci_low = NA_real_, mae_ci_high = NA_real_))
  m <- mean(e)
  set.seed(seed)
  boot <- replicate(B, mean(sample(e, replace = TRUE)))
  ci <- stats::quantile(boot, c(0.025, 0.975), names = FALSE)
  tibble(mae = m, mae_ci_low = ci[1], mae_ci_high = ci[2])
}

icc1 <- function(x, y) irr::icc(cbind(x, y), model = "twoway", type = "agreement", unit = "single")$value

icc_agree <- function(x, y, B = 10000, seed = 1) {
  n <- length(x)
  if (n < 3) return(tibble(icc = NA_real_, icc_ci_low = NA_real_, icc_ci_high = NA_real_))
  set.seed(seed)
  bt <- replicate(B, { i <- sample(n, replace = TRUE); icc1(x[i], y[i]) })
  ci <- quantile(bt, c(0.025, 0.975), names = FALSE)
  tibble(icc = icc1(x, y), icc_ci_low = ci[1], icc_ci_high = ci[2])
}

agreement_vs_cmr <- function(df, params = c("ef", "edv", "esv"), B = 10000, seed = 2) {
  f <- function(x, y) c(icc1(x, y), mean(abs(x - y)), deming(x, y))
  res <- NULL
  for (v in c("base", "fu")) for (m in c("ai", "clin")) for (p in params) {
    x <- df[[paste0(v, "_", m, "_", p)]]
    y <- df[[paste0(v, "_cmr_", p)]]
    set.seed(seed)
    bt <- replicate(B, { i <- sample(length(x), replace = TRUE); f(x[i], y[i]) })
    e <- f(x, y)
    res <- rbind(res, cbind(visit = v, method = m, param = p, echo = q3(x), cmr = q3(y),
                            ba_stats(y, x),   #echo - cmr
                            icc = e[1], icc_lo = quantile(bt[1, ], 0.025), icc_hi = quantile(bt[1, ], 0.975),
                            mae = e[2], mae_lo = quantile(bt[2, ], 0.025), mae_hi = quantile(bt[2, ], 0.975),
                            slope = e[3], slope_lo = quantile(bt[3, ], 0.025), slope_hi = quantile(bt[3, ], 0.975),
                            int = e[4], int_lo = quantile(bt[4, ], 0.025), int_hi = quantile(bt[4, ], 0.975)))
  }
  rownames(res) <- NULL
  print(res)

  #differences clinician - ai
  dres <- NULL
  for (v in c("base", "fu")) for (p in params) {
    a <- df[[paste0(v, "_ai_", p)]]; h <- df[[paste0(v, "_clin_", p)]]; y <- df[[paste0(v, "_cmr_", p)]]
    g <- function(i) c(icc1(h[i], y[i]) - icc1(a[i], y[i]),
                       mean(abs(h[i] - y[i])) - mean(abs(a[i] - y[i])))
    set.seed(seed)
    bt <- replicate(B, g(sample(length(a), replace = TRUE)))
    e <- g(seq_along(a))
    dres <- rbind(dres, data.frame(visit = v, param = p,
                                   d_icc = e[1], lo = quantile(bt[1, ], 0.025), hi = quantile(bt[1, ], 0.975),
                                   d_mae = e[2], lo_mae = quantile(bt[2, ], 0.025), hi_mae = quantile(bt[2, ], 0.975)))
  }
  rownames(dres) <- NULL
  print(dres)
  invisible(list(table = res, differences = dres))
}

pb <- function(a, c) {   # a = AI, c = clinician
  abs_ <- coef(summary(lm(I(c - a) ~ I((c + a) / 2))))[2, ]
  log_ <- coef(summary(lm(I(log(c) - log(a)) ~ I((log(c) + log(a)) / 2))))[2, ]
  round(rbind(absolute = abs_, log = log_), 4)
}

pb_ef <- function(a, c) {   # a = AI, c = clinician
  r <- cor.test(c - a, (c + a) / 2)
  cat("R =", round(r$estimate, 3), "| P =", format.pval(r$p.value, 3, eps = 0.001), "\n")
  invisible(r)
}


mae_ratio <- function(data, ref_col, ai_col, human_col, B = 10000) {
  #mae ai / mae clinician
  mae_ratio_func <- function(ref_vals, ai_vals, human_vals) {
    mean(abs(ref_vals - ai_vals)) / mean(abs(ref_vals - human_vals))
  }
  original_ratio <- mae_ratio_func(data[[ref_col]], data[[ai_col]], data[[human_col]])
  boot_func <- function(data_boot, indices) {
    d <- data_boot[indices, ]
    mae_ratio_func(d[[ref_col]], d[[ai_col]], d[[human_col]])
  }
  set.seed(1234)
  boot_results <- boot(data = data, statistic = boot_func, R = B)
  ci <- quantile(boot_results$t, probs = c(0.025, 0.975))
  tibble(n = nrow(data), original_value = original_ratio,
         ci_lower = unname(ci[1]), ci_upper = unname(ci[2]))
}

calc_cv <- function(data, indices, col1, col2) {
  d     <- data[indices, ]
  rel   <- d[, c(col1, col2)]
  diffs <- rel[[1]] - rel[[2]]
  sw    <- sqrt(sum(diffs^2) / (2 * nrow(rel)))
  gm    <- mean(unlist(rel))
  round(sw / gm * 100, 1)
}

calc_rc <- function(data, indices, col1, col2) {
  d     <- data[indices, ]
  rel   <- d[, c(col1, col2)]
  diffs <- rel[[1]] - rel[[2]]
  sw    <- sqrt(sum(diffs^2) / (2 * nrow(rel)))
  round(1.96 * sqrt(2) * sw, 1)
}

#rc, cov and change fu - base per method
rc_cov_boot <- function(df_serial, p = "ef", B = 10000, seed = 1) {
  for (m in c("clin", "ai", "cmr")) {
    b1 <- paste0("base_", m, "_", p); f1 <- paste0("fu_", m, "_", p)
    set.seed(seed)
    rc <- boot(df_serial, calc_rc, R = B, col1 = b1, col2 = f1)
    set.seed(seed)
    cv <- boot(df_serial, calc_cv, R = B, col1 = b1, col2 = f1)
    ch <- ba_stats(df_serial[[b1]], df_serial[[f1]])
    cat(m, ": RC", rc$t0, "(", round(quantile(rc$t, c(0.025, 0.975)), 1), ") | CoV", cv$t0, "(",
        round(quantile(cv$t, c(0.025, 0.975)), 1), ") | change", round(ch$bias, 1), "(",
        round(ch$loa_lower, 1), "to", round(ch$loa_upper, 1), ")\n")
  }
}

rc_cov_diff <- function(df, B = 10000, seed = 1) {
  d <- df[, c("base_clin_ef", "fu_clin_ef", "base_ai_ef", "fu_ai_ef", "base_cmr_ef", "fu_cmr_ef")]
  sw <- function(x, m) sqrt(sum((x[[paste0("fu_", m, "_ef")]] - x[[paste0("base_", m, "_ef")]])^2) / (2 * nrow(x)))
  cv <- function(x, m) 100 * sw(x, m) / mean(c(x[[paste0("base_", m, "_ef")]], x[[paste0("fu_", m, "_ef")]]))
  f <- function(data, i) {
    x <- data[i, ]
    rc  <- 1.96 * sqrt(2) * sapply(c("ai", "clin", "cmr"), sw, x = x)
    cov <- sapply(c("ai", "clin", "cmr"), cv, x = x)
    c(rc_ai_clin = rc[[1]] - rc[[2]], rc_ai_cmr = rc[[1]] - rc[[3]], rc_clin_cmr = rc[[2]] - rc[[3]],
      cov_ai_clin = cov[[1]] - cov[[2]], cov_ai_cmr = cov[[1]] - cov[[3]], cov_clin_cmr = cov[[2]] - cov[[3]])
  }
  set.seed(seed)
  bt <- boot(d, f, R = B)
  res <- data.frame(est = bt$t0, lo = apply(bt$t, 2, quantile, 0.025), hi = apply(bt$t, 2, quantile, 0.975))
  print(round(res, 1))
  invisible(res)
}
icc_sam_calc<-calculateIccSampleSize(p = 0.79, p0 = 0.70, k = 2, alpha = 5/100, power = 90/100, tails = 2)

#group comparisons
compare_cont <- function(x, y) {
  normal <- shapiro.test(x)$p.value > 0.05 & shapiro.test(y)$p.value > 0.05
  if (normal) t.test(x, y)$p.value else wilcox.test(x, y)$p.value
}

compare_cat <- function(x, y) {
  tab <- table(rep(c("a", "b"), c(length(x), length(y))), c(as.character(x), as.character(y)))
  if (any(suppressWarnings(chisq.test(tab, correct = FALSE))$expected < 5)) fisher.test(tab)$p.value else chisq.test(tab, correct = FALSE)$p.value
}

#compare_cont(df_3d$age, df$age); compare_cat(df_3d$sex_male, df$sex_male)
#t.test(df_serial$fu_cmr_ef, df_serial$base_cmr_ef, paired = TRUE)
#friedman.test(as.matrix(df_serial[, c("base_clin_ef", "base_ai_ef", "base_cmr_ef")]))

pace_vs_sinus <- function(df, cont_vars = c("m_EF", "age", "lvedd"), exact_vars = c("window", "sex_male"),
                          ratio = 3, seed = 1) {
  df$d_EF  <- df$lvef_clin - df$lvef_ai
  df$d_EDV <- df$edv_clin - df$edv_ai
  df$d_ESV <- df$esv_clin - df$esv_ai
  df$r_EDV <- 100 * df$d_EDV / ((df$edv_clin + df$edv_ai) / 2)
  df$r_ESV <- 100 * df$d_ESV / ((df$esv_clin + df$esv_ai) / 2)
  df$m_EF  <- (df$lvef_clin + df$lvef_ai) / 2
  sp <- droplevels(df[df$rhythm %in% c("sinus", "paced"), ])
  sp$rhythm <- relevel(factor(sp$rhythm), ref = "sinus")
  for (e in exact_vars) sp[[e]] <- as.character(sp[[e]])
  out <- c("d_EF", "r_EDV", "r_ESV")

  #differences per group
  for (v in c("d_EF", "d_EDV", "d_ESV", "r_EDV", "r_ESV")) for (g in c("sinus", "paced")) {
    tt <- t.test(sp[sp$rhythm == g, v])
    cat(v, g, ":", round(tt$estimate, 2), "(", round(tt$conf.int, 2), ") n =", sum(sp$rhythm == g), "\n")
  }

  #paced vs sinus, unadjusted and adjusted
  for (y in out) {
    m0 <- lm(as.formula(paste(y, "~ rhythm")), data = sp)
    m1 <- lm(as.formula(paste(y, "~", paste(c("rhythm", cont_vars, exact_vars), collapse = " + "))), data = sp)
    cat("\n", y, "\n")
    print(round(rbind(unadjusted = coef(summary(m0))["rhythmpaced", ],
                      adjusted   = coef(summary(m1))["rhythmpaced", ]), 4))
  }

  #matching 1:3, exact on window and sex, nearest neighbour
  x <- sp
  z <- scale(x[, cont_vars])
  set.seed(seed)
  tr <- sample(which(x$rhythm == "paced"))
  co <- which(x$rhythm == "sinus")
  used <- rep(FALSE, nrow(x)); sets <- list()
  for (i in tr) {
    same <- rep(TRUE, length(co))
    for (e in exact_vars) same <- same & x[[e]][co] == x[[e]][i]
    cand <- co[!used[co] & same]
    if (length(cand) < ratio) next
    dist <- sqrt(colSums((t(z[cand, , drop = FALSE]) - z[i, ])^2))
    k <- cand[order(dist)[1:ratio]]
    used[k] <- TRUE
    sets[[length(sets) + 1]] <- c(i, k)
  }
  mt <- sapply(sets, `[`, 1); ctrl <- unlist(lapply(sets, `[`, -1))
  cat("\npaced", length(tr), "| matched", length(sets), "| controls", length(ctrl), "\n")
  smd <- function(v, a, b) (mean(x[a, v]) - mean(x[b, v])) / sqrt((var(x[a, v]) + var(x[b, v])) / 2)
  print(round(cbind(smd_before = sapply(cont_vars, smd, a = tr, b = co),
                    smd_after  = sapply(cont_vars, smd, a = mt, b = ctrl)), 2))
  for (y in out) {
    dd <- sapply(sets, function(s) x[[y]][s[1]] - mean(x[[y]][s[-1]]))
    tt <- t.test(dd)
    cat(y, "matched:", round(mean(dd), 2), "(", round(tt$conf.int, 2), ") P =", round(tt$p.value, 3), "\n")
  }
  invisible(sets)
}




add_cat <- function(df) {
  df$age_cat <- cut(df$age, quantile(df$age, c(0, 1/3, 2/3, 1)), include.lowest = TRUE)  #tertiles
  df$bmi_cat <- factor(ifelse(df$bmi >= 30, ">=30", "<30"), levels = c("<30", ">=30"))
  df
}

model_diff <- function(df) {
  df <- add_cat(df)
  df$diff <- df$lvef_clin - df$lvef_ai
  df$window <- relevel(factor(df$window), ref = "good")
  df$rhythm <- relevel(factor(df$rhythm), ref = "sinus")
  m <- lm(diff ~ window + rhythm + sex_male + bmi_cat + age_cat + lvh + dilation, data = df)
  co <- coef(summary(m))[-1, ]
  ci <- confint(m)[-1, ]
  print(data.frame(beta = round(co[, 1], 2), lo = round(ci[, 1], 2), hi = round(ci[, 2], 2),
                   p = round(co[, 4], 3), p_holm = round(p.adjust(co[, 4], "holm"), 3)))
  print(round(car::vif(m), 2))
  invisible(m)
}

auc_fun<-function(x1,x2,reduced){   #x1 clinician, x2 AI
  #Clinical
  glm_x1<-glm(reduced~x1,family="binomial")
  print(summary(glm_x1))
  predicted_all_x1 <- predict(glm_x1, type="response")
  rocobj_all_x1 <- roc(reduced, predicted_all_x1)
  param_rocobj_all_x1<-pROC::coords(rocobj_all_x1, .5, "threshold", ret=c("sensitivity","specificity","ppv","npv"))
  #AI
  glm_x2<-glm(reduced~x2,family="binomial")
  print(summary(glm_x2))
  predicted_all_x2 <- predict(glm_x2, type="response")
  rocobj_all_x2 <- roc(reduced, predicted_all_x2)
  param_rocobj_all_x2<-pROC::coords(rocobj_all_x2, .5, "threshold", ret=c("sensitivity","specificity","ppv","npv"))
  #delong test:
  roc_test <- roc.test(rocobj_all_x1, rocobj_all_x2, method = "delong")
  print(roc_test)
  res<-rbind(
    AI=c(AUC=as.numeric(rocobj_all_x2$auc),unlist(param_rocobj_all_x2)),
    Clinician=c(AUC=as.numeric(rocobj_all_x1$auc),unlist(param_rocobj_all_x1)))
  print(round(res,2))
  invisible(list(table=res,delong=roc_test))
}


#bias = y - x
subgroups <- function(df, x = "lvef_ai", y = "lvef_clin",
                      vars = c("window", "sinus", "sex_male", "bmi_cat", "age_cat", "lvh", "dilation")) {
  df <- add_cat(df)
  df$sinus <- ifelse(df$rhythm == "sinus", "yes", "no")
  res <- NULL
  for (v in vars) {
    for (lev in sort(unique(df[[v]]))) {
      s <- df[which(df[[v]] == lev), ]
      res <- rbind(res, cbind(subgroup = v, level = as.character(lev),
                              ba_stats(s[[x]], s[[y]]),
                              icc_agree(s[[x]], s[[y]]),
                              mae_boot(s[[x]], s[[y]])))
    }
  }
  print(res)
  invisible(res)
}
#subgroups(df, "edv_ai", "edv_clin"); subgroups(df_3d, "lvef_3d", "lvef_ai", c("window", "sex_male", "dilation", "lvh"))

subgroups_3d <- function(df) {
  res <- NULL
  for (v in c("window", "sex_male", "dilation", "lvh")) {
    for (lev in sort(unique(df[[v]]))) {
      s <- df[which(df[[v]] == lev), ]
      res <- rbind(res, cbind(subgroup = v, level = as.character(lev),
                              mae_ratio(s, "lvef_3d", "lvef_ai", "lvef_clin")))
    }
  }
  res <- rbind(res, cbind(subgroup = "overall", level = "", mae_ratio(df, "lvef_3d", "lvef_ai", "lvef_clin")))
  print(res)
  invisible(res)
}


#beat to beat cov
compute_cv <- function(df, cols) {
  apply(df[cols], 1, function(x) sd(x) / mean(x) * 100)
}

bootstrap_ci <- function(data, nboot = 10000, conf_level = 0.95, seed = 1) {
  original_mean <- mean(data)
  set.seed(seed)
  boot_means <- colMeans(replicate(nboot, sample(data, length(data), replace = TRUE)))
  alpha <- 1 - conf_level
  lower_ci <- quantile(boot_means, alpha / 2)
  upper_ci <- quantile(boot_means, 1 - alpha / 2)
  list(
    original_mean = original_mean,
    bootstrap_means = boot_means,
    ci_lower = lower_ci,
    ci_upper = upper_ci,
    ci_width = upper_ci - lower_ci
  )
}


#deming, lambda = 1
deming <- function(method, ref) {
  sxx <- var(ref); syy <- var(method); sxy <- cov(ref, method)
  b <- (syy - sxx + sqrt((syy - sxx)^2 + 4 * sxy^2)) / (2 * sxy)
  c(slope = b, intercept = mean(method) - b * mean(ref))
}

deming_3d <- function(df, ai = "lvef_ai", clin = "lvef_clin", ref = "lvef_3d", B = 10000, seed = 1) {
  d <- df[, c(ai, clin, ref)]
  f <- function(i) {
    a <- deming(d[i, 1], d[i, 3]); h <- deming(d[i, 2], d[i, 3])
    c(a, h, a[1] - h[1])
  }
  set.seed(seed)
  bt <- replicate(B, f(sample(nrow(d), replace = TRUE)))
  res <- data.frame(stat = c("slope_ai", "intercept_ai", "slope_clin", "intercept_clin", "slope_diff"),
                    est = f(seq_len(nrow(d))),
                    lo = apply(bt, 1, quantile, 0.025), hi = apply(bt, 1, quantile, 0.975))
  res[, 2:4] <- round(res[, 2:4], 2)
  print(res, row.names = FALSE)
  invisible(res)
}
#deming_3d(df, "edv_ai", "edv_clin", "edv_3d")


decline_10 <- function(df_serial) {
  for (m in c("clin", "ai", "cmr")) {
    d <- df_serial[[paste0("fu_", m, "_ef")]] - df_serial[[paste0("base_", m, "_ef")]]
    cat(m, ": decline > 10 in", sum(d < -10), "of", length(d), "\n")
  }
  print(df_serial[which(df_serial$fu_clin_ef - df_serial$base_clin_ef < -10),
               c("base_clin_ef", "fu_clin_ef", "base_ai_ef", "fu_ai_ef", "base_cmr_ef", "fu_cmr_ef")])
}


q3 <- function(x) sprintf("%.1f (%.1f;%.1f)", median(x), quantile(x, 0.25), quantile(x, 0.75))

excluded_vs_final <- function(df_main, df_excluded, cont = c("age", "bmi", "sbp", "hr", "lvef_clin"),
                              cat = c("sex_male", "rhythm", "dilation", "lvh", "reduced")) {
  df_main$reduced <- df_main$lvef_clin <= 50; df_excluded$reduced <- df_excluded$lvef_clin <= 50
  for (v in cont)
    cat(v, ":", q3(df_main[[v]]), "vs", q3(df_excluded[[v]]),
        "P =", format.pval(compare_cont(df_main[[v]], df_excluded[[v]]), 3, eps = 0.001), "\n")
  for (v in cat) {
    cat("\n", v, "P =", format.pval(compare_cat(df_main[[v]], df_excluded[[v]]), 3, eps = 0.001), "\n")
    print(cbind(main = table(df_main[[v]]), excluded = table(df_excluded[[v]])))
  }
}


#change echo - change cmr
change_vs_cmr <- function(df_serial, B = 10000, seed = 1) {
  d_cmr  <- df_serial$fu_cmr_ef - df_serial$base_cmr_ef
  e_clin <- (df_serial$fu_clin_ef - df_serial$base_clin_ef) - d_cmr
  e_ai   <- (df_serial$fu_ai_ef - df_serial$base_ai_ef) - d_cmr
  print(rbind(clinician = cbind(ba_stats(0 * e_clin, e_clin), mae_boot(e_clin, 0, B, seed)),
              AI        = cbind(ba_stats(0 * e_ai, e_ai),     mae_boot(e_ai, 0, B, seed))))
  set.seed(seed)
  b <- replicate(B, { i <- sample(length(e_ai), replace = TRUE); mean(abs(e_clin[i])) - mean(abs(e_ai[i])) })
  cat("MAE clinician minus AI:", round(mean(abs(e_clin)) - mean(abs(e_ai)), 1),
      "(", round(quantile(b, c(0.025, 0.975)), 1), ")\n")
}


#rc by edv, permutation
rc_by_edv <- function(df_serial, B = 10000, seed = 1) {
  d <- data.frame(clin = df_serial$fu_clin_ef - df_serial$base_clin_ef,
                  ai   = df_serial$fu_ai_ef - df_serial$base_ai_ef,
                  cmr  = df_serial$fu_cmr_ef - df_serial$base_cmr_ef,
                  edv  = df_serial$base_cmr_edv)
  d$large <- d$edv >= median(d$edv)
  rc <- function(x) 1.96 * sqrt(2) * sqrt(sum(x^2) / (2 * length(x)))
  set.seed(seed)
  for (g in c("all", "below median", "at or above median")) {
    x <- if (g == "all") d else d[d$large == (g != "below median"), ]
    b <- replicate(B, { i <- sample(nrow(x), replace = TRUE)
                        c(rc(x$clin[i]), rc(x$ai[i]), rc(x$cmr[i]), rc(x$ai[i]) - rc(x$clin[i])) })
    est <- c(clin = rc(x$clin), ai = rc(x$ai), cmr = rc(x$cmr), ai_minus_clin = rc(x$ai) - rc(x$clin))
    cat(g, "n =", nrow(x), "\n")
    print(round(rbind(est = est, lo = apply(b, 1, quantile, 0.025), hi = apply(b, 1, quantile, 0.975)), 1))
  }
  dd <- function(lo, hi) (rc(hi$ai) - rc(hi$clin)) - (rc(lo$ai) - rc(lo$clin))
  lo <- d[!d$large, ]; hi <- d[d$large, ]
  est <- dd(lo, hi)
  b <- replicate(B, dd(lo[sample(nrow(lo), replace = TRUE), ], hi[sample(nrow(hi), replace = TRUE), ]))
  perm <- replicate(B, { g <- sample(d$large); dd(d[!g, ], d[g, ]) })
  cat("interaction:", round(est, 1), "(", round(quantile(b, c(0.025, 0.975)), 1), ") permutation P =",
      round((sum(abs(perm) >= abs(est)) + 1) / (B + 1), 3), "\n")
}


#edv tertiles
by_edv_3d <- function(df, B = 10000, seed = 1) {
  d <- df
  d$edv_t <- cut(d$edv_3d, quantile(d$edv_3d, 0:3 / 3), include.lowest = TRUE)
  f <- function(x) c(mae_ai = mean(abs(x$lvef_ai - x$lvef_3d)), mae_clin = mean(abs(x$lvef_clin - x$lvef_3d)),
                     bias_ai = mean(x$lvef_ai - x$lvef_3d), bias_clin = mean(x$lvef_clin - x$lvef_3d),
                     slope_ai = deming(x$lvef_ai, x$lvef_3d)[[1]], slope_clin = deming(x$lvef_clin, x$lvef_3d)[[1]],
                     ratio = mean(abs(x$lvef_ai - x$lvef_3d)) / mean(abs(x$lvef_clin - x$lvef_3d)))
  set.seed(seed)
  for (g in c("all", levels(d$edv_t))) {
    x <- if (g == "all") d else d[d$edv_t == g, ]
    b <- replicate(B, f(x[sample(nrow(x), replace = TRUE), ]))
    cat(g, "n =", nrow(x), "\n")
    print(round(rbind(est = f(x), lo = apply(b, 1, quantile, 0.025), hi = apply(b, 1, quantile, 0.975)), 2))
  }
}


#effect of the volume bias on the rc of lvef
#cmr volumes are changed with the deming lines of ai and clinician, then lvef and rc again
volume_bias_rc <- function(df_serial, B = 10000, seed = 1) {
  ef <- function(edv, esv) 100 * (edv - esv) / edv
  rc <- function(b, f) 1.96 * sqrt(2) * sqrt(sum((f - b)^2) / (2 * length(b)))
  vol <- function(x, m, v) c(x[[paste0("base_", m, "_", v)]], x[[paste0("fu_", m, "_", v)]])   #both visits
  rc_ef <- function(edv, esv) { e <- ef(edv, esv); n <- length(e) / 2; rc(e[1:n], e[n + 1:n]) }
  f <- function(x) {
    edv <- vol(x, "cmr", "edv"); esv <- vol(x, "cmr", "esv")
    g <- function(m) {
      le <- deming(vol(x, m, "edv"), edv); ls <- deming(vol(x, m, "esv"), esv)
      c(edv = le, esv = ls,
        effect = rc_ef(le[[2]] + le[[1]] * edv, ls[[2]] + ls[[1]] * esv) / rc_ef(edv, esv),
        rc = rc_ef(vol(x, m, "edv"), vol(x, m, "esv")))
    }
    a <- g("ai"); h <- g("clin")
    expected <- a[["effect"]] / h[["effect"]]; observed <- a[["rc"]] / h[["rc"]]
    c(ai = a, clin = h, ratio_expected = expected, ratio_observed = observed, obs_exp = observed / expected)
  }
  set.seed(seed)
  b <- replicate(B, f(df_serial[sample(nrow(df_serial), replace = TRUE), ]))
  print(round(cbind(est = f(df_serial), lo = apply(b, 1, quantile, 0.025), hi = apply(b, 1, quantile, 0.975)), 2))
}


#power for a difference between two rc in the same patients (pitman-morgan test)
#ratio = rc of method 2 / rc of method 1, r = correlation of the changes
rc_power <- function(n, ratio, r = 0, B = 10000, seed = 1) {
  set.seed(seed)
  mean(replicate(B, {
    a <- rnorm(n); b <- ratio * (r * a + sqrt(1 - r^2) * rnorm(n))
    cor.test(a + b, a - b)$p.value < 0.05
  }))
}
#rc_power(45, 0.65); rc_power(160, 0.80)


var_split <- function(df_serial, B = 10000, seed = 1) {
  d <- df_serial[, c("base_clin_ef", "fu_clin_ef", "base_ai_ef", "fu_ai_ef", "base_cmr_ef", "fu_cmr_ef")]
  s1 <- function(b, f) {
    sw2 <- sum((f - b)^2) / (2 * length(b))
    sb2 <- max(var((b + f) / 2) - sw2 / 2, 0)
    c(sd_between = sqrt(sb2), sd_within = sqrt(sw2), share_between = sb2 / (sb2 + sw2))
  }
  f <- function(x) {
    h <- s1(x$base_clin_ef, x$fu_clin_ef); a <- s1(x$base_ai_ef, x$fu_ai_ef); m <- s1(x$base_cmr_ef, x$fu_cmr_ef)
    c(clin = h, ai = a, cmr = m, ratio_ai_cmr = a[[1]] / m[[1]], ratio_clin_cmr = h[[1]] / m[[1]])
  }
  set.seed(seed)
  b <- replicate(B, f(d[sample(nrow(d), replace = TRUE), ]))
  print(round(cbind(est = f(d), lo = apply(b, 1, quantile, 0.025), hi = apply(b, 1, quantile, 0.975)), 2))
}


disagreement <- function(df) {
  d <- df
  n <- nrow(d); diff <- d$lvef_clin - d$lvef_ai
  cnt <- function(k, label) {
    ci <- binom.test(k, n)$conf.int * 100
    cat(sprintf("%-45s %4d (%.1f%%, 95%% CI %.1f-%.1f)\n", label, k, 100 * k / n, ci[1], ci[2]))
  }
  mcn <- function(a, b) cat("  exact McNemar P =", round(binom.test(a, a + b)$p.value, 4), "\n")
  cnt(sum(abs(diff) >= 10), "|clinician - AI| >= 10")
  cnt(sum(diff >= 10), "  clinician higher")
  cnt(sum(diff <= -10), "  AI higher")
  mcn(sum(diff >= 10), sum(diff <= -10))
  opp <- rep(FALSE, n)
  for (thr in c(50, 40)) {
    cl <- d$lvef_clin < thr; ai <- d$lvef_ai < thr
    opp <- opp | cl != ai
    cnt(sum(cl != ai), paste0("opposite sides of ", thr, "%"))
    cnt(sum(!cl & ai), paste0("  AI < ", thr, ", clinician >= ", thr))
    cnt(sum(cl & !ai), paste0("  clinician < ", thr, ", AI >= ", thr))
    mcn(sum(!cl & ai), sum(cl & !ai))
  }
  cnt(sum(opp), "opposite sides of 40% or 50% (counted once)")
  cnt(sum(opp & diff > 0), "  clinician higher")
  cnt(sum(opp & diff < 0), "  AI higher")
  mcn(sum(opp & diff > 0), sum(opp & diff < 0))
  ct <- function(x) cut(x, c(-Inf, 40, 50, Inf), right = FALSE, labels = c("<40", "40-49", ">=50"))
  tab <- table(clinician = ct(d$lvef_clin), AI = ct(d$lvef_ai))
  print(addmargins(tab))
  cnt(sum(diag(tab)), "same category")
  print(round(DescTools::CohenKappa(tab, weights = "Equal-Spacing", conf.level = 0.95), 2))
}


cutoffs_3d <- function(df, B = 10000, seed = 1) {
  d <- df
  d$ref <- as.integer(as.character(d$reduced_3d) %in% c("1", "TRUE"))
  cut_of <- function(x, m) { co <- coef(glm(x$ref ~ x[[m]], family = "binomial")); -co[[1]] / co[[2]] }
  se_sp <- function(pos, ref) c(sens = mean(pos[ref == 1]), spec = mean(!pos[ref == 0]))
  f <- function(x) { ca <- cut_of(x, "lvef_ai"); cc <- cut_of(x, "lvef_clin")
                     c(ai = se_sp(x$lvef_ai <= ca, x$ref), clin = se_sp(x$lvef_clin <= cc, x$ref)) }
  cat("cutoff AI", round(cut_of(d, "lvef_ai"), 1), "| clinician", round(cut_of(d, "lvef_clin"), 1), "\n")
  set.seed(seed)
  b <- suppressWarnings(replicate(B, f(d[sample(nrow(d), replace = TRUE), ])))
  print(round(rbind(est = f(d), lo = apply(b, 1, quantile, 0.025), hi = apply(b, 1, quantile, 0.975)), 2))
  sex_thr <- ifelse(d$sex_male %in% c(1, TRUE, "1", "TRUE"), 51, 53)
  for (rule in c("<50%", "<51% men, <53% women")) {
    thr <- if (rule == "<50%") 50 else sex_thr
    ai <- d$lvef_ai < thr; cl <- d$lvef_clin < thr
    cat("\n2DE", rule, "| reduced 3DE", sum(d$ref), "| not reduced", sum(d$ref == 0), "\n")
    b <- replicate(B, { i <- sample(nrow(d), replace = TRUE)
                        c(se_sp(ai[i], d$ref[i]), se_sp(cl[i], d$ref[i])) })
    print(round(rbind(est = c(ai = se_sp(ai, d$ref), clin = se_sp(cl, d$ref)),
                      lo = apply(b, 1, quantile, 0.025), hi = apply(b, 1, quantile, 0.975)), 2))
    for (r in 1:0) {
      a <- (ai == (r == 1))[d$ref == r]; h <- (cl == (r == 1))[d$ref == r]
      p <- if (any(a != h)) round(binom.test(sum(a & !h), sum(a != h))$p.value, 3) else NA
      cat(ifelse(r == 1, "reduced", "not reduced"), ": both", sum(a & h), "| AI only", sum(a & !h),
          "| clinician only", sum(!a & h), "| neither", sum(!a & !h), "| exact McNemar P =", p, "\n")
    }
  }
  #different at <50%, how many are near the 3DE threshold
  k <- (d$lvef_ai < 50) != (d$lvef_clin < 50)
  cat("\nclassified differently at <50%:", sum(k), "| within 5 EF units of the 3DE threshold:",
      sum(abs(d$lvef_3d - sex_thr)[k] <= 5), "\n")
}


by_cardiologist <- function(df) {
  for (r in c(sort(unique(as.character(df$reader))), "all")) {
    s <- if (r == "all") df else df[df$reader == r, ]
    ci <- t.test(s$lvef_clin - s$lvef_ai)$conf.int
    print(cbind(reader = r, lvef_clin = q3(s$lvef_clin),
                ba_stats(s$lvef_ai, s$lvef_clin), bias_lo = ci[1], bias_hi = ci[2],
                mae_boot(s$lvef_ai, s$lvef_clin)))
  }
}
