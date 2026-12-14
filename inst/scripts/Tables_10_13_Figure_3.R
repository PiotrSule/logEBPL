library(ggplot2)
library(patchwork)
library(PriceIndices)
library(Ecdat)

library(LogEBPL)

out_dir <- if (dir.exists("inst")) {
  "inst/output"
} else if (dir.exists("../inst")) {
  "../inst/output"
} else if (basename(getwd()) == "scripts" && dir.exists("../output")) {
  "../output"
} else {
  "output"
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Bimodal Dataset I: Market-wide coffee unit prices (5_bimodal_prices, n = 37)
data_bim1 <- local({
  data("coffee", package = "PriceIndices", envir = environment())
  df <- get("coffee", envir = environment())
  df$ym <- format(as.Date(df$time), "%Y-%m")
  sub <- subset(df, ym == "2018-12")
  id_col <- intersect(c("prodID", "code", "id"), names(sub))[1]
  agg <- aggregate(prices ~ get(id_col), data = sub, FUN = mean)
  sort(agg$prices)
})

# Bimodal Dataset II: Chain 8580 coffee unit prices (coffee_8580_2020_10, n = 62)
data_bim2 <- local({
  data("coffee", package = "PriceIndices", envir = environment())
  df <- get("coffee", envir = environment())
  df$ym <- format(as.Date(df$time), "%Y-%m")
  sub <- subset(df, as.character(retID) == "8580" & ym == "2020-10")
  id_col <- intersect(c("prodID", "code", "id"), names(sub))[1]
  agg <- aggregate(prices ~ get(id_col), data = sub, FUN = mean)
  sort(agg$prices)
})

# Bimodal Dataset III: IRS-to-Census 95th percentile income ratio (P95IRSvsCensus, n = 66)
data_bim3 <- local({
  data("incomeInequality", package = "Ecdat", envir = environment())
  df <- get("incomeInequality", envir = environment())
  x <- df$P95IRSvsCensus
  sort(x[is.finite(x) & x > 0])
})

# Bimodal Dataset IV: US State Beer Tax Rates (Fatality$beertax, n = 336)
data_bim4 <- local({
  data("Fatality", package = "Ecdat", envir = environment())
  df <- get("Fatality", envir = environment())
  x <- df$beertax
  sort(x[is.finite(x) & x > 0])
})


# 2. BENCHMARK MIXTURES & FOUR-PARAMETER DISTRIBUTIONS


dmixlnorm <- function(x, w, m1, s1, m2, s2) w * dlnorm(x, m1, s1) + (1 - w) * dlnorm(x, m2, s2)
pmixlnorm <- function(x, w, m1, s1, m2, s2) w * plnorm(x, m1, s1) + (1 - w) * plnorm(x, m2, s2)
rmixlnorm <- function(n, w, m1, s1, m2, s2) ifelse(rbinom(n, 1, w) == 1, rlnorm(n, m1, s1), rlnorm(n, m2, s2))

dmixweib <- function(x, w, k1, l1, k2, l2) w * dweibull(x, k1, l1) + (1 - w) * dweibull(x, k2, l2)
pmixweib <- function(x, w, k1, l1, k2, l2) w * pweibull(x, k1, l1) + (1 - w) * pweibull(x, k2, l2)
rmixweib <- function(n, w, k1, l1, k2, l2) ifelse(rbinom(n, 1, w) == 1, rweibull(n, k1, l1), rweibull(n, k2, l2))

dmixgamma <- function(x, w, a1, r1, a2, r2) w * dgamma(x, a1, r1) + (1 - w) * dgamma(x, a2, r2)
pmixgamma <- function(x, w, a1, r1, a2, r2) w * pgamma(x, a1, r1) + (1 - w) * pgamma(x, a2, r2)
rmixgamma <- function(n, w, a1, r1, a2, r2) ifelse(rbinom(n, 1, w) == 1, rgamma(n, a1, r1), rgamma(n, a2, r2))

dgb2 <- function(x, a, b, p, q) {
  z <- (x / b)^a
  exp(log(abs(a)) + (a * p - 1) * log(x) - (a * p) * log(b) - lbeta(p, q) - (p + q) * log1p(z))
}
pgb2 <- function(x, a, b, p, q) {
  z <- (x / b)^a
  pbeta(z / (1 + z), shape1 = p, shape2 = q)
}
qgb2 <- function(u, a, b, p, q) {
  w <- qbeta(u, shape1 = p, shape2 = q)
  b * ((w / (1 - w))^(1 / a))
}

dpareto4 <- function(x, mu, sigma, gamma, alpha) {
  res <- numeric(length(x)); ok <- x > mu
  if (any(ok)) {
    s <- (x[ok] - mu) / sigma; z <- s^(1 / gamma)
    res[ok] <- exp(log(alpha) - log(gamma) - log(sigma) + (1 / gamma - 1) * log(s) - (alpha + 1) * log1p(z))
  }
  res
}
ppareto4 <- function(x, mu, sigma, gamma, alpha) ifelse(x <= mu, 0, 1 - (1 + ((x - mu) / sigma)^(1 / gamma))^(-alpha))
qpareto4 <- function(u, mu, sigma, gamma, alpha) mu + sigma * (((1 - u)^(-1 / alpha) - 1)^gamma)

calc_gof_vec <- function(x, cdf_fn, plist) {
  u <- sort(do.call(cdf_fn, c(list(x), plist)))
  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  n <- length(u); i <- seq_len(n)
  c(KS  = max(pmax(i / n - u, u - (i - 1) / n)),
    AD  = -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u)))),
    CVM = 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2))
}

fit_bimodal_6 <- function(x, B_boot = 2000, seed = 42) {
  set.seed(seed)
  n <- length(x); med <- median(x)
  q25 <- as.numeric(quantile(x, 0.25)); q75 <- as.numeric(quantile(x, 0.75))
  rows <- list()
  
  eval_sim <- function(name, k, par, ll, cdf_fn, r_fn) {
    plist <- as.list(par)
    gof <- calc_gof_vec(x, cdf_fn, plist)
    if (B_boot > 0) {
      bmat <- replicate(B_boot, {
        xb <- do.call(r_fn, c(list(n), plist))
        calc_gof_vec(xb, cdf_fn, plist)
      })
      p_ks  <- mean(bmat["KS", ]  >= gof["KS"])
      p_ad  <- mean(bmat["AD", ]  >= gof["AD"])
      p_cvm <- mean(bmat["CVM", ] >= gof["CVM"])
    } else {
      p_ks <- NA_real_; p_ad <- NA_real_; p_cvm <- NA_real_
    }
    aic_v  <- 2 * k - 2 * ll
    aicc_v <- aic_v + (2 * k * (k + 1)) / (n - k - 1)
    data.frame(
      Model = name, k = k,
      Estimates = paste(sprintf("%.4f", par), collapse = ", "),
      AICc = aicc_v, BIC = k * log(n) - 2 * ll, HQIC = 2 * k * log(log(n)) - 2 * ll,
      KS = gof["KS"], p_KS = p_ks,
      AD = gof["AD"], p_AD = p_ad,
      CVM = gof["CVM"], p_CVM = p_cvm,
      par_raw = I(list(par))
    )
  }
  
  # 1. Log-EBPL (k = 4)
  f_eb <- mle_logEBPL(x, B_boot = B_boot, seed = seed)
  aicc_eb <- f_eb$AIC + (2 * 4 * 5) / (n - 4 - 1)
  rows[[1]] <- data.frame(
    Model = "Log-EBPL", k = 4,
    Estimates = paste(sprintf("%.4f", f_eb$par), collapse = ", "),
    AICc = aicc_eb, BIC = f_eb$BIC, HQIC = f_eb$HQIC,
    KS = f_eb$GOF["KS"], p_KS = f_eb$p_values["p_KS"],
    AD = f_eb$GOF["AD"], p_AD = f_eb$p_values["p_AD"],
    CVM = f_eb$GOF["CVM"], p_CVM = f_eb$p_values["p_CVM"],
    par_raw = I(list(f_eb$par))
  )
  
  # 2. MixLognormal (k = 5)
  nll_mln <- function(p) {
    if (p[1] <= 0.05 || p[1] >= 0.95 || p[3] <= 0.03 || p[5] <= 0.03 || p[2] >= p[4]) return(1e12)
    val <- -sum(log(dmixlnorm(x, p[1], p[2], p[3], p[4], p[5])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_mln <- optim(c(0.55, log(q25), 0.25, log(q75), 0.30), nll_mln, method = "Nelder-Mead", control = list(maxit = 6000))
  o_mln <- optim(o_mln$par, nll_mln, method = "L-BFGS-B", lower = c(0.05, -5, 0.03, -4, 0.03), upper = c(0.95, 8, 3, 10, 3))
  rows[[2]] <- eval_sim("MixLognormal", 5, o_mln$par, -o_mln$value, pmixlnorm, rmixlnorm)
  
  # 3. MixWeibull (k = 5)
  nll_mw <- function(p) {
    if (p[1] <= 0.05 || p[1] >= 0.95 || any(p[2:5] <= 0.05) || p[3] >= p[5]) return(1e12)
    val <- -sum(log(dmixweib(x, p[1], p[2], p[3], p[4], p[5])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_mw <- optim(c(0.55, 4, q25, 3, q75), nll_mw, method = "Nelder-Mead", control = list(maxit = 6000))
  o_mw <- optim(o_mw$par, nll_mw, method = "L-BFGS-B", lower = c(0.05, 0.1, 1e-4, 0.1, 1e-4), upper = c(0.95, 30, max(x)*2, 30, max(x)*3))
  rows[[3]] <- eval_sim("MixWeibull", 5, o_mw$par, -o_mw$value, pmixweib, rmixweib)
  
  # 4. MixGamma (k = 5)
  nll_mg <- function(p) {
    if (p[1] <= 0.05 || p[1] >= 0.95 || any(p[2:5] <= 0.05) || (p[2]/p[3]) >= (p[4]/p[5])) return(1e12)
    val <- -sum(log(dmixgamma(x, p[1], p[2], p[3], p[4], p[5])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_mg <- optim(c(0.55, 12, 12/q25, 10, 10/q75), nll_mg, method = "Nelder-Mead", control = list(maxit = 6000))
  o_mg <- optim(o_mg$par, nll_mg, method = "L-BFGS-B", lower = c(0.05, 0.1, 1e-4, 0.1, 1e-4), upper = c(0.95, 150, 150, 150, 150))
  rows[[4]] <- eval_sim("MixGamma", 5, o_mg$par, -o_mg$value, pmixgamma, rmixgamma)
  
  # 5. GB2 (k = 4)
  nll_gb2 <- function(p) {
    if (any(p <= c(0.1, 1e-4, 0.05, 0.05)) || any(p > c(25, max(x) * 5, 50, 50))) return(1e12)
    val <- -sum(log(dgb2(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_gb2 <- optim(c(2, med, 1, 1), nll_gb2, method = "Nelder-Mead", control = list(maxit = 5000))
  o_gb2 <- optim(o_gb2$par, nll_gb2, method = "L-BFGS-B", lower = c(0.1, 1e-4, 0.05, 0.05), upper = c(25, max(x) * 5, 50, 50))
  rows[[5]] <- eval_sim("GB2", 4, o_gb2$par, -o_gb2$value, pgb2, function(nn, a, b, p, q) qgb2(runif(nn), a, b, p, q))
  
  # 6. Pareto IV (k = 4)
  nll_p4 <- function(p) {
    if (p[1] >= min(x) || any(p[2:4] <= 1e-4) || any(p > c(min(x) - 1e-6, max(x) * 5, 10, 50))) return(1e12)
    val <- -sum(log(dpareto4(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_p4 <- optim(c(min(x) * 0.5, med, 0.5, 1.5), nll_p4, method = "Nelder-Mead", control = list(maxit = 5000))
  o_p4 <- optim(o_p4$par, nll_p4, method = "L-BFGS-B", lower = c(-100, 1e-4, 0.02, 0.05), upper = c(min(x) - 1e-6, max(x) * 5, 10, 50))
  rows[[6]] <- eval_sim("ParetoIV", 4, o_p4$par, -o_p4$value, ppareto4, function(nn, mu, s, g, al) qpareto4(runif(nn), mu, s, g, al))
  
  res <- do.call(rbind, rows)
  res[order(res$AICc), ]
}

fmt_bold <- function(vec, digits = 3, mode = "min") {
  best_v <- if (mode == "min") min(vec, na.rm = TRUE) else max(vec, na.rm = TRUE)
  sapply(vec, function(v) {
    s <- sprintf(paste0("%.", digits, "f"), v)
    s_tex <- ifelse(v < 0, paste0("$-$", sub("-", "", s)), s)
    if (abs(v - best_v) < 1e-9) paste0("\\textbf{", s_tex, "}") else s_tex
  })
}

# 3. RUN ALL 4 BIMODAL DATASETS & EXPORT TABLES + 2x2 FIGURE

datasets_bim4 <- list(
  list(x = data_bim1, code = "5_bimodal_prices",    title = "(a) Coffee prices: market-wide (n = 37)",
       cap = "Goodness-of-fit statistics and information criteria for dataset 5\\_bimodal\\_prices ($n = 37$).", lbl = "tab:5_bimodal_prices", bins = 12),
  list(x = data_bim2, code = "coffee_8580_2020_10", title = "(b) Coffee prices: Chain 8580 (n = 62)",
       cap = "Goodness-of-fit statistics and information criteria for dataset coffee\\_8580\\_2020\\_10 ($n = 62$).", lbl = "tab:coffee_8580", bins = 14),
  list(x = data_bim3, code = "P95IRSvsCensus",      title = "(c) Income Inequality Ratio P95 (n = 66)",
       cap = "Goodness-of-fit statistics and information criteria for dataset P95IRSvsCensus ($n = 66$).", lbl = "tab:P95IRSvsCensus", bins = 14),
  list(x = data_bim4, code = "beertax",             title = "(d) US State Beer Tax Rates (n = 336)",
       cap = "Goodness-of-fit statistics and information criteria for dataset beertax ($n = 336$).", lbl = "tab:beertax", bins = 22)
)

model_levels <- c("Log-EBPL", "MixLognormal", "MixWeibull", "MixGamma", "GB2", "ParetoIV")
pal_6 <- c("Log-EBPL" = "#D55E00", "MixLognormal" = "#009E73", "MixWeibull" = "#E69F00",
           "MixGamma" = "#CC79A7", "GB2" = "#0072B2", "ParetoIV" = "#56B4E9")
lty_6 <- c("Log-EBPL" = "solid", "MixLognormal" = "dashed", "MixWeibull" = "dotdash",
           "MixGamma" = "longdash", "GB2" = "dotted", "ParetoIV" = "twodash")

tex_bim4 <- c()
plots_bim4 <- list()

for (idx in seq_along(datasets_bim4)) {
  ds <- datasets_bim4[[idx]]
  message(sprintf("\n[%d/4] Estimating all 6 models for bimodal dataset %s (n = %d)...", idx, ds$code, length(ds$x)))
  df_res <- fit_bimodal_6(ds$x, B_boot = 2000, seed = 42)
  print(df_res[, c("Model", "k", "Estimates", "AICc", "BIC", "HQIC", "KS", "p_KS", "AD", "p_AD")], row.names = FALSE)
  
  wiersze <- sapply(1:nrow(df_res), function(i) {
    paste0(df_res$Model[i], " & ", df_res$k[i], " & \\footnotesize{", df_res$Estimates[i], "} & ",
           fmt_bold(df_res$AICc, 3, "min")[i], " & ", fmt_bold(df_res$BIC, 3, "min")[i], " & ",
           fmt_bold(df_res$HQIC, 3, "min")[i], " & ", fmt_bold(df_res$KS, 4, "min")[i], " & ",
           fmt_bold(df_res$p_KS, 4, "max")[i], " & ", fmt_bold(df_res$AD, 4, "min")[i], " & ",
           fmt_bold(df_res$p_AD, 4, "max")[i], " & ", fmt_bold(df_res$CVM, 4, "min")[i], " & ",
           fmt_bold(df_res$p_CVM, 4, "max")[i], " \\\\")
  })
  
  tex_bim4 <- c(
    tex_bim4,
    "\\begin{table}[htbp]", "\\centering",
    paste0("\\caption{", ds$cap, "}"), paste0("\\label{", ds$lbl, "}"),
    "\\resizebox{\\textwidth}{!}{%",
    "\\begin{tabular}{lclrrrrrrrrr}", "\\toprule",
    "\\textbf{Model} & $k$ & \\textbf{MLE Estimates} & \\textbf{AICc} & \\textbf{BIC} & \\textbf{HQIC} & \\textbf{K-S} & $p_{\\text{K-S}}$ & \\textbf{AD} & $p_{\\text{AD}}$ & \\textbf{CVM} & $p_{\\text{CVM}}$ \\\\",
    "\\midrule", wiersze, "\\bottomrule", "\\end{tabular}%", "}", "\\end{table}", ""
  )
  
  p_eb  <- df_res$par_raw[[which(df_res$Model == "Log-EBPL")]]
  p_mln <- df_res$par_raw[[which(df_res$Model == "MixLognormal")]]
  p_mw  <- df_res$par_raw[[which(df_res$Model == "MixWeibull")]]
  p_mg  <- df_res$par_raw[[which(df_res$Model == "MixGamma")]]
  p_gb2 <- df_res$par_raw[[which(df_res$Model == "GB2")]]
  p_p4  <- df_res$par_raw[[which(df_res$Model == "ParetoIV")]]
  
  xmin_plot <- max(1e-3, min(ds$x) * 0.88)
  xmax_plot <- max(ds$x) * 1.05
  grid <- sort(c(seq(xmin_plot, xmax_plot, length.out = 700), p_eb[1]))
  
  df_curves <- rbind(
    data.frame(x = grid, y = dlogEBPL(grid, p_eb[1], p_eb[2], p_eb[3], p_eb[4]), Model = "Log-EBPL"),
    data.frame(x = grid, y = dmixlnorm(grid, p_mln[1], p_mln[2], p_mln[3], p_mln[4], p_mln[5]), Model = "MixLognormal"),
    data.frame(x = grid, y = dmixweib(grid, p_mw[1], p_mw[2], p_mw[3], p_mw[4], p_mw[5]), Model = "MixWeibull"),
    data.frame(x = grid, y = dmixgamma(grid, p_mg[1], p_mg[2], p_mg[3], p_mg[4], p_mg[5]), Model = "MixGamma"),
    data.frame(x = grid, y = dgb2(grid, p_gb2[1], p_gb2[2], p_gb2[3], p_gb2[4]), Model = "GB2"),
    data.frame(x = grid, y = dpareto4(grid, p_p4[1], p_p4[2], p_p4[3], p_p4[4]), Model = "ParetoIV")
  )
  df_curves <- df_curves[is.finite(df_curves$y), ]
  df_curves$Model <- factor(df_curves$Model, levels = model_levels)
  
  plots_bim4[[idx]] <- ggplot(data.frame(x = ds$x), aes(x = x)) +
    geom_histogram(aes(y = after_stat(density)), bins = ds$bins, fill = "grey88", color = "grey55") +
    geom_line(data = df_curves, aes(x = x, y = y, color = Model, linetype = Model), linewidth = 1.0) +
    coord_cartesian(xlim = c(xmin_plot, xmax_plot)) +
    scale_color_manual(name = NULL, values = pal_6) +
    scale_linetype_manual(name = NULL, values = lty_6) +
    theme_bw(base_size = 10) +
    labs(title = ds$title, x = "Value", y = "Density") +
    theme(legend.position = "bottom", legend.key.width = unit(1.3, "cm")) +
    guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))
}

writeLines(tex_bim4, file.path(out_dir, "Table_10_13.tex"))
fig_bim4 <- (plots_bim4[[1]] | plots_bim4[[2]]) / (plots_bim4[[3]] | plots_bim4[[4]]) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

ggsave(file.path(out_dir, "Figure_3.pdf"), plot = fig_bim4, width = 12.0, height = 8.8, dpi = 300)
print(fig_bim4)
message("Files saved to folder inst/output")
