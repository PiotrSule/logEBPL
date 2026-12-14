library(ggplot2)
library(patchwork)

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

# 1. FOUR UNIMODAL ECONOMIC & SCANNER DATASETS

data_3i <- c(
  0.691056996, 0.703663926, 0.710853961, 0.823822694, 0.902518512,
  0.908884814, 0.939786247, 0.944526336, 0.948022049, 0.949720670,
  0.951710462, 0.961004879, 0.963389834, 0.972497219, 0.976406850,
  0.977047794, 0.981181599, 0.987047904, 1.003936737, 1.010086767,
  1.016442644, 1.024484688, 1.059228488, 1.103439168, 1.103465754,
  1.285144900, 1.411937410, 1.673117231
)

data_4I <- c(
  0.540161293, 0.856067635, 0.876901244, 0.886078592, 0.907111094,
  0.909501809, 0.917237874, 0.933306651, 0.936788712, 0.943011919,
  0.943159587, 0.949304394, 0.960100325, 0.978767410, 0.979687586,
  0.985679899, 0.986488444, 0.990934178, 0.993331223, 0.996120485,
  0.996377958, 0.996472501, 0.998552972, 0.999514269, 1.000000000,
  1.000000000, 1.000000000, 1.000587496, 1.000625506, 1.001373344,
  1.001445806, 1.001453483, 1.002133419, 1.002785619, 1.004100731,
  1.005488369, 1.009132472, 1.009740017, 1.009825699, 1.011261193,
  1.011320860, 1.012896296, 1.013717975, 1.013786970, 1.016361955,
  1.017338476, 1.017428766, 1.018336192, 1.030991974, 1.031936810,
  1.035448194, 1.035488828, 1.035499102, 1.047244057, 1.051193207,
  1.056232687, 1.059932895, 1.063867114, 1.067728157, 1.068143313,
  1.075381128, 1.076755206, 1.080451525, 1.080948799, 1.084386061,
  1.087610836, 1.092345598, 1.095293809, 1.103937246, 1.107544063,
  1.110325589, 1.127405052, 1.129855557, 1.131806753, 1.133001354,
  1.134819267, 1.135761572, 1.138254156, 1.141200909, 1.142213888,
  1.146154342, 1.150285039, 1.153109816, 1.153644105, 1.165585867,
  1.176958797, 1.190304953, 1.231929586, 1.232356150, 1.243734409,
  1.251271258, 1.252241413, 1.253412686, 1.291770524, 1.315216373,
  1.322779037, 1.346607930, 1.366168585
)

data_coffee23 <- local({
  data("coffee", package = "PriceIndices", envir = environment())
  df <- get("coffee", envir = environment())
  id_col <- intersect(c("prodID", "code", "id"), names(df))[1]
  df$ym <- format(as.Date(df$time), "%Y-%m")
  p_base <- aggregate(prices ~ get(id_col), data = subset(df, ym == "2018-12"), FUN = mean)
  p_curr <- aggregate(prices ~ get(id_col), data = subset(df, ym == "2019-01"), FUN = mean)
  names(p_base) <- c("id", "p0"); names(p_curr) <- c("id", "pt")
  m_df <- merge(p_base, p_curr, by = "id")
  sort(m_df$pt / m_df$p0)
})

data_2k <- c(
  4.196739636, 4.622069094, 4.637510143, 4.640681399, 4.648870616,
  4.650421495, 5.347366114, 5.357947429, 5.364460117, 5.425431902,
  5.432399403, 5.494544788, 5.507025082, 5.526810367, 5.540815907,
  5.560475809, 5.575701239, 5.599121056, 5.626692027, 5.637844845,
  5.638797167, 5.656097588, 5.690000000, 5.808161765, 5.876045083,
  6.071602612, 6.071945688, 6.112473457, 6.122386552, 6.130364316,
  6.140164099, 6.147289212, 6.170928125, 6.203627102, 6.403641150,
  6.578158733, 6.592984484, 6.625784218, 6.689076226, 6.702384500,
  6.716270502, 6.717189037, 6.717522538, 6.718307521, 6.744370817,
  6.903396561, 6.936283882, 6.985967672, 7.022665287, 7.161129314,
  7.232547605, 7.283196640, 7.291614528, 7.426641072, 7.436935784,
  7.440004060, 7.560395633, 7.591342554, 7.630467472, 7.737034651,
  7.744238315, 7.810242500, 7.811887776, 7.817176942, 7.821360345,
  7.834674920, 7.864163860, 7.912587505, 7.961721378, 8.457648073,
  8.487502958, 8.714932482, 8.743364790, 8.752574301, 8.756872854,
  8.793403577, 8.841872957, 9.072329799, 9.105873606, 9.203609958,
  9.946705856, 10.17922213, 10.30346299, 10.55465810, 10.62769692,
  11.08793035, 11.17663518, 11.73988764, 11.75563550, 11.83042931,
  12.12000000, 12.55502552, 16.12052774, 16.13815425, 16.25980220,
  16.41647702, 16.78930950, 16.99231635, 17.57618795, 18.77508289,
  19.86625992, 31.00375634, 31.38805527, 31.75898897, 31.82255393,
  86.50873654
)


# 2. STABILIZED DENSITY FUNCTIONS & AICc EVALUATION PIPELINE


dgb2 <- function(x, a, b, p, q) {
  z <- (x / b)^a
  log_f <- log(abs(a)) + (a * p - 1) * log(x) - (a * p) * log(b) - lbeta(p, q) - (p + q) * log1p(z)
  exp(log_f)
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
  res <- numeric(length(x))
  ok <- x > mu
  if (any(ok)) {
    s <- (x[ok] - mu) / sigma
    z <- s^(1 / gamma)
    log_f <- log(alpha) - log(gamma) - log(sigma) + (1 / gamma - 1) * log(s) - (alpha + 1) * log1p(z)
    res[ok] <- exp(log_f)
  }
  res
}
ppareto4 <- function(x, mu, sigma, gamma, alpha) {
  ifelse(x <= mu, 0, 1 - (1 + ((x - mu) / sigma)^(1 / gamma))^(-alpha))
}
qpareto4 <- function(u, mu, sigma, gamma, alpha) {
  mu + sigma * (((1 - u)^(-1 / alpha) - 1)^gamma)
}

dinvweibull <- function(x, a, b) (b / a) * ((a / x)^(b + 1)) * exp(-((a / x)^b))
pinvweibull <- function(x, a, b) exp(-((a / x)^b))
qinvweibull <- function(u, a, b) a * ((-log(u))^(-1 / b))

calc_gof_vec <- function(x, cdf_fn, plist) {
  u <- sort(do.call(cdf_fn, c(list(x), plist)))
  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  n <- length(u); i <- seq_len(n)
  c(KS  = max(pmax(i / n - u, u - (i - 1) / n)),
    AD  = -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u)))),
    CVM = 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2))
}

fit_all_6 <- function(x, B_boot = 2000, seed = 42) {
  set.seed(seed)
  n <- length(x); med <- median(x); sd_l <- sd(log(x)); mu_l <- mean(log(x))
  rows <- list()
  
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
  
  eval_mod <- function(name, k, par, ll, cdf_fn, q_fn) {
    plist <- as.list(par)
    gof <- calc_gof_vec(x, cdf_fn, plist)
    bmat <- replicate(B_boot, {
      xb <- do.call(q_fn, c(list(runif(n)), plist))
      calc_gof_vec(xb, cdf_fn, plist)
    })
    aic_v  <- 2 * k - 2 * ll
    aicc_v <- aic_v + (2 * k * (k + 1)) / (n - k - 1)
    data.frame(
      Model = name, k = k,
      Estimates = paste(sprintf("%.4f", par), collapse = ", "),
      AICc = aicc_v, BIC = k * log(n) - 2 * ll, HQIC = 2 * k * log(log(n)) - 2 * ll,
      KS = gof["KS"], p_KS = mean(bmat["KS", ] >= gof["KS"]),
      AD = gof["AD"], p_AD = mean(bmat["AD", ] >= gof["AD"]),
      CVM = gof["CVM"], p_CVM = mean(bmat["CVM", ] >= gof["CVM"]),
      par_raw = I(list(par))
    )
  }
  
  # 2. GB2 (k = 4)
  nll_gb2 <- function(p) {
    if (any(p <= c(0.1, 1e-4, 0.05, 0.05)) || any(p > c(25, max(x) * 5, 50, 50))) return(1e12)
    val <- -sum(log(dgb2(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_gb2 <- optim(c(2, med, 1, 1), nll_gb2, method = "Nelder-Mead", control = list(maxit = 5000))
  o_gb2 <- optim(o_gb2$par, nll_gb2, method = "L-BFGS-B",
                 lower = c(0.1, 1e-4, 0.05, 0.05), upper = c(25, max(x) * 5, 50, 50))
  rows[[2]] <- eval_mod("GB2", 4, o_gb2$par, -o_gb2$value, pgb2, qgb2)
  
  
  # 3. Pareto IV (k = 4)
  nll_p4 <- function(p) {
    if (p[1] >= min(x) || any(p[2:4] <= 1e-4) || any(p > c(min(x) - 1e-6, max(x) * 5, 10, 100))) return(1e12)
    val <- -sum(log(dpareto4(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_p4 <- optim(c(min(x) * 0.5, med, 0.5, 1.5), nll_p4, method = "Nelder-Mead", control = list(maxit = 6000))
  o_p4 <- optim(o_p4$par, nll_p4, method = "L-BFGS-B",
                lower = c(-100, 1e-4, 0.01, 0.05), upper = c(min(x) - 1e-6, max(x) * 5, 10, 100))
  rows[[3]] <- eval_mod("ParetoIV", 4, o_p4$par, -o_p4$value, ppareto4, qpareto4)
  
  # 4. Lognormal (k = 2)
  rows[[4]] <- eval_mod("Lognormal", 2, c(mu_l, sd_l), sum(dlnorm(x, mu_l, sd_l, log = TRUE)), plnorm, qlnorm)
  
  # 5. LogLogistic (k = 2)
  nll_ll <- function(p) {
    if (any(p <= 1e-4)) return(1e12)
    -sum(dlogis(log(x), log(p[1]), p[2], log = TRUE) - log(x))
  }
  o_ll <- optim(c(med, sd_l * 0.6), nll_ll, method = "Nelder-Mead")
  rows[[5]] <- eval_mod("LogLogistic", 2, o_ll$par, -o_ll$value,
                        function(q, a, s) plogis(log(q), log(a), s),
                        function(u, a, s) exp(qlogis(u, log(a), s)))
  
  # 6. InvWeibull (k = 2)
  nll_iw <- function(p) {
    if (any(p <= 1e-4)) return(1e12)
    val <- -sum(log(dinvweibull(x, p[1], p[2])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_iw <- optim(c(med, 2), nll_iw, method = "Nelder-Mead")
  rows[[6]] <- eval_mod("InvWeibull", 2, o_iw$par, -o_iw$value, pinvweibull, qinvweibull)
  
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

# 3. RUN ALL 4 UNIMODAL DATASETS & EXPORT AICc TABLES + 2x2 FIGURE

datasets_uni4 <- list(
  list(x = data_3i,       code = "3i",           title = "(a) Dataset 3i (Rice price relatives, n = 28)",
       cap = "Goodness-of-fit statistics and information criteria for Dataset~3i ($n = 28$).", lbl = "tab:3i", bins = 12, ymax = 6, xmax_q = 1.0),
  list(x = data_4I,       code = "4I",           title = "(b) Dataset 4I (Coffee price relatives, n = 98)",
       cap = "Goodness-of-fit statistics and information criteria for Dataset~4I ($n = 98$).", lbl = "tab:4I", bins = 20, ymax = 6.5, xmax_q = 1.0),
  list(x = data_coffee23, code = "coffee_rel23", title = "(c) Dataset coffee_rel23 (Aggregated relatives, n = 23)",
       cap = "Goodness-of-fit statistics and information criteria for dataset coffee\\_rel23 ($n = 23$).", lbl = "tab:coffee_rel23", bins = 10, ymax = 5.5, xmax_q = 1.0),
  list(x = data_2k,       code = "2k",           title = "(d) Dataset 2k (Drinking yogurt prices, n = 106)",
       cap = "Goodness-of-fit statistics and information criteria for Dataset~2k ($n = 106$).", lbl = "tab:2k", bins = 22, ymax = 0.4, xmax_q = 0.96)
)

model_levels <- c("Log-EBPL", "GB2", "ParetoIV", "Lognormal", "LogLogistic", "InvWeibull")
pal_6 <- c(
  "Log-EBPL"    = "#D55E00",
  "GB2"         = "#0072B2",
  "ParetoIV"    = "#CC79A7",
  "Lognormal"   = "#009E73",
  "LogLogistic" = "#E69F00",
  "InvWeibull"  = "#56B4E9"
)
lty_6 <- c(
  "Log-EBPL"    = "solid",
  "GB2"         = "dashed",
  "ParetoIV"    = "dotdash",
  "Lognormal"   = "dotted",
  "LogLogistic" = "longdash",
  "InvWeibull"  = "twodash"
)

tex_uni4 <- c()
plots_uni4 <- list()

for (idx in seq_along(datasets_uni4)) {
  ds <- datasets_uni4[[idx]]
  message(sprintf("\n[%d/4] Estimating all 6 models (AICc) for %s (n = %d)...", idx, ds$code, length(ds$x)))
  df_res <- fit_all_6(ds$x, B_boot = 2000, seed = 42)
  print(df_res[, c("Model", "k", "Estimates", "AICc", "BIC", "HQIC", "KS", "p_KS", "AD", "p_AD")], row.names = FALSE)
  
  wiersze <- sapply(1:nrow(df_res), function(i) {
    paste0(df_res$Model[i], " & ", df_res$k[i], " & \\footnotesize{", df_res$Estimates[i], "} & ",
           fmt_bold(df_res$AICc, 3, "min")[i], " & ", fmt_bold(df_res$BIC, 3, "min")[i], " & ",
           fmt_bold(df_res$HQIC, 3, "min")[i], " & ", fmt_bold(df_res$KS, 4, "min")[i], " & ",
           fmt_bold(df_res$p_KS, 4, "max")[i], " & ", fmt_bold(df_res$AD, 4, "min")[i], " & ",
           fmt_bold(df_res$p_AD, 4, "max")[i], " & ", fmt_bold(df_res$CVM, 4, "min")[i], " & ",
           fmt_bold(df_res$p_CVM, 4, "max")[i], " \\\\")
  })
  
  tex_uni4 <- c(
    tex_uni4,
    "\\begin{table}[htbp]", "\\centering",
    paste0("\\caption{", ds$cap, "}"), paste0("\\label{", ds$lbl, "}"),
    "\\resizebox{\\textwidth}{!}{%",
    "\\begin{tabular}{lclrrrrrrrrr}", "\\toprule",
    "\\textbf{Model} & $k$ & \\textbf{MLE Estimates} & \\textbf{AICc} & \\textbf{BIC} & \\textbf{HQIC} & \\textbf{K-S} & $p_{\\text{K-S}}$ & \\textbf{AD} & $p_{\\text{AD}}$ & \\textbf{CVM} & $p_{\\text{CVM}}$ \\\\",
    "\\midrule", wiersze, "\\bottomrule", "\\end{tabular}%", "}", "\\end{table}", ""
  )
  
  p_eb  <- df_res$par_raw[[which(df_res$Model == "Log-EBPL")]]
  p_gb2 <- df_res$par_raw[[which(df_res$Model == "GB2")]]
  p_p4  <- df_res$par_raw[[which(df_res$Model == "ParetoIV")]]
  p_ln  <- df_res$par_raw[[which(df_res$Model == "Lognormal")]]
  p_ll  <- df_res$par_raw[[which(df_res$Model == "LogLogistic")]]
  p_iw  <- df_res$par_raw[[which(df_res$Model == "InvWeibull")]]
  
  xmin_plot <- max(1e-3, min(ds$x) * 0.88)
  xmax_plot <- if (ds$xmax_q < 1.0) as.numeric(quantile(ds$x, ds$xmax_q)) else max(ds$x) * 1.05
  grid <- sort(c(seq(xmin_plot, p_eb[1] - 5e-4, length.out = 350),
                 seq(p_eb[1] + 5e-4, xmax_plot, length.out = 350)))
  
  df_curves <- rbind(
    data.frame(x = grid, y = dlogEBPL(grid, p_eb[1], p_eb[2], p_eb[3], p_eb[4]), Model = "Log-EBPL"),
    data.frame(x = grid, y = dgb2(grid, p_gb2[1], p_gb2[2], p_gb2[3], p_gb2[4]), Model = "GB2"),
    data.frame(x = grid, y = dpareto4(grid, p_p4[1], p_p4[2], p_p4[3], p_p4[4]), Model = "ParetoIV"),
    data.frame(x = grid, y = dlnorm(grid, p_ln[1], p_ln[2]), Model = "Lognormal"),
    data.frame(x = grid, y = dlogis(log(grid), log(p_ll[1]), p_ll[2]) / grid, Model = "LogLogistic"),
    data.frame(x = grid, y = dinvweibull(grid, p_iw[1], p_iw[2]), Model = "InvWeibull")
  )
  df_curves <- df_curves[is.finite(df_curves$y), ]
  df_curves$Model <- factor(df_curves$Model, levels = model_levels)
  
  plots_uni4[[idx]] <- ggplot(data.frame(x = ds$x), aes(x = x)) +
    geom_histogram(aes(y = after_stat(density)), bins = ds$bins, fill = "grey88", color = "grey55") +
    geom_line(data = df_curves, aes(x = x, y = y, color = Model, linetype = Model), linewidth = 0.95) +
    coord_cartesian(xlim = c(xmin_plot, xmax_plot), ylim = c(0, ds$ymax)) +
    scale_color_manual(name = NULL, values = pal_6) +
    scale_linetype_manual(name = NULL, values = lty_6) +
    theme_bw(base_size = 10) +
    labs(title = ds$title, x = "Value", y = "Density") +
    theme(legend.position = "bottom", legend.key.width = unit(1.3, "cm")) +
    guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))
}

writeLines(tex_uni4, file.path(out_dir, "Table_6_9.tex"))
fig_uni4 <- (plots_uni4[[1]] | plots_uni4[[2]]) / (plots_uni4[[3]] | plots_uni4[[4]]) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

ggsave(file.path(out_dir, "Figure_2.pdf"), plot = fig_uni4, width = 12.0, height = 8.8, dpi = 300)

print(fig_uni4)
message("Files saved to folder inst/output")