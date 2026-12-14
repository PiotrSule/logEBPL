library(LogEBPL)
set.seed(42)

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

# Helper function to compute the 4 sample summary characteristics
emp_4chars <- function(x) {
  m <- mean(x)
  v <- mean((x - m)^2)
  s <- mean((x - m)^3) / (v^1.5)
  k <- mean((x - m)^4) / (v^2)
  c(mean = m, variance = v, skewness = s, kurtosis = k)
}

N_sim <- 500000

cases_ratio <- list(
  list(
    name = "Ratio I: Equal-scale log-Laplace",
    par_desc = "$\\boldsymbol{\\theta}_1 = (10, 0.10, 1, 1), \\; \\boldsymbol{\\theta}_2 = (12, 0.10, 1, 1)$",
    eq   = "Theoretical (Theorem~\\ref{thm:log_ebpl_ratio_chars})",
    p1 = c(10, 0.10, 1.0, 1.0),
    p2 = c(12, 0.10, 1.0, 1.0)
  ),
  list(
    name = "Ratio II: Asymmetric exponential",
    par_desc = "$\\boldsymbol{\\theta}_1 = (10, 0.10, 1, 1.5), \\; \\boldsymbol{\\theta}_2 = (12, 0.12, 1, 0.8)$",
    eq   = "Theoretical (Theorem~\\ref{thm:log_ebpl_ratios})",
    p1 = c(10, 0.10, 1.0, 1.5),
    p2 = c(12, 0.12, 1.0, 0.8)
  ),
  list(
    name = "Ratio III: Bimodal price regimes",
    par_desc = "$\\boldsymbol{\\theta}_1 = (10, 0.25, 2.0, 1.5), \\; \\boldsymbol{\\theta}_2 = (11, 0.28, 2.2, 0.9)$",
    eq   = "Theoretical (Theorem~\\ref{thm:log_ebpl_ratios})",
    p1 = c(10, 0.25, 2.0, 1.5),
    p2 = c(11, 0.28, 2.2, 0.9)
  )
)

tex_lines <- capture.output({
  cat("\\begin{table}[htbp]\n\\centering\n")
  cat("\\caption{Comparison of exact theoretical and Monte Carlo simulated ($N = 500{,}000$) summary characteristics for the ratio $I = X_2 / X_1$ of independent $\\mathrm{Log\\text{-}EBPL}(\\boldsymbol{\\theta}_j)$ variables ($j = 1, 2$).}\n")
  cat("\\label{tab:sim_ratio}\n")
  cat("\\resizebox{\\textwidth}{!}{%\n")
  cat("\\begin{tabular}{llrrrr}\n\\toprule\n")
  cat("\\textbf{Configuration} & \\textbf{Method} & \\textbf{Mean ($\\mu_I$)} & \\textbf{Variance} & \\textbf{Skewness ($\\gamma_{1,I}$)} & \\textbf{Kurtosis ($\\beta_{2,I}$)} \\\\\n")
  
  for (cs in cases_ratio) {
    theo <- unlist(sratio_logEBPL(cs$p1[1], cs$p1[2], cs$p1[3], cs$p1[4],
                                  cs$p2[1], cs$p2[2], cs$p2[3], cs$p2[4]))
    x1_sim <- rlogEBPL(N_sim, cs$p1[1], cs$p1[2], cs$p1[3], cs$p1[4])
    x2_sim <- rlogEBPL(N_sim, cs$p2[1], cs$p2[2], cs$p2[3], cs$p2[4])
    emp    <- emp_4chars(x2_sim / x1_sim)
    
    cat("\\midrule\n")
    cat(sprintf("\\textbf{%s} & %s & %s \\\\\n",
                cs$name, cs$eq, paste(sprintf("$%.4f$", theo), collapse = " & ")))
    cat(sprintf("\\footnotesize{%s} & Simulated ($N = 500{,}000$) & %s \\\\\n",
                cs$par_desc, paste(sprintf("$%.4f$", emp), collapse = " & ")))
  }
  
  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{table}\n")
})

writeLines(tex_lines, file.path(out_dir, "Table_4.tex"))
message("File saved to file: ", file.path(out_dir, "Table_4.tex"))
