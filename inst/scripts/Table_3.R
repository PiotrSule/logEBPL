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

# Helper function to compute the 4 sample summary characteristics (Pearson definitions)
emp_4chars <- function(x) {
  m <- mean(x)
  v <- mean((x - m)^2)
  s <- mean((x - m)^3) / (v^1.5)
  k <- mean((x - m)^4) / (v^2)
  c(mean = m, variance = v, skewness = s, kurtosis = k)
}

N_sim <- 500000

cases_moments <- list(
  list(
    name = "Case I: $(10, 0.12, 1.0, 1.0)$",
    desc = "\\textit{(Symmetric log-Laplace)}",
    eq   = "Theoretical (Eq.~\\ref{eq:b1_mean_var})",
    m = 10, s = 0.12, a = 1.0, b = 1.0
  ),
  list(
    name = "Case II: $(10, 0.12, 1.0, 1.8)$",
    desc = "\\textit{(Asymmetric exponential)}",
    eq   = "Theoretical (Eqs.~\\ref{eq:a1_mean_var}--\\ref{eq:a1_skew_kurt})",
    m = 10, s = 0.12, a = 1.0, b = 1.8
  ),
  list(
    name = "Case III: $(10, 0.35, 2.0, 1.8)$",
    desc = "\\textit{(Asymmetric bimodal)}",
    eq   = "Theoretical (Eq.~\\ref{eq:log_ebpl_moments})",
    m = 10, s = 0.35, a = 2.0, b = 1.8
  )
)

tex_lines <- capture.output({
  cat("\\begin{table}[htbp]\n\\centering\n")
  cat("\\caption{Comparison of exact theoretical and Monte Carlo simulated ($N = 500{,}000$) summary characteristics for selected $\\mathrm{Log\\text{-}EBPL}(m, \\sigma, a, b)$ parameter configurations.}\n")
  cat("\\label{tab:sim_moments}\n")
  cat("\\resizebox{\\textwidth}{!}{%\n")
  cat("\\begin{tabular}{llrrrr}\n\\toprule\n")
  cat("\\textbf{Parameter Configuration} & \\textbf{Method} & \\textbf{Mean ($\\mu$)} & \\textbf{Variance} & \\textbf{Skewness ($\\gamma_1$)} & \\textbf{Kurtosis ($\\beta_2$)} \\\\\n")
  
  for (cs in cases_moments) {
    theo <- unlist(slogEBPL(m = cs$m, sigma = cs$s, a = cs$a, b = cs$b))
    emp  <- emp_4chars(rlogEBPL(N_sim, m = cs$m, sigma = cs$s, a = cs$a, b = cs$b))
    
    cat("\\midrule\n")
    cat(sprintf("%s & %s & %s \\\\\n",
                cs$name, cs$eq, paste(sprintf("$%.4f$", theo), collapse = " & ")))
    cat(sprintf("%s & Simulated ($N = 500{,}000$) & %s \\\\\n",
                cs$desc, paste(sprintf("$%.4f$", emp), collapse = " & ")))
  }
  
  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{table}\n")
})

writeLines(tex_lines, file.path(out_dir, "Table_3.tex"))
message("File saved to file: ", file.path(out_dir, "Table_3.tex"))
