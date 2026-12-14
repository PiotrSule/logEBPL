library(LogEBPL)
set.seed(42)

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


N_sim <- 500000
probs <- c(0.05, 0.25, 0.50, 0.75, 0.95)

cases <- list(
  list(name = "Case I: $(10, 0.12, 1.0, 1.0)$", desc = "\\textit{(Symmetric log-Laplace)}",   m = 10, s = 0.12, a = 1.0, b = 1.0),
  list(name = "Case II: $(10, 0.12, 1.0, 1.8)$", desc = "\\textit{(Asymmetric exponential)}", m = 10, s = 0.12, a = 1.0, b = 1.8),
  list(name = "Case III: $(10, 0.35, 2.0, 1.8)$", desc = "\\textit{(Asymmetric bimodal)}",    m = 10, s = 0.35, a = 2.0, b = 1.8)
)

tex_lines <- capture.output({
  cat("\\begin{table}[htbp]\n\\centering\n")
  cat("\\caption{Comparison of exact theoretical quantiles (Theorem~\\ref{thm:log_ebpl_quantile}) and Monte Carlo simulated quantiles ($N = 500{,}000$) for selected $\\mathrm{Log\\text{-}EBPL}(m, \\sigma, a, b)$ configurations.}\n")
  cat("\\label{tab:sim_quantiles}\n")
  cat("\\resizebox{\\textwidth}{!}{%\n")
  cat("\\begin{tabular}{llrrrrr}\n\\toprule\n")
  cat("\\textbf{Parameter Configuration} & \\textbf{Method} & $Q(0.05)$ & $Q(0.25)$ & $Q(0.50)$ & $Q(0.75)$ & $Q(0.95)$ \\\\\n")
  
  for (cs in cases) {
    q_theo <- qlogEBPL(probs, m = cs$m, sigma = cs$s, a = cs$a, b = cs$b)
    x_sim  <- rlogEBPL(N_sim, m = cs$m, sigma = cs$s, a = cs$a, b = cs$b)
    q_emp  <- as.numeric(quantile(x_sim, probs = probs))
    
    cat("\\midrule\n")
    cat(sprintf("%s & Theoretical (Eq.~\\ref{eq:log_ebpl_quantile}) & %s \\\\\n",
                cs$name, paste(sprintf("$%.4f$", q_theo), collapse = " & ")))
    cat(sprintf("%s & Simulated ($N = 500{,}000$) & %s \\\\\n",
                cs$desc, paste(sprintf("$%.4f$", q_emp), collapse = " & ")))
  }
  
  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{table}\n")
})

writeLines(tex_lines, file.path(out_dir, "Table_1.tex"))
message("File saved to file: ", file.path(out_dir, "Table_1.tex"))
