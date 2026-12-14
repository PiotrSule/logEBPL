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

# Direct series formula from Theorem 4 (Eq. 10) for E[X^r]
elogEBPL_series <- function(r = 1, m = 1, sigma = 1, a = 2, b = 1.8, K_max = 60, J_max = 60) {
  if (a < 1) return(Inf)
  if (a == 1 && (r <= -b / sigma || r >= 1 / sigma)) return(Inf)
  
  j_end <- if (abs(b - round(b)) < 1e-12 && b >= 1) as.integer(round(b) - 1) else J_max
  j_vec <- 0:j_end
  binom_part <- b * (2^(b - 1)) * choose(b - 1, j_vec) * ((-1)^j_vec) / (2^j_vec)
  
  k_vec <- 0:K_max
  terms_k <- sapply(k_vec, function(k) {
    pref_k <- ((r * sigma)^k) / factorial(k) * gamma(1 + k / a)
    left_k <- ((-1)^k) / (b^(k / a))
    right_k <- sum(binom_part / ((j_vec + 1)^(1 + k / a)))
    pref_k * (left_k + right_k)
  })
  
  ((m^r) / (2^b)) * sum(terms_k)
}

# Helper to format small numbers in scientific LaTeX notation (e.g., 1.78 \times 10^{-15})
fmt_sci_tex <- function(x) {
  if (x == 0) return("$0$")
  expo <- floor(log10(abs(x)))
  mant <- x / (10^expo)
  sprintf("$%.2f \\times 10^{%d}$", mant, expo)
}

# Run simulation for Case III: Asymmetric bimodal (m = 10, sigma = 0.35, a = 2.0, b = 1.8)
m <- 10; s <- 0.35; a <- 2.0; b <- 1.8
x_sim <- rlogEBPL(500000, m, s, a, b)

tex_lines <- capture.output({
  cat("\\begin{table}[htbp]\n\\centering\n")
  cat("\\caption{Numerical convergence of the truncated series representation in Eq.~\\eqref{eq:log_ebpl_moments} ($K = J = 60$) compared with adaptive quadrature and Monte Carlo sample moments ($N = 500{,}000$) for $\\mathrm{Log\\text{-}EBPL}(10, 0.35, 2.0, 1.8)$.}\n")
  cat("\\label{tab:sim_series_check}\n")
  cat("\\resizebox{\\textwidth}{!}{%\n")
  cat("\\begin{tabular}{crrrr}\n\\toprule\n")
  cat("\\textbf{Order ($r$)} & \\textbf{Truncated Series (Eq.~\\ref{eq:log_ebpl_moments})} & \\textbf{Numerical Quadrature} & \\textbf{Absolute Difference} & \\textbf{Simulated ($N = 500{,}000$)} \\\\\n")
  cat("\\midrule\n")
  
  for (r in 1:4) {
    val_series <- elogEBPL_series(r, m, s, a, b, K_max = 60, J_max = 60)
    val_quad   <- elogEBPL(r, m, s, a, b)
    val_emp    <- mean(x_sim^r)
    diff_val   <- abs(val_series - val_quad)
    
    cat(sprintf("$%d$ & $%.6f$ & $%.6f$ & %s & $%.6f$ \\\\\n",
                r, val_series, val_quad, fmt_sci_tex(diff_val), val_emp))
  }
  
  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{table}\n")
})

writeLines(tex_lines, file.path(out_dir, "Table_2.tex"))
message("File saved to file: ", file.path(out_dir, "Table_2.tex"))

