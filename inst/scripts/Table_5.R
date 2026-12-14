library(LogEBPL)
set.seed(123)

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

M_rep <- 1000
sample_sizes <- c(50, 100, 250, 500)

scenarios <- list(
  list(
    name = "Scenario I (Sharp-peak)",
    title = "Scenario I: Sharp-peak regime ($m = 1.0, \\, \\sigma = 0.25, \\, a = 0.75, \\, b = 1.2$)",
    par = c(1.0, 0.25, 0.75, 1.2)
  ),
  list(
    name = "Scenario II (Bimodal)",
    title = "Scenario II: Bimodal regime ($m = 10.0, \\, \\sigma = 0.35, \\, a = 2.0, \\, b = 1.5$)",
    par = c(10.0, 0.35, 2.0, 1.5)
  )
)

tex_lines <- capture.output({
  cat("\\begin{table}[htbp]\n\\centering\n")
  cat("\\caption{Monte Carlo simulation results ($M = 1{,}000$ replications): Bias and Root Mean Squared Error (RMSE) of the MLEs $(\\hat{m}, \\hat{\\sigma}, \\hat{a}, \\hat{b})$ across sample sizes $n \\in \\{50, 100, 250, 500\\}$.}\n")
  cat("\\label{tab:sim_mle}\n")
  cat("\\resizebox{\\textwidth}{!}{%\n")
  cat("\\begin{tabular}{crrrrrrrr}\n\\toprule\n")
  cat("$n$ & \\textbf{Bias($\\hat{m}$)} & \\textbf{RMSE($\\hat{m}$)} & \\textbf{Bias($\\hat{\\sigma}$)} & \\textbf{RMSE($\\hat{\\sigma}$)} & \\textbf{Bias($\\hat{a}$)} & \\textbf{RMSE($\\hat{a}$)} & \\textbf{Bias($\\hat{b}$)} & \\textbf{RMSE($\\hat{b}$)} \\\\\n")
  
  for (sc in scenarios) {
    p_true <- sc$par
    cat("\\midrule\n")
    cat(sprintf("\\multicolumn{9}{c}{\\textit{%s}} \\\\\n", sc$title))
    cat("\\midrule\n")
    
    for (n in sample_sizes) {
      message(sprintf("\n[%s] Running n = %d (M = %d replications)...", sc$name, n, M_rep))
      pb <- txtProgressBar(min = 0, max = M_rep, style = 3, file = stderr())
      
      est_mat <- matrix(NA_real_, nrow = M_rep, ncol = 4)
      for (r in seq_len(M_rep)) {
        x_sim <- rlogEBPL(n, p_true[1], p_true[2], p_true[3], p_true[4])
        est_mat[r, ] <- mle_logEBPL(x_sim, B_boot = 0, seed = NULL)$par
        if (r %% 10 == 0 || r == M_rep) setTxtProgressBar(pb, r)
      }
      close(pb)
      
      bias <- colMeans(est_mat) - p_true
      rmse <- sqrt(colMeans((t(t(est_mat) - p_true))^2))
      
      vals <- c(bias[1], rmse[1], bias[2], rmse[2], bias[3], rmse[3], bias[4], rmse[4])
      fmt_vals <- sapply(vals, function(v) {
        s <- sprintf("%.4f", v)
        if (v < 0) paste0("$-$", sub("-", "", s)) else s
      })
      cat(sprintf("$%d$ & %s \\\\\n", n, paste(fmt_vals, collapse = " & ")))
    }
  }
  
  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{table}\n")
})

out_file <- file.path(out_dir, "Table_5.tex")
writeLines(tex_lines, out_file)
message("\nFile saved to: ", out_file)
