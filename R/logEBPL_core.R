#' PDF of the Log-EBPL Distribution
#'
#' Computes the PDF of the four-parameter Log-Exponentiated Bimodal Power Laplace 
#' (Log-EBPL) distribution on \eqn{(0, \infty)}.
#'
#' @param x Numeric vector of positive quantiles (\eqn{x > 0}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Shape parameter (\eqn{a > 0}). Controls sharp-peak (\eqn{0 < a < 1}),
#'   log-Laplace (\eqn{a = 1}), and bimodal (\eqn{a > 1}) regimes.
#' @param b Lehmann skewness parameter (\eqn{b > 0}).
#' @param log Logical; if \code{TRUE}, probabilities \eqn{p} are given as \eqn{\log(p)}.
#'
#' @return A numeric vector of density values evaluated at \code{x}.
#' @references
#' Sulewski, P., & Stoltmann, D. (2026). The Log-Exponentiated Bimodal Power Laplace
#' Distribution: Properties and Applications to Unimodal and Bimodal Economic Data.
#' @examples
#' x <- seq(0.5, 2.0, length.out = 100)
#' y <- dlogEBPL(x, m = 1.0, sigma = 0.25, a = 0.75, b = 1.2)
#' plot(x, y, type = "l")
#' @export

dlogEBPL <- function(x, m = 1, sigma = 1, a = 1, b = 1, log = FALSE) {
  if (any(m <= 0) || any(sigma <= 0) || any(a <= 0) || any(b <= 0)) {
    warning("Parameters m, sigma, a, and b must be strictly positive.")
    return(rep(NaN, length(x)))
  }
  
  n <- length(x)
  log_pdf <- rep(-Inf, n)
  
  # Handle observations within the positive support (x > 0)
  valid <- !is.na(x) & (x > 0)
  log_pdf[is.na(x)] <- NA
  
  # 1. Left branch: 0 < x < m
  idx_l <- which(valid & (x < m))
  if (length(idx_l) > 0) {
    xl <- x[idx_l]
    u <- log(m / xl) / sigma
    log_pdf[idx_l] <- log(a) + log(b) - log(xl) - log(sigma) - b * log(2) +
      (a - 1) * log(u) - b * (u^a)
  }
  
  # 2. Right branch: x > m
  idx_r <- which(valid & (x > m))
  if (length(idx_r) > 0) {
    xr <- x[idx_r]
    v <- log(xr / m) / sigma
    # Numerically stable evaluation of log(2 - exp(-v^a))
    log_term <- log(2) + log1p(-0.5 * exp(-(v^a)))
    log_pdf[idx_r] <- log(a) + log(b) - log(xr) - log(sigma) - b * log(2) +
      (a - 1) * log(v) - (v^a) + (b - 1) * log_term
  }
  
  # 3. Boundary point x == m (consistent with Remark 1)
  idx_m <- which(valid & (x == m))
  if (length(idx_m) > 0) {
    if (a > 1) {
      log_pdf[idx_m] <- -Inf
    } else if (a == 1) {
      log_pdf[idx_m] <- log(b) - b * log(2) - log(sigma) - log(m)
    } else {
      log_pdf[idx_m] <- Inf
    }
  }
  
  if (log) return(log_pdf) else return(exp(log_pdf))
}

#' CDF of the Log-EBPL Distribution
#'
#' Computes the elementary closed-form CDF of the
#' four-parameter Log-Exponentiated Bimodal Power Laplace (Log-EBPL) distribution.
#'
#' @param q Numeric vector of positive quantiles (\eqn{q > 0}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Shape parameter (\eqn{a > 0}).
#' @param b Lehmann skewness parameter (\eqn{b > 0}).
#' @param lower.tail Logical; if \code{TRUE} (default), probabilities are \eqn{P(X \le q)},
#'   otherwise \eqn{P(X > q)}.
#' @param log.p Logical; if \code{TRUE}, probabilities \eqn{p} are given as \eqn{\log(p)}.
#'
#' @return A numeric vector of cumulative probabilities evaluated at \code{q}.
#' @examples
#' plogEBPL(c(0.8, 1.0, 1.2), m = 1.0, sigma = 0.25, a = 1.5, b = 1.0)
#' @export

plogEBPL <- function(q, m = 1, sigma = 1, a = 1, b = 1, lower.tail = TRUE, log.p = FALSE) {
  if (any(m <= 0) || any(sigma <= 0) || any(a <= 0) || any(b <= 0)) {
    warning("Parameters m, sigma, a, and b must be strictly positive.")
    return(rep(NaN, length(q)))
  }
  
  n <- length(q)
  log_cdf <- rep(-Inf, n)
  log_cdf[is.na(q)] <- NA
  
  valid <- !is.na(q) & (q > 0)
  
  # 1. Left branch and boundary point: 0 < q <= m
  idx_l <- which(valid & (q <= m))
  if (length(idx_l) > 0) {
    u <- log(m / q[idx_l]) / sigma
    log_cdf[idx_l] <- -b * log(2) - b * (u^a)
  }
  
  # 2. Right branch: q > m
  idx_r <- which(valid & (q > m))
  if (length(idx_r) > 0) {
    v <- log(q[idx_r] / m) / sigma
    # log(F(q)) = b * log(1 - 0.5 * exp(-v^a))
    log_cdf[idx_r] <- b * log1p(-0.5 * exp(-(v^a)))
  }
  
  if (lower.tail) {
    if (log.p) return(log_cdf) else return(exp(log_cdf))
  } else {
    # High-precision survival function 1 - F(q)
    surv <- -expm1(log_cdf)
    if (log.p) return(log(surv)) else return(surv)
  }
}

#' Quantile Function of the Log-EBPL Distribution
#'
#' Evaluates the exact closed-form quantile function (inverse CDF) of the
#' four-parameter Log-Exponentiated Bimodal Power Laplace (Log-EBPL) distribution.
#'
#' @param p Numeric vector of probabilities (\eqn{0 < p < 1}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Shape parameter (\eqn{a > 0}).
#' @param b Lehmann skewness parameter (\eqn{b > 0}).
#' @param lower.tail Logical; if \code{TRUE} (default), probabilities are \eqn{P(X \le q)},
#'   otherwise \eqn{P(X > q)}.
#' @param log.p Logical; if \code{TRUE}, probabilities \eqn{p} are given as \eqn{\log(p)}.
#'
#' @return A numeric vector of quantiles corresponding to probability levels \code{p}.
#' @examples
#' qlogEBPL(c(0.05, 0.25, 0.50, 0.75, 0.95), m = 10, sigma = 0.35, a = 2.0, b = 1.8)
#' @export

qlogEBPL <- function(p, m = 1, sigma = 1, a = 1, b = 1, lower.tail = TRUE, log.p = FALSE) {
  if (any(m <= 0) || any(sigma <= 0) || any(a <= 0) || any(b <= 0)) {
    warning("Parameters m, sigma, a, and b must be strictly positive.")
    return(rep(NaN, length(p)))
  }
  
  u <- if (log.p) exp(p) else p
  if (!lower.tail) u <- 1 - u
  
  n <- length(u)
  res <- rep(NaN, n)
  res[is.na(u)] <- NA
  res[!is.na(u) & u == 0] <- 0
  res[!is.na(u) & u == 1] <- Inf
  
  valid <- !is.na(u) & (u > 0) & (u < 1)
  thresh <- 2^(-b)
  
  # 1. Lower branch: 0 < u <= 2^(-b)
  idx_l <- which(valid & (u <= thresh))
  if (length(idx_l) > 0) {
    v_l <- u[idx_l]^(1 / b)
    res[idx_l] <- m * exp(-sigma * ((-log(2 * v_l))^(1 / a)))
  }
  
  # 2. Upper branch: 2^(-b) < u < 1
  idx_r <- which(valid & (u > thresh))
  if (length(idx_r) > 0) {
    v_r <- u[idx_r]^(1 / b)
    res[idx_r] <- m * exp(sigma * ((-log(2 * (1 - v_r)))^(1 / a)))
  }
  
  return(res)
}

#' Random Variable Generation for the Log-EBPL Distribution
#'
#' Generates independent random samples from the four-parameter Log-Exponentiated
#' Bimodal Power Laplace (Log-EBPL) distribution via exact inverse-transform sampling.
#'
#' @param n Integer number of observations to generate (\eqn{n \ge 1}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Shape parameter (\eqn{a > 0}).
#' @param b Lehmann skewness parameter (\eqn{b > 0}).
#'
#' @return A numeric vector of length \code{n} containing simulated positive variates.
#' @examples
#' set.seed(42)
#' x <- rlogEBPL(500, m = 10, sigma = 0.35, a = 2.0, b = 1.5)
#' hist(x, breaks = 20, probability = TRUE)
#' @export

rlogEBPL <- function(n, m = 1, sigma = 1, a = 1, b = 1) {
  if (length(n) > 1) n <- length(n)
  qlogEBPL(runif(n), m = m, sigma = sigma, a = a, b = b)
}

#' Modes and Anti-Mode of the Log-EBPL Distribution (Theorem 3)
#'
#' Computes the interior mode(s) and the anti-modal valley of the Log-EBPL distribution.
#'
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Shape parameter (\eqn{a > 0}).
#' @param b Lehmann skewness parameter (\eqn{b > 0}).
#' @return A list indicating the morphological regime and mode locations.
#' @importFrom stats uniroot
#' @examples
#' # Bimodal regime (a > 1): two interior modes separated by anti-mode at m = 10
#' mlogEBPL(m = 10, sigma = 0.35, a = 2.0, b = 1.5)
#'
#' # Unimodal sharp-peak regime (0 < a < 1): single mode at m = 1
#' mlogEBPL(m = 1.0, sigma = 0.25, a = 0.75, b = 1.2)
#' @export

mlogEBPL <- function(m = 1, sigma = 1, a = 1, b = 1) {
  if (a <= 1) {
    return(list(regime = "Unimodal", mode = m, anti_mode = NA))
  }
  
  # Lower mode x_mod1 in (0, m)
  f_u1 <- function(u) a * b * (u^a) + sigma * u - (a - 1)
  u1 <- uniroot(f_u1, lower = 0, upper = (a - 1) / sigma + 1)$root
  x_mod1 <- m * exp(-sigma * u1)
  
  # Upper mode x_mod2 in (m, Inf)
  f_v2 <- function(v) a * (v^a) * (1 - (b - 1) / (2 * exp(v^a) - 1)) + sigma * v - (a - 1)
  v2 <- uniroot(f_v2, lower = 1e-8, upper = 50)$root
  x_mod2 <- m * exp(sigma * v2)
  
  list(regime = "Bimodal", lower_mode = x_mod1, anti_mode = m, upper_mode = x_mod2)
}
#' Ordinary Moments of the Log-EBPL Distribution (Theorem 4)
#'
#' Computes the \eqn{r}-th ordinary moment \eqn{E[X^r]} using exact existence criteria,
#' closed-form incomplete beta expressions for \eqn{a = 1}, and quadrature for \eqn{a > 1}.
#'
#' @param r Integer moment order (\eqn{r \in \mathbb{Z} \setminus \{0\}}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Shape parameter (\eqn{a > 0}).
#' @param b Lehmann skewness parameter (\eqn{b > 0}).
#' @return Numeric value of the \eqn{r}-th ordinary moment (or \code{Inf} if it diverges).
#' @importFrom stats pbeta integrate
#' @examples
#' # 1. Exponential subcase (a = 1): closed-form incomplete beta evaluation
#' elogEBPL(r = 1, m = 10, sigma = 0.12, a = 1.0, b = 1.8)
#'
#' # 2. Bimodal regime (a > 1): finite moments of all integer orders
#' elogEBPL(r = 2, m = 10, sigma = 0.35, a = 2.0, b = 1.8)
#'
#' # 3. Sharp-peak regime (0 < a < 1): all non-zero integer moments diverge
#' elogEBPL(r = 1, m = 1.0, sigma = 0.25, a = 0.75, b = 1.2)
#' @export

elogEBPL <- function(r = 1, m = 1, sigma = 1, a = 1, b = 1) {
  if (any(m <= 0) || any(sigma <= 0) || any(a <= 0) || any(b <= 0)) {
    warning("Parameters m, sigma, a, and b must be strictly positive.")
    return(NaN)
  }
  if (r == 0) return(1)
  
  # 1. Exact existence conditions from Theorem 4
  if (a < 1) return(Inf)
  if (a == 1 && (r <= -b / sigma || r >= 1 / sigma)) return(Inf)
  
  # 2. Closed-form analytical formula for the exponential sub-case a == 1 (Eq. 14)
  if (a == 1) {
    alpha_b <- 1 - r * sigma
    # Incomplete beta B_{1/2}(alpha, b) = pbeta(0.5, alpha, b) * beta(alpha, b)
    inc_beta <- pbeta(0.5, shape1 = alpha_b, shape2 = b) * beta(alpha_b, b)
    term1 <- 1 / ((2^b) * (b + r * sigma))
    term2 <- (2^(-r * sigma)) * inc_beta
    return((m^r) * b * (term1 + term2))
  }
  
  # 3. High-precision numerical integration for the general bimodal regime (a > 1)
  int_l <- integrate(function(x) (x^r) * dlogEBPL(x, m, sigma, a, b),
                     lower = 0, upper = m, rel.tol = 1e-10)$value
  int_r <- integrate(function(x) (x^r) * dlogEBPL(x, m, sigma, a, b),
                     lower = m, upper = Inf, rel.tol = 1e-10)$value
  int_l + int_r
}

#' Summary Characteristics of the Log-EBPL Distribution (Theorem 5)
#'
#' Computes the population mean, variance, skewness, and kurtosis of the Log-EBPL distribution.
#'
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Shape parameter (\eqn{a > 0}).
#' @param b Lehmann skewness parameter (\eqn{b > 0}).
#' @return A list with components \code{mean}, \code{variance}, \code{skewness}, and \code{kurtosis}.
#' @examples
#' # 1. Symmetric log-Laplace subcase (a = 1, b = 1): exact rational formulas
#' slogEBPL(m = 10, sigma = 0.12, a = 1.0, b = 1.0)
#'
#' # 2. Asymmetric exponential subcase (a = 1, b = 1.8): incomplete beta formulas
#' slogEBPL(m = 10, sigma = 0.12, a = 1.0, b = 1.8)
#'
#' # 3. Asymmetric bimodal regime (a = 2.0, b = 1.8)
#' slogEBPL(m = 10, sigma = 0.35, a = 2.0, b = 1.8)
#' @export

slogEBPL <- function(m = 1, sigma = 1, a = 1, b = 1) {
  # Exact rational evaluation for the symmetric log-Laplace subcase (a = 1, b = 1)
  if (a == 1 && b == 1) {
    if (sigma >= 0.25) warning("Kurtosis diverges for a = 1, b = 1 when sigma >= 1/4.")
    s2 <- sigma^2
    m1 <- if (sigma < 1)    m / (1 - s2) else Inf
    m2 <- if (sigma < 0.5)  (m^2) / (1 - 4 * s2) else Inf
    m3 <- if (sigma < 1/3)  (m^3) / (1 - 9 * s2) else Inf
    m4 <- if (sigma < 0.25) (m^4) / (1 - 16 * s2) else Inf
    
    varx <- if (is.finite(m2)) (m^2 * s2 * (2 + s2)) / ((1 - s2)^2 * (1 - 4 * s2)) else Inf
    skew <- if (is.finite(m3)) (m3 - 3 * m1 * m2 + 2 * m1^3) / (varx^1.5) else NA
    kurt <- if (is.finite(m4)) (m4 - 4 * m1 * m3 + 6 * (m1^2) * m2 - 3 * m1^4) / (varx^2) else NA
    return(list(mean = m1, variance = varx, skewness = skew, kurtosis = kurt))
  }
  
  # General evaluation using the first four ordinary moments (analytical Beta for a = 1, quadrature for a > 1)
  m1 <- elogEBPL(1, m, sigma, a, b)
  m2 <- elogEBPL(2, m, sigma, a, b)
  m3 <- elogEBPL(3, m, sigma, a, b)
  m4 <- elogEBPL(4, m, sigma, a, b)
  
  var_x  <- if (is.finite(m2)) m2 - m1^2 else Inf
  skew_x <- if (is.finite(m3)) (m3 - 3 * m1 * m2 + 2 * m1^3) / (var_x^1.5) else NA
  kurt_x <- if (is.finite(m4)) (m4 - 4 * m1 * m3 + 6 * (m1^2) * m2 - 3 * m1^4) / (var_x^2) else NA
  
  list(mean = m1, variance = var_x, skewness = skew_x, kurtosis = kurt_x)
}


#' PDF of the Ratio of Two Independent Log-EBPL Variables (Theorem 6)
#'
#' Evaluates the PDF of \eqn{I = X_2 / X_1} for independent
#' \eqn{X_1 \sim \mathrm{Log\text{-}EBPL}(m_1, \sigma_1, a_1, b_1)} and
#' \eqn{X_2 \sim \mathrm{Log\text{-}EBPL}(m_2, \sigma_2, a_2, b_2)}.
#'
#' @param z Numeric vector of positive ratio values (\eqn{z > 0}).
#' @param m1,sigma1,a1,b1 Parameters of the denominator variable \eqn{X_1}.
#' @param m2,sigma2,a2,b2 Parameters of the numerator variable \eqn{X_2}.
#' @return Numeric vector of PDF values for the ratio \eqn{I}.
#' @examples
#' # 1. Equal-scale symmetric log-Laplace subcase (closed-form elementary density)
#' z_grid <- seq(0.7, 1.8, length.out = 50)
#' f_ratio <- dratio_logEBPL(z_grid, m1 = 10, sigma1 = 0.10, a1 = 1, b1 = 1,
#'                                   m2 = 12, sigma2 = 0.10, a2 = 1, b2 = 1)
#'
#' # 2. General bimodal price regimes (numerical convolution)
#' dratio_logEBPL(c(0.9, 1.05, 1.3), m1 = 10, sigma1 = 0.25, a1 = 2.0, b1 = 1.5,
#'                                   m2 = 11, sigma2 = 0.28, a2 = 2.2, b2 = 0.9)
#' @export

dratio_logEBPL <- function(z, m1, sigma1, a1, b1, m2, sigma2, a2, b2) {
  # Closed-form elementary formula for the symmetric exponential subcase (a=b=1, sigma1=sigma2)
  if (a1 == 1 && b1 == 1 && a2 == 1 && b2 == 1 && abs(sigma1 - sigma2) < 1e-12) {
    m_star <- m2 / m1
    res <- numeric(length(z))
    pos <- which(!is.na(z) & z > 0)
    if (length(pos) > 0) {
      u <- abs(log(z[pos] / m_star)) / sigma1
      res[pos] <- (1 / (4 * sigma1 * z[pos])) * (1 + u) * exp(-u)
    }
    res[is.na(z)] <- NA
    return(res)
  }
  
  # General one-dimensional convolution integral (Theorem 6, Part 1)
  sapply(z, function(zi) {
    if (is.na(zi)) return(NA_real_)
    if (zi <= 0) return(0)
    integrate(function(x) x * dlogEBPL(zi * x, m2, sigma2, a2, b2) * dlogEBPL(x, m1, sigma1, a1, b1),
              lower = 0, upper = Inf, rel.tol = 1e-8)$value
  })
}

#' CDF of the Ratio of Two Independent Log-EBPL Variables (Theorem 6)
#'
#' Evaluates the cumulative distribution function of \eqn{I = X_2 / X_1}.
#'
#' @param z Numeric vector of positive ratio values (\eqn{z > 0}).
#' @param m1,sigma1,a1,b1 Parameters of the denominator variable \eqn{X_1}.
#' @param m2,sigma2,a2,b2 Parameters of the numerator variable \eqn{X_2}.
#' @return Numeric vector of CDF values for the ratio \eqn{I}.
#' @examples
#' pratio_logEBPL(c(0.8, 1.0, 1.2, 1.5), m1 = 10, sigma1 = 0.10, a1 = 1, b1 = 1,
#'                                       m2 = 12, sigma2 = 0.10, a2 = 1, b2 = 1)
#' @export

pratio_logEBPL <- function(z, m1, sigma1, a1, b1, m2, sigma2, a2, b2) {
  sapply(z, function(zi) {
    if (is.na(zi)) return(NA_real_)
    if (zi <= 0) return(0)
    integrate(function(x) plogEBPL(zi * x, m2, sigma2, a2, b2) * dlogEBPL(x, m1, sigma1, a1, b1),
              lower = 0, upper = Inf, rel.tol = 1e-8)$value
  })
}

#' Summary Characteristics of the Ratio I = X2 / X1 (Theorem 7)
#'
#' Computes the mean, variance, skewness, and kurtosis of the ratio \eqn{I = X_2 / X_1}
#' of two independent Log-EBPL variables.
#'
#' @param m1,sigma1,a1,b1 Parameters of the denominator variable \eqn{X_1}.
#' @param m2,sigma2,a2,b2 Parameters of the numerator variable \eqn{X_2}.
#' @return A list with components \code{mean}, \code{variance}, \code{skewness}, and \code{kurtosis}.
#' @examples
#' # 1. Equal-scale log-Laplace ratio (exact rational formulas)
#' sratio_logEBPL(m1 = 10, sigma1 = 0.10, a1 = 1, b1 = 1,
#'                m2 = 12, sigma2 = 0.10, a2 = 1, b2 = 1)
#'
#' # 2. Bimodal price regimes ratio
#' sratio_logEBPL(m1 = 10, sigma1 = 0.25, a1 = 2.0, b1 = 1.5,
#'                m2 = 11, sigma2 = 0.28, a2 = 2.2, b2 = 0.9)
#' @export

sratio_logEBPL <- function(m1, sigma1, a1, b1, m2, sigma2, a2, b2) {
  # Exact rational formulas for the symmetric exponential subcase (a1=a2=b1=b2=1)
  if (a1 == 1 && b1 == 1 && a2 == 1 && b2 == 1) {
    if (max(sigma1, sigma2) >= 0.25) {
      warning("Kurtosis of the ratio diverges when max(sigma1, sigma2) >= 1/4.")
    }
    m_star <- m2 / m1
    s1_2 <- sigma1^2
    s2_2 <- sigma2^2
    
    mr <- sapply(1:4, function(r) {
      if (r * sigma1 >= 1 || r * sigma2 >= 1) return(Inf)
      (m_star^r) / ((1 - (r^2) * s1_2) * (1 - (r^2) * s2_2))
    })
    
    var_i <- if (is.finite(mr[2])) mr[2] - mr[1]^2 else Inf
    skew_i <- if (is.finite(mr[3])) (mr[3] - 3 * mr[1] * mr[2] + 2 * mr[1]^3) / (var_i^1.5) else NA
    kurt_i <- if (is.finite(mr[4])) (mr[4] - 4 * mr[1] * mr[3] + 6 * (mr[1]^2) * mr[2] - 3 * mr[1]^4) / (var_i^2) else NA
    
    return(list(mean = mr[1], variance = var_i, skewness = skew_i, kurtosis = kurt_i))
  }
  
  # General factorization E[I^r] = E[X2^r] * E[X1^(-r)] (Theorem 6, Part 3)
  mr <- sapply(1:4, function(r) {
    elogEBPL(r, m2, sigma2, a2, b2) * elogEBPL(-r, m1, sigma1, a1, b1)
  })
  
  var_i  <- if (is.finite(mr[2])) mr[2] - mr[1]^2 else Inf
  skew_i <- if (is.finite(mr[3])) (mr[3] - 3 * mr[1] * mr[2] + 2 * mr[1]^3) / (var_i^1.5) else NA
  kurt_i <- if (is.finite(mr[4])) (mr[4] - 4 * mr[1] * mr[3] + 6 * (mr[1]^2) * mr[2] - 3 * mr[1]^4) / (var_i^2) else NA
  
  list(mean = mr[1], variance = var_i, skewness = skew_i, kurtosis = kurt_i)
}

#' Goodness-of-Fit EDF Statistics for the Log-EBPL Distribution
#'
#' Computes the Kolmogorov-Smirnov (KS), Anderson-Darling (AD), and Cramer-von Mises (CVM)
#' empirical distribution function test statistics.
#'
#' @param x Numeric vector of positive sample observations.
#' @param m,sigma,a,b Parameters of the fitted Log-EBPL distribution.
#' @return Named numeric vector with elements \code{KS}, \code{AD}, and \code{CVM}.
#' @examples
#' set.seed(42)
#' x <- rlogEBPL(100, m = 1.0, sigma = 0.25, a = 0.75, b = 1.2)
#' calc_gof_EBPL(x, m = 1.0, sigma = 0.25, a = 0.75, b = 1.2)
#' @export

calc_gof_EBPL <- function(x, m, sigma, a, b) {
  u <- sort(plogEBPL(x, m = m, sigma = sigma, a = a, b = b))
  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  n <- length(u)
  i <- seq_len(n)
  
  ks  <- max(pmax(i / n - u, u - (i - 1) / n))
  ad  <- -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u))))
  cvm <- 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2)
  
  c(KS = ks, AD = ad, CVM = cvm)
}

#' Profile Multi-Start Maximum Likelihood Estimation for Log-EBPL
#'
#' Estimates the parameters \eqn{(m, \sigma, a, b)} of the Log-EBPL distribution by
#' maximum likelihood using a multi-start profile optimization scheme (Nelder-Mead
#' followed by box-constrained L-BFGS-B) and computes information criteria (AIC, BIC, HQIC)
#' alongside parametric bootstrap goodness-of-fit tests (K-S, AD, CVM).
#'
#' @param x Numeric vector of positive sample observations (\eqn{x_i > 0}).
#' @param B_boot Integer number of parametric bootstrap replications for computing
#'   goodness-of-fit \eqn{p}-values (default \code{2000}; set \code{0} to skip bootstrap).
#' @param seed Optional integer random seed for reproducible bootstrap sampling.
#'
#' @return A list containing:
#' \describe{
#'   \item{par}{Named numeric vector of MLE estimates \code{(m, sigma, a, b)}.}
#'   \item{loglik}{Maximized log-likelihood value.}
#'   \item{AIC}{Akaike Information Criterion.}
#'   \item{BIC}{Bayesian Information Criterion.}
#'   \item{HQIC}{Hannan-Quinn Information Criterion.}
#'   \item{GOF}{Named vector of empirical distribution function test statistics (\code{KS}, \code{AD}, \code{CVM}).}
#'   \item{p_values}{Named vector of bootstrap \eqn{p}-values (\code{p_KS}, \code{p_AD}, \code{p_CVM}).}
#' }
#' @importFrom stats optim median quantile runif sd
#' @examples
#' set.seed(42)
#' x <- rlogEBPL(100, m = 1.0, sigma = 0.25, a = 0.75, b = 1.2)
#' fit <- mle_logEBPL(x, B_boot = 200)
#' print(fit$par)
#' @export

mle_logEBPL <- function(x, B_boot = 2000, seed = 42) {
  if (!is.null(seed)) set.seed(seed)
  x <- x[is.finite(x) & x > 0]
  n <- length(x)
  
  med  <- median(x)
  sd_l <- sd(log(x))
  if (!is.finite(sd_l) || sd_l <= 0) sd_l <- 0.5
  
  # Box constraints for (m, sigma, a, b)
  low <- c(min(x) * 0.7, 1e-3, 0.2, 0.1)
  upp <- c(max(x) * 1.3, 10.0, 6.0, 10.0)
  
  # Negative log-likelihood objective
  nll <- function(par) {
    if (any(par <= low) || any(par >= upp)) return(1e12)
    # Exclude exact equality x == m when a != 1 to avoid infinite/zero density artifacts
    if (par[3] != 1 && any(abs(x - par[1]) < 1e-4)) return(1e12)
    val <- -sum(dlogEBPL(x, m = par[1], sigma = par[2], a = par[3], b = par[4], log = TRUE))
    if (is.finite(val)) val else 1e12
  }
  
  # Multi-start initialization covering sharp-peak (a < 1) and bimodal (a > 1) regimes
  mq <- as.numeric(quantile(x, probs = c(0.35, 0.50, 0.65)))
  starts <- list(
    c(med,   sd_l,       1.0, 1.0),
    c(med,   sd_l * 0.8, 0.7, 1.0),
    c(mq[1], sd_l * 0.7, 1.6, 1.5),
    c(mq[2], sd_l * 0.7, 1.8, 1.0),
    c(mq[3], sd_l * 0.7, 1.6, 0.6)
  )
  
  best <- list(value = Inf, par = c(med, sd_l, 1.0, 1.0))
  for (st in starts) {
    st_in <- pmin(pmax(st, low + 1e-5), upp - 1e-5)
    
    # Stage 1: Derivative-free Nelder-Mead exploration
    r_nm <- tryCatch(
      optim(st_in, nll, method = "Nelder-Mead", control = list(maxit = 4000)),
      error = function(e) NULL
    )
    cand <- if (!is.null(r_nm) && is.finite(r_nm$value)) r_nm$par else st_in
    cand <- pmin(pmax(cand, low + 1e-5), upp - 1e-5)
    
    # Stage 2: Box-constrained L-BFGS-B refinement
    r_bf <- tryCatch(
      optim(cand, nll, method = "L-BFGS-B", lower = low, upper = upp, control = list(maxit = 4000)),
      error = function(e) NULL
    )
    if (!is.null(r_bf) && is.finite(r_bf$value) && r_bf$value < best$value) {
      best <- r_bf
    }
  }
  
  par_hat <- unname(best$par)
  names(par_hat) <- c("m", "sigma", "a", "b")
  ll_hat <- -best$value
  
  # Information criteria (k = 4)
  aic  <- 8 - 2 * ll_hat
  bic  <- 4 * log(n) - 2 * ll_hat
  hqic <- 8 * log(log(n)) - 2 * ll_hat
  
  # Observed EDF goodness-of-fit statistics
  gof_obs <- calc_gof_EBPL(x, par_hat[1], par_hat[2], par_hat[3], par_hat[4])
  
  # Parametric bootstrap p-values via exact quantile function qlogEBPL
  if (B_boot > 0) {
    boot_mat <- replicate(B_boot, {
      xb <- qlogEBPL(runif(n), m = par_hat[1], sigma = par_hat[2], a = par_hat[3], b = par_hat[4])
      calc_gof_EBPL(xb, par_hat[1], par_hat[2], par_hat[3], par_hat[4])
    })
    p_vals <- c(
      p_KS  = mean(boot_mat["KS", ]  >= gof_obs["KS"]),
      p_AD  = mean(boot_mat["AD", ]  >= gof_obs["AD"]),
      p_CVM = mean(boot_mat["CVM", ] >= gof_obs["CVM"])
    )
  } else {
    p_vals <- c(p_KS = NA_real_, p_AD = NA_real_, p_CVM = NA_real_)
  }
  
  list(
    par = par_hat,
    logLik = ll_hat,
    AIC = aic,
    BIC = bic,
    HQIC = hqic,
    GOF = gof_obs,
    p_values = p_vals
  )
}

