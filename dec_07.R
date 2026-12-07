############################################################
# COMPARISON WITH Roosa et al. (2020)
# "Real-time forecasts of the COVID-19 epidemic in China from
#  February 5th to February 24th, 2020",
#  Infectious Disease Modelling 5, 256-263.
#
# WHAT ROOSA ET AL. DO
#   * They fit phenomenological growth models to the CUMULATIVE
#     number of confirmed cases by nonlinear least squares, with the
#     initial condition fixed at the first data point:
#       GLM       C'(t) = r C^p (1 - C/K)
#       Richards  C'(t) = r C (1 - (C/K)^a)
#     (the sub-epidemic wave model is not reproduced here)
#   * Calibration windows: 22 Jan - 5 Feb (15 observations) up to
#     22 Jan - 9 Feb (19 observations).
#   * Uncertainty: parametric bootstrap, Poisson errors, M = 200.
#   * They forecast cumulative counts, NOT the peak date. The peak of
#     the daily counts is the inflection point of the cumulative
#     curve, i.e. the time at which C'(t) is maximal. This script
#     derives it from each fitted model (closed form for Richards,
#     one-dimensional integral for the GLM).
#
# DIFFERENCES FROM THEIR SET-UP (state them in the paper)
#   * Roosa et al. model Hubei and the other provinces separately;
#     here the models are fitted to the national total (JHU), the same
#     series used in the manuscript.
#   * Our day index: day 1 = 23 January 2020 (first differences of the
#     cumulative counts), t = 0 is 22 January. A peak at continuous
#     time t* corresponds to the daily bin t* + 0.5.
#   * Horizons T = 14,...,18 are exactly their calibration windows
#     (5-9 February). T = 19,...,21 are added: the reporting jump of
#     13 February (day 22) is not yet in the data.
#
# REQUIREMENTS (same folder)
#   - covid_series_daily.csv       (created by compare_with_bar20_v2.R)
#   - china_cumulative.csv         (created here: JHU cumulative counts
#                                   through the COVID19 package, once)
#   - china_path_tau{0.25,0.50,0.75,0.95}.rds   (our sequential paths)
#   - optional: compare_bar20_estimates.csv     (Bar20 comparison)
#   - optional: real_K_output/candidates_all_horizons.csv  (oct19.R)
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(zoo)
})

############################################################
# 0. SETTINGS
############################################################

TAUS     <- c(0.25, 0.50, 0.75, 0.95)
TS       <- 14:21        # horizons analysed (days since 23 January)
ROOSA_T  <- 14:18        # their calibration windows (5-9 February)
L_OBS    <- 22           # day of the maximum daily count (13 Feb: reporting jump)
NSTART   <- 8            # random starts of the least-squares fit
DO_BOOT  <- TRUE         # parametric bootstrap of the peak date
M_BOOT   <- 100          # their value is 200; 100 is faster
K_BAR    <- 5            # window of the Bar20 band (if available)
ALPHA    <- 0.10         # interval score level (descriptive)

SERIES_FILE <- "covid_series_daily.csv"
CUM_FILE    <- "china_cumulative.csv"

############################################################
# 1. DATA: CUMULATIVE CONFIRMED CASES, CHINA (JHU)
############################################################

get_cumulative <- function() {
  if (file.exists(CUM_FILE))
    return(readr::read_csv(CUM_FILE, col_types = readr::cols(), progress = FALSE))
  if (!requireNamespace("COVID19", quietly = TRUE))
    stop("Package COVID19 is needed once, to download the cumulative counts.")
  d <- COVID19::covid19("China", level = 1, start = "2020-01-22",
                        end = "2020-03-22", verbose = FALSE) %>%
    arrange(date) %>% transmute(date, confirmed)
  readr::write_csv(d, CUM_FILE)
  d
}

cum    <- get_cumulative()
series <- readr::read_csv(SERIES_FILE, col_types = readr::cols(), progress = FALSE)
china  <- series %>% filter(country == "China") %>% arrange(day)

# consistency with the daily series of the manuscript
n_chk <- min(nrow(china), nrow(cum) - 1)
stopifnot(all(diff(cum$confirmed)[1:n_chk] == china$cases[1:n_chk]))

y_all <- cum$confirmed       # y_all[1] is 22 January (t = 0)
cat(sprintf("Cumulative count on 22 January (initial condition): %d\n", y_all[1]))

############################################################
# 2. THE TWO GROWTH MODELS AND THEIR PEAK TIME
############################################################

# Richards: closed-form solution, C(0) = C0
richards_curve <- function(r, a, K, C0, t)
  K * (1 + ((K / C0)^a - 1) * exp(-a * r * t))^(-1 / a)

# Time of maximal incidence C'(t) for the Richards model:
# t* = log(((K/C0)^a - 1) / a) / (a r)
richards_peak <- function(r, a, K, C0) {
  z <- ((K / C0)^a - 1) / a
  if (!is.finite(z) || z <= 0) return(NA_real_)
  log(z) / (a * r)
}

# GLM: no closed form; solved by RK4 on t = 0,...,T with nsub steps per day
glm_curve <- function(r, p, K, C0, T, nsub = 4) {
  dt  <- 1 / nsub
  f   <- function(C) r * C^p * (1 - C / K)
  out <- numeric(T + 1)
  out[1] <- C0
  cur <- C0
  for (i in seq_len(T)) {
    for (j in seq_len(nsub)) {
      k1 <- f(cur)
      k2 <- f(cur + dt / 2 * k1)
      k3 <- f(cur + dt / 2 * k2)
      k4 <- f(cur + dt * k3)
      cur <- cur + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
      if (!is.finite(cur)) return(rep(NA_real_, T + 1))
      cur <- max(cur, 1e-10)
    }
    out[i + 1] <- cur
  }
  out
}

# Time of maximal incidence for the GLM: g(C) = r C^p (1 - C/K) is maximal
# at C* = K p / (1 + p); t* = integral of dC / g(C) from C0 to C*.
glm_peak <- function(r, p, K, C0) {
  Cstar <- K * p / (1 + p)
  if (!is.finite(Cstar) || Cstar <= C0) return(NA_real_)
  v <- try(integrate(function(cc) 1 / (r * cc^p * (1 - cc / K)),
                     C0, Cstar, rel.tol = 1e-8)$value, silent = TRUE)
  if (inherits(v, "try-error")) NA_real_ else v
}

############################################################
# 3. LEAST-SQUARES FIT TO THE CUMULATIVE COUNTS
############################################################

# y: cumulative counts at t = 0,...,T (y[1] fixed as initial condition).
# The data are divided by y[T+1]; this leaves the peak time unchanged.
# Parameters: theta = (log r, shape, log(K/y_T - 1)), shape = logit(p) for
# the GLM and log(a) for the Richards model.
fit_model <- function(y, model, nstart = NSTART, start = NULL, seed = 1) {
  
  set.seed(seed)
  T  <- length(y) - 1
  s  <- y[length(y)]
  ys <- y / s
  C0 <- ys[1]
  
  curve_fun <- function(th) {
    r  <- exp(th[1])
    Ks <- 1 + exp(th[3])
    if (model == "GLM") glm_curve(r, plogis(th[2]), Ks, C0, T)
    else richards_curve(r, exp(th[2]), Ks, C0, 0:T)
  }
  
  sse <- function(th) {
    if (any(abs(th) > 30)) return(1e10)
    cv <- curve_fun(th)
    if (any(!is.finite(cv))) return(1e10)
    sum((cv[-1] - ys[-1])^2)
  }
  
  best <- NULL
  for (i in seq_len(nstart)) {
    th0 <- if (i == 1 && !is.null(start)) start else
      c(log(runif(1, 0.1, 1.5)),
        if (model == "GLM") qlogis(runif(1, 0.5, 0.99)) else log(runif(1, 0.2, 1.5)),
        log(runif(1, 0.1, 3)))
    o <- optim(th0, sse, method = "Nelder-Mead",
               control = list(maxit = 3000, reltol = 1e-12))
    if (is.null(best) || o$value < best$value) best <- o
  }
  
  th <- best$par
  r  <- exp(th[1]); Ks <- 1 + exp(th[3])
  shape <- if (model == "GLM") plogis(th[2]) else exp(th[2])
  tstar <- if (model == "GLM") glm_peak(r, shape, Ks, C0)
           else richards_peak(r, shape, Ks, C0)
  
  list(model = model, theta = th, shape = shape, K = Ks * s,
       mse = best$value * s^2 / T, tstar = tstar,
       est_day = tstar + 0.5,            # daily bin containing the peak
       curve = curve_fun(th))
}

# Parametric bootstrap with Poisson errors on the daily increments
boot_peak <- function(fit, y, M = M_BOOT) {
  T    <- length(y) - 1
  s    <- y[length(y)]
  inc  <- pmax(diff(fit$curve * s), 1e-6)
  out  <- rep(NA_real_, M)
  for (m in seq_len(M)) {
    ystar <- y[1] + c(0, cumsum(rpois(T, inc)))
    f <- try(fit_model(ystar, fit$model, nstart = 1, start = fit$theta,
                       seed = 5000 + m), silent = TRUE)
    if (!inherits(f, "try-error")) out[m] <- f$est_day
  }
  out
}

############################################################
# 4. FIT AT EVERY HORIZON
############################################################

cat("Fitting the growth models at every horizon...\n")
roosa <- bind_rows(lapply(TS, function(Tc) {
  y <- y_all[1:(Tc + 1)]
  bind_rows(lapply(c("GLM", "Richards"), function(mod) {
    f <- fit_model(y, mod, seed = 100 + Tc)
    lo <- up <- NA_real_
    if (DO_BOOT) {
      set.seed(900 + Tc)
      b <- boot_peak(f, y)
      if (sum(is.finite(b)) >= 20)
        { q <- quantile(b, c(0.025, 0.975), na.rm = TRUE); lo <- q[[1]]; up <- q[[2]] }
    }
    data.frame(T = Tc, method = paste0("Roosa ", mod), est = f$est_day,
               lo = lo, up = up, shape = f$shape, K = f$K, mse = f$mse)
  }))
}))
print(as.data.frame(roosa %>% mutate(across(where(is.numeric), ~ round(.x, 2)))),
      row.names = FALSE)
write.csv(roosa, "compare_roosa_fits.csv", row.names = FALSE)

############################################################
# 5. OUR ESTIMATES, BAR20 AND NAIVE BASELINE, TARGETS
############################################################

ours <- bind_rows(lapply(TAUS, function(tt) {
  p <- readRDS(sprintf("china_path_tau%.2f.rds", tt))
  p <- p[order(p$T), ]
  data.frame(T = p$T, method = sprintf("Ours tau=%.2f", tt), est = p$hat.l)
}))
ours <- ours %>% filter(T %in% TS)

yd <- china$cases
naive <- data.frame(T = TS, method = "Naive (argmax so far)",
                    est = sapply(TS, function(Tc) which.max(yd[1:Tc])))

bar <- NULL; bar_band <- NULL; L_ref <- NA_real_
if (file.exists("compare_bar20_estimates.csv")) {
  eb  <- read.csv("compare_bar20_estimates.csv") %>%
    filter(country == "China", method == "Bar20 (SA)") %>% arrange(T)
  bar <- eb %>% filter(T %in% TS) %>% transmute(T, method = "Bar20 (SA)", est)
  L_ref <- eb$est[eb$T == max(eb$T)]               # full-sample Bar20 estimate
  eb <- eb %>% mutate(m = rollapplyr(est, K_BAR, mean, fill = NA),
                      s = rollapplyr(est, K_BAR, sd,   fill = NA))
  bar_band <- eb %>% filter(T %in% TS) %>%
    transmute(T, method = "Bar20 band", lo = m - s, up = m + s)
}

est <- bind_rows(roosa %>% select(T, method, est), ours, naive, bar)

h  <- max(readRDS("china_path_tau0.50.rds")$T)
L7 <- which.max(as.numeric(stats::runmed(yd[1:h], k = 7, endrule = "keep")))
cat(sprintf("\nTargets: L (max count) = %d, L7 (max 7-day median) = %d, full-sample Bar20 = %s\n",
            L_OBS, L7, ifelse(is.na(L_ref), "n/a", sprintf("%.1f", L_ref))))

est <- est %>% mutate(err_L7 = est - L7, err_L = est - L_OBS,
                      err_ref = est - L_ref)
write.csv(est, "compare_roosa_estimates.csv", row.names = FALSE)

############################################################
# 6. POINT-ESTIMATE COMPARISON
############################################################

cat("\n==== Estimated peak day by horizon (day 1 = 23 January) ====\n")
wide <- reshape(as.data.frame(est %>% select(T, method, est)),
                idvar = "method", timevar = "T", direction = "wide")
names(wide) <- sub("^est\\.", "T=", names(wide))
print(wide %>% mutate(across(where(is.numeric), ~ round(.x, 1))), row.names = FALSE)

summarise_err <- function(d, label)
  d %>% group_by(method) %>%
    summarise(n = n(),
              MAE_L7 = mean(abs(err_L7)), bias_L7 = mean(err_L7),
              MAE_ref = mean(abs(err_ref)), bias_ref = mean(err_ref),
              .groups = "drop") %>% mutate(horizons = label)

errs <- bind_rows(summarise_err(est %>% filter(T %in% ROOSA_T), "T = 14-18 (their windows)"),
                  summarise_err(est, "T = 14-21"))
cat("\n==== Absolute errors against L7 and against the full-sample estimate ====\n")
print(as.data.frame(errs %>% mutate(across(where(is.numeric), ~ round(.x, 2)))),
      row.names = FALSE)
write.csv(errs, "compare_roosa_errors.csv", row.names = FALSE)

############################################################
# 7. INTERVALS (DESCRIPTIVE)
############################################################

iscore <- function(lo, up, y, alpha = ALPHA)
  (up - lo) + (2 / alpha) * pmax(lo - y, 0) + (2 / alpha) * pmax(y - up, 0)

ints <- roosa %>% filter(is.finite(lo)) %>% select(T, method, lo, up)
ints <- ints %>% mutate(method = paste0(method, " 95% bootstrap"))
if (!is.null(bar_band)) ints <- bind_rows(ints, bar_band %>% filter(is.finite(lo)))

CAND_FILE <- file.path("real_K_output", "candidates_all_horizons.csv")
if (file.exists(CAND_FILE)) {
  w <- read.csv(CAND_FILE) %>%
    filter(country == "China", abs(tau - 0.5) < 1e-8, admissible, T_current %in% TS) %>%
    group_by(T_current) %>% slice_min(k, n = 1, with_ties = FALSE) %>% ungroup() %>%
    transmute(T = T_current, method = "Ours window (tau=0.5)", lo = T_entry, up = T_exit)
  ints <- bind_rows(ints, w)
} else message(CAND_FILE, " not found (run oct19.R): our windows are skipped.")

if (nrow(ints) > 0) {
  ints <- ints %>% mutate(width = up - lo,
                          cov_L7 = lo <= L7 & L7 <= up,
                          is_L7  = iscore(lo, up, L7))
  if (!is.na(L_ref))
    ints <- ints %>% mutate(cov_ref = lo <= L_ref & L_ref <= up,
                            is_ref  = iscore(lo, up, L_ref))
  int_sum <- ints %>% group_by(method) %>%
    summarise(n = n(), mean_width = mean(width), across(starts_with("cov_"), mean),
              across(starts_with("is_"), mean), .groups = "drop")
  cat("\n==== Intervals, all available horizons T in 14-21 (descriptive) ====\n")
  print(as.data.frame(int_sum %>% mutate(across(where(is.numeric), ~ round(.x, 2)))),
        row.names = FALSE)
  write.csv(int_sum, "compare_roosa_intervals.csv", row.names = FALSE)
}

############################################################
# 8. FIGURE
############################################################

cols <- c("Roosa GLM" = "darkorange3", "Roosa Richards" = "purple",
          "Bar20 (SA)" = "red3", "Ours tau=0.50" = "black",
          "Naive (argmax so far)" = "darkgreen")
pdf("fig_compare_roosa.pdf", width = 7, height = 5.5)
par(mar = c(4, 4.5, 3, 1))
plot(NA, xlim = range(TS), ylim = c(8, max(40, L_OBS + 5)),
     xlab = "T (days since 23 January)", ylab = "estimated peak day",
     main = "China: peak day, growth models vs our estimator")
abline(h = L7, lty = 3, col = "blue", lwd = 1.5)
if (!is.na(L_ref)) abline(h = L_ref, lty = 2, col = "grey40")
abline(v = max(ROOSA_T) + 0.5, lty = 3, col = "grey70")
for (m in names(cols)) {
  d <- est %>% filter(method == m) %>% arrange(T)
  if (nrow(d) == 0) next
  lines(d$T, d$est, col = cols[[m]], lwd = 2, type = "b", pch = 16, cex = 0.6)
}
for (m in c("Roosa GLM", "Roosa Richards")) {
  d <- roosa %>% filter(method == m, is.finite(lo))
  if (nrow(d) > 0) segments(d$T, d$lo, d$T, d$up, col = cols[[m]], lwd = 1)
}
legend("topright", bty = "n", cex = 0.7,
       legend = c(names(cols), "L7 (max 7-day median)",
                  if (!is.na(L_ref)) "full-sample Bar20 estimate"),
       col = c(cols, "blue", if (!is.na(L_ref)) "grey40"),
       lty = c(rep(1, length(cols)), 3, if (!is.na(L_ref)) 2),
       pch = c(rep(16, length(cols)), NA, if (!is.na(L_ref)) NA))
dev.off()

cat("\nSaved: compare_roosa_fits.csv, compare_roosa_estimates.csv,",
    "compare_roosa_errors.csv, compare_roosa_intervals.csv, fig_compare_roosa.pdf\n")
