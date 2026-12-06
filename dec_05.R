############################################################
# COMPARISON WITH BARMPARIS & TSIRONIS (2020) [Bar20]
#
# Bar20 approximate the daily new cases by a Gaussian
#     NCPD(x) = a * exp(-(x - mu)^2 / (2 sigma^2))
# and minimize the mean absolute error (MAE) over (a, mu, sigma)
# by simulated annealing, using all days up to "today".
# Their peak date is mu. Their uncertainty is the mean and
# standard deviation of the predicted peak date over the last
# 5 daily runs (their Fig. 2).
#
# NOTE: the MAE criterion is the LAD criterion, i.e. our estimator
# at tau = 0.5 (up to the parametrization s = sqrt(2) * sigma).
# Differences between the two therefore come from the OPTIMIZER and
# the CONSTRAINTS (we search l on the integers 1..h and s in a
# bounded interval; Bar20 search mu and sigma freely), not from the loss.
#
# What the script does, for China, France and Germany:
#   0. validates the re-implementation of Bar20 against their published
#      results (China fit without the 13 Feb spike, France and Germany on
#      4 April 2020);
#   1. builds the daily series (same sources and preprocessing as the
#      paper) and saves them to covid_series_daily.csv;
#   2. fits the Bar20 model at every horizon T (same grids as the paper);
#   3. reads our sequential estimates l_hat(T) (cached paths, 4 tau);
#   4. compares POINT estimates of the peak day against two targets
#        L  : day of the maximum daily count (manuscript definition),
#        L7 : day of the maximum 7-day RUNNING MEDIAN (robust to isolated
#             reporting spikes such as 13 Feb 2020 in China; a moving MEAN
#             is not robust, one spike of 15,000 moves a 7-day mean by ~1,700);
#   5. compares INTERVALS: Bar20 band (mean +/- sd over the last 5
#      runs) versus our operational window [T_entry, T_exit] of the
#      selected candidate k_hat(T) = min K(T) (read from
#      real_K_output/candidates_all_horizons.csv, produced by oct19.R),
#      with the interval score (Gneiting & Raftery, 2007).
#
# Requires (working directory = repository root):
#   - packages: dplyr, readr, zoo (and COVID19 for the first run)
#   - 6YbQxT6Z                         (ECDC file used for France, Germany)
#   - {china,france,germany}_path_tau{0.25,0.50,0.75,0.95}.rds
#   - optional: real_K_output/candidates_all_horizons.csv  (oct19.R)
#
# Outputs:
#   covid_series_daily.csv, compare_bar20_estimates.csv,
#   compare_bar20_errors.csv, compare_bar20_intervals.csv,
#   fig_compare_bar20.pdf
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(zoo)
})


############################################################
# 0. SETTINGS
############################################################

countries <- c("China", "France", "Germany")
taus      <- c(0.25, 0.50, 0.75, 0.95)

# Observed peak days used in the manuscript (day of the maximum count)
L_obs <- c(China = 22, France = 78, Germany = 61)

# Bar20 fitting effort (multi-start simulated annealing + local polish)
N_STARTS   <- 15
SANN_MAXIT <- 4000

# Interval score level (descriptive; neither interval claims 1 - ALPHA)
ALPHA <- 0.10

# Window for the Bar20 band: mean and sd of the last K_BAR runs
K_BAR <- 5

SERIES_FILE <- "covid_series_daily.csv"
ECDC_FILE   <- "6YbQxT6Z"


############################################################
# 1. DATA (same sources and preprocessing as the paper)
############################################################

build_series <- function() {
  
  if (!requireNamespace("COVID19", quietly = TRUE))
    stop("Package COVID19 is needed once, to download the Chinese series.")
  
  # China: JHU CSSE via COVID19; new cases = first differences, so that
  # day 1 is 23 January 2020; first 60 days kept.
  china <- COVID19::covid19("China", level = 1, start = "2020-01-22",
                            end = "2020-03-22", verbose = FALSE) %>%
    arrange(date) %>%
    mutate(cases = c(NA, diff(confirmed))) %>%
    filter(!is.na(cases)) %>%
    mutate(day = row_number()) %>%
    filter(day <= 60) %>%
    transmute(country = "China", day, date, cases)
  
  # France, Germany: ECDC daily new cases
  ecdc <- function(ctry, start, end, fix_negative = FALSE) {
    d <- readr::read_csv(ECDC_FILE, col_types = readr::cols(),
                         progress = FALSE) %>%
      filter(countriesAndTerritories == ctry) %>%
      mutate(date = as.Date(sprintf("%04d-%02d-%02d", year, month, day))) %>%
      filter(date >= as.Date(start), date <= as.Date(end)) %>%
      arrange(date) %>%
      select(date, cases)
    if (fix_negative) {
      # negative reporting corrections: set to missing, carry forward
      d <- d %>% mutate(cases = ifelse(cases < 0, NA_real_, cases),
                        cases = zoo::na.locf(cases, na.rm = FALSE))
    }
    d %>% mutate(country = ctry, day = row_number()) %>%
      select(country, day, date, cases)
  }
  
  bind_rows(
    china,
    ecdc("France",  "2020-01-15", "2020-05-31"),
    ecdc("Germany", "2020-01-28", "2020-07-05", fix_negative = TRUE)
  )
}

if (file.exists(SERIES_FILE)) {
  series <- readr::read_csv(SERIES_FILE, col_types = readr::cols(),
                            progress = FALSE)
} else {
  series <- build_series()
  readr::write_csv(series, SERIES_FILE)
}

# Sanity check on the observed peak days
for (cn in countries) {
  y <- series$cases[series$country == cn]
  h <- max(readRDS(sprintf("%s_path_tau0.50.rds", tolower(cn)))$T)
  if (which.max(y[1:h]) != L_obs[[cn]])
    warning(cn, ": which.max over the first h days is ", which.max(y[1:h]),
            ", not ", L_obs[[cn]])
}


############################################################
# 2. BAR20 FIT: GAUSSIAN, MAE, SIMULATED ANNEALING
############################################################

# Parameters: (log a, mu, log sigma); the data are normalized by their
# maximum so that the annealing temperature has a fixed scale. The MAE
# argmin is invariant to this scaling.
# x: positions (days) of the observations in y; by default 1..length(y).
fit_bar20 <- function(y, x = seq_along(y), n_starts = N_STARTS,
                      maxit = SANN_MAXIT, seed = 1) {
  
  set.seed(seed)
  n    <- max(x)
  ymax <- max(y, 1)
  yn   <- y / ymax
  
  obj <- function(p) {
    a <- exp(p[1]); mu <- p[2]; sg <- exp(p[3])
    if (!is.finite(sg) || sg < 0.5 || sg > 10 * n || mu < -n || mu > 10 * n)
      return(1e6)
    mean(abs(yn - a * exp(-(x - mu)^2 / (2 * sg^2))))
  }
  
  # candidate generator for SANN (parameter units: log, days, log)
  step <- function(p) p + rnorm(3, 0, c(0.3, max(1, n / 20), 0.2))
  
  best <- list(value = Inf)
  for (i in seq_len(n_starts)) {
    p0 <- c(log(runif(1, 0.5, 2)),            # a (normalized)
            runif(1, 1, 2 * n),               # mu
            log(runif(1, 2, max(3, n / 2))))  # sigma
    s1 <- optim(p0, obj, gr = step, method = "SANN",
                control = list(maxit = maxit, temp = 0.05, tmax = 10))
    s2 <- optim(s1$par, obj, method = "Nelder-Mead",
                control = list(maxit = 2000, reltol = 1e-10))
    if (s2$value < best$value) best <- s2
  }
  
  list(a = exp(best$par[1]) * ymax, mu = best$par[2],
       sigma = exp(best$par[3]), mae = best$value * ymax)
}

# Bar20 count days from the FIRST REPORTED CASE of each country (day 1).
# Fit on the series trimmed to that origin, then express mu on the
# window-based day index used in the manuscript.
fit_bar20_origin <- function(y, ...) {
  first <- which(y > 0)[1]
  off   <- if (is.na(first) || length(y) - (first - 1) < 3) 0 else first - 1
  f <- fit_bar20(y[(off + 1):length(y)], ...)
  f$mu <- f$mu + off
  f
}


############################################################
# 2b. VALIDATION AGAINST THE PUBLISHED RESULTS OF Bar20
############################################################
# The data differ (Bar20 used the ECDC/OWID release of 4 April 2020; our
# ECDC file is the December 2020 release, and JHU is used for China), so
# agreement is expected to be close, not exact.

validate_bar20 <- function() {
  cat("\n==== Validation of the Bar20 re-implementation ====\n")
  
  # China, spike of 13 Feb excluded (Bar20, Fig. 3): Gaussian with mean
  # 40.5 days after day 1 (30/31 Dec 2019), i.e. a peak around 8-9 Feb 2020.
  ch  <- series[series$country == "China", ]
  keep <- seq_len(nrow(ch)) != which.max(ch$cases)
  f   <- fit_bar20(ch$cases[keep], x = which(keep), seed = 11)
  cat(sprintf("China (spike removed): peak %s  [Bar20: about 2020-02-08/09]; sigma = %.1f [Bar20: 7.9]\n",
              format(ch$date[1] + f$mu - 1), f$sigma))
  
  # France, Germany: data up to 4 April 2020, Bar20 Table 1:
  # peak 05 April (France), 02 April (Germany).
  chk <- list(France = list(date = "2020-04-04", ref = "2020-04-05"),
              Germany = list(date = "2020-04-04", ref = "2020-04-02"))
  for (cn in names(chk)) {
    d  <- series[series$country == cn, ]
    Tc <- which(d$date == as.Date(chk[[cn]]$date))
    f  <- fit_bar20_origin(d$cases[1:Tc], seed = 21)
    cat(sprintf("%s (data to %s): peak %s  [Bar20 Table 1: %s]\n", cn,
                chk[[cn]]$date, format(d$date[1] + f$mu - 1), chk[[cn]]$ref))
  }
  invisible(NULL)
}

validate_bar20()


############################################################
# 3. ESTIMATES AT EVERY HORIZON: Bar20 AND OURS
############################################################

est_country <- function(cn) {
  
  y <- series$cases[series$country == cn]
  
  # our sequential estimates (cached), all quantile levels
  ours <- lapply(taus, function(tt) {
    p <- readRDS(sprintf("%s_path_tau%.2f.rds", tolower(cn), tt))
    p <- p[order(p$T), ]
    data.frame(country = cn, T = p$T,
               method = sprintf("Ours tau=%.2f", tt), est = p$hat.l)
  })
  ours <- do.call(rbind, ours)
  
  Tgrid <- sort(unique(ours$T))
  
  bar <- do.call(rbind, lapply(Tgrid, function(Tc) {
    f <- fit_bar20_origin(y[1:Tc], seed = 1000 + Tc)
    data.frame(country = cn, T = Tc, method = "Bar20 (SA)", est = f$mu,
               sigma = f$sigma, a = f$a, mae = f$mae)
  }))
  
  # naive baseline: day of the largest count observed so far
  naive <- data.frame(country = cn, T = Tgrid,
                      method = "Naive (argmax so far)",
                      est = sapply(Tgrid, function(Tc) which.max(y[1:Tc])))
  
  bind_rows(ours, bar, naive)
}

cat("Fitting the Bar20 model at every horizon (this takes a few minutes)...\n")
est <- bind_rows(lapply(countries, est_country))

# Targets
targets <- bind_rows(lapply(countries, function(cn) {
  y <- series$cases[series$country == cn]
  h <- max(est$T[est$country == cn])
  med7 <- as.numeric(stats::runmed(y[1:h], k = 7, endrule = "keep"))
  data.frame(country = cn, L = L_obs[[cn]], L7 = which.max(med7), h = h)
}))
print(targets)

est <- est %>% left_join(targets, by = "country") %>%
  mutate(err_L  = est - L,
         err_L7 = est - L7,
         phase  = ifelse(T < L, "T < L", "T >= L"))

write.csv(est, "compare_bar20_estimates.csv", row.names = FALSE)


############################################################
# 4. POINT-ESTIMATE ERRORS
############################################################

errors <- est %>%
  group_by(country, method, phase) %>%
  summarise(n = n(),
            MAE_L  = mean(abs(err_L)),  bias_L  = mean(err_L),
            MAE_L7 = mean(abs(err_L7)), bias_L7 = mean(err_L7),
            .groups = "drop") %>%
  arrange(country, phase, method)

cat("\n==== Point estimates: errors against L and L7 ====\n")
print(as.data.frame(errors), row.names = FALSE, digits = 3)
write.csv(errors, "compare_bar20_errors.csv", row.names = FALSE)

final <- est %>% group_by(country, method) %>% filter(T == max(T)) %>%
  ungroup() %>% select(country, method, T, est, L, L7)
cat("\n==== Estimates at the last horizon ====\n")
print(as.data.frame(final), row.names = FALSE, digits = 3)


############################################################
# 5. INTERVALS: Bar20 BAND vs OUR OPERATIONAL WINDOW
############################################################

iscore <- function(lo, up, y, alpha = ALPHA)
  (up - lo) + (2 / alpha) * pmax(lo - y, 0) + (2 / alpha) * pmax(y - up, 0)

# Bar20 band: mean +/- sd of the last K_BAR predicted peak dates
bar_int <- est %>% filter(method == "Bar20 (SA)") %>%
  arrange(country, T) %>% group_by(country) %>%
  mutate(m = zoo::rollapplyr(est, K_BAR, mean, fill = NA),
         s = zoo::rollapplyr(est, K_BAR, sd,   fill = NA),
         lo = m - s, up = m + s) %>%
  ungroup() %>% filter(!is.na(lo)) %>%
  transmute(country, T, L, L7, method = "Bar20 band", lo, up)

int_all <- bar_int

CAND_FILE <- file.path("real_K_output", "candidates_all_horizons.csv")
if (file.exists(CAND_FILE)) {
  # operational rule: k_hat(T) = min K(T) = smallest admissible candidate
  w <- read.csv(CAND_FILE) %>%
    filter(abs(tau - 0.5) < 1e-8, admissible) %>%
    group_by(country, T_current) %>%
    slice_min(k, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(country, T = T_current, method = "Ours window (tau=0.5)",
              lo = T_entry, up = T_exit) %>%
    left_join(targets %>% select(country, L, L7), by = "country")
  int_all <- bind_rows(int_all, w)
} else {
  message(CAND_FILE, " not found (run oct19.R): our windows are skipped.")
}

int_all <- int_all %>%
  mutate(width = up - lo,
         cov_L  = lo <= L  & L  <= up,
         cov_L7 = lo <= L7 & L7 <= up,
         is_L   = iscore(lo, up, L),
         is_L7  = iscore(lo, up, L7),
         phase  = ifelse(T < L, "T < L", "T >= L"))

# Horizons where our window exists (for a matched comparison)
matched_T <- int_all %>% filter(method == "Ours window (tau=0.5)") %>%
  distinct(country, T) %>% mutate(matched = TRUE)

int_all <- int_all %>% left_join(matched_T, by = c("country", "T")) %>%
  mutate(matched = !is.na(matched))

int_sum <- bind_rows(
  int_all %>% group_by(country, method, phase) %>%
    summarise(set = "all horizons", n = n(), coverage_L = mean(cov_L),
              coverage_L7 = mean(cov_L7), mean_width = mean(width),
              IS_L = mean(is_L), IS_L7 = mean(is_L7), .groups = "drop"),
  int_all %>% filter(matched) %>% group_by(country, method, phase) %>%
    summarise(set = "matched horizons", n = n(), coverage_L = mean(cov_L),
              coverage_L7 = mean(cov_L7), mean_width = mean(width),
              IS_L = mean(is_L), IS_L7 = mean(is_L7), .groups = "drop")
) %>% arrange(country, set, phase, method)

cat("\n==== Intervals (descriptive; no nominal level) ====\n")
print(as.data.frame(int_sum), row.names = FALSE, digits = 3)
write.csv(int_sum, "compare_bar20_intervals.csv", row.names = FALSE)


############################################################
# 6. FIGURE
############################################################

# cols <- c("Bar20 (SA)" = "red3", "Ours tau=0.50" = "black",
#           "Ours tau=0.25" = "grey60", "Ours tau=0.75" = "grey60",
#           "Ours tau=0.95" = "grey80", "Naive (argmax so far)" = "darkgreen")
# 
# pdf("fig_compare_bar20.pdf", width = 12, height = 7.5)
# par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1))
# 
# for (cn in countries) {
#   d  <- est %>% filter(country == cn)
#   tg <- targets %>% filter(country == cn)
#   Tr <- range(d$T)
#   plot(NA, xlim = Tr, ylim = c(1, 1.3 * tg$h), xlab = "T",
#        ylab = "estimated peak day", main = cn)
#   abline(h = tg$L,  lty = 2, lwd = 1.5)
#   abline(h = tg$L7, lty = 3, lwd = 1.5, col = "blue")
#   abline(v = tg$L,  lty = 2, col = "grey70")
#   for (m in names(cols)) {
#     dm <- d %>% filter(method == m) %>% arrange(T)
#     lines(dm$T, dm$est, col = cols[[m]],
#           lwd = ifelse(m %in% c("Bar20 (SA)", "Ours tau=0.50"), 2, 1))
#   }
#   if (cn == countries[1])
#     legend("topleft", bty = "n", cex = 0.7,
#            legend = c(names(cols), "L (max count)", "L7 (max 7-day median)"),
#            col = c(cols, "black", "blue"),
#            lty = c(rep(1, length(cols)), 2, 3))
# }
# 
# for (cn in countries) {
#   d  <- est %>% filter(country == cn,
#                        method %in% c("Bar20 (SA)", "Ours tau=0.50"))
#   Tr <- range(d$T)
#   plot(NA, xlim = Tr, ylim = c(0, max(abs(d$err_L), abs(d$err_L7)) * 1.05),
#        xlab = "T", ylab = "absolute error", main = paste(cn, "- error"))
#   abline(v = unique(d$L), lty = 2, col = "grey70")
#   for (m in c("Bar20 (SA)", "Ours tau=0.50")) {
#     dm <- d %>% filter(method == m) %>% arrange(T)
#     lines(dm$T, abs(dm$err_L),  col = cols[[m]], lwd = 2)
#     lines(dm$T, abs(dm$err_L7), col = cols[[m]], lwd = 1, lty = 3)
#   }
#   if (cn == countries[1])
#     legend("topright", bty = "n", cex = 0.7,
#            legend = c("against L", "against L7"), lty = c(1, 3), lwd = c(2, 1))
# }
# dev.off()
# 
# cat("\nSaved: covid_series_daily.csv, compare_bar20_estimates.csv,",
#     "compare_bar20_errors.csv, compare_bar20_intervals.csv,",
#     "fig_compare_bar20.pdf\n")

# First row: estimates
cols <- c("Bar20 (SA)" = "red3", "Ours tau=0.50" = "black",
          "Ours tau=0.25" = "grey60", "Ours tau=0.75" = "grey60",
          "Ours tau=0.95" = "grey80", "Naive (argmax so far)" = "darkgreen")

png("fig_compare_bar20.png", width = 12, height = 7.5,
    units = "in", res = 300)
par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1))

for (cn in countries) {
  d  <- est %>% filter(country == cn)
  tg <- targets %>% filter(country == cn)
  Tr <- range(d$T)
  
  # Include every method's estimates and both reference lines in the range.
  yvals <- c(d$est, tg$L, tg$L7)
  yrange <- range(yvals, finite = TRUE)
  pad <- max(1, diff(yrange) * 0.05)
  ylim <- c(min(1, yrange[1] - pad), yrange[2] + pad)
  
  plot(NA, xlim = Tr, ylim = ylim, xlab = "T",
       ylab = "estimated peak day", main = cn)
  abline(h = tg$L,  lty = 2, lwd = 1.5)
  abline(h = tg$L7, lty = 3, lwd = 1.5, col = "blue")
  abline(v = tg$L,  lty = 2, col = "grey70")
  for (m in names(cols)) {
    dm <- d %>% filter(method == m) %>% arrange(T)
    lines(dm$T, dm$est, col = cols[[m]],
          lwd = ifelse(m %in% c("Bar20 (SA)", "Ours tau=0.50"), 2, 1))
  }
  if (cn == countries[1])
    legend("topleft", bty = "o", cex = 0.7, bg = "white",
           legend = c(names(cols), "L (max count)", "L7 (max 7-day median)"),
           col = c(cols, "black", "blue"),
           lty = c(rep(1, length(cols)), 2, 3))
}

# Second row: errors (unchanged)
for (cn in countries) {
  d  <- est %>% filter(country == cn,
                       method %in% c("Bar20 (SA)", "Ours tau=0.50"))
  Tr <- range(d$T)
  plot(NA, xlim = Tr, ylim = c(0, max(abs(d$err_L), abs(d$err_L7)) * 1.05),
       xlab = "T", ylab = "absolute error", main = paste(cn, "- error"))
  abline(v = unique(d$L), lty = 2, col = "grey70")
  for (m in c("Bar20 (SA)", "Ours tau=0.50")) {
    dm <- d %>% filter(method == m) %>% arrange(T)
    lines(dm$T, abs(dm$err_L),  col = cols[[m]], lwd = 2)
    lines(dm$T, abs(dm$err_L7), col = cols[[m]], lwd = 1, lty = 3)
  }
  if (cn == countries[1])
    legend("topright", bty = "o", cex = 0.7, bg = "white",
           legend = c("against L", "against L7"), lty = c(1, 3), lwd = c(2, 1))
}
dev.off()

cat("\nSaved: covid_series_daily.csv, compare_bar20_estimates.csv,",
    "compare_bar20_errors.csv, compare_bar20_intervals.csv,",
    "fig_compare_bar20.png\n")