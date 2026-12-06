############################################################
# DRIVER FOR THE REAL-DATA ENTRY-EXIT ANALYSIS
#
# Creates the objects that oct19.R requires:
#   I_china, I_france, I_germany   daily case series
#   res_china_fh, res_france_fh, res_germany_fh
#                                  output of run_country_fixed_h()
#
# HOW TO RUN
#   1. Restart R (RStudio: Session > Restart R) so that no function
#      from older scripts (oct_09.R, *_all_tau.R, ...) is in memory:
#      they define functions with the SAME NAMES as fixed_h_core.R
#      (e.g. stage2_all_candidates) but with different arguments.
#   2. Set the working directory to the repository root.
#   3. source("dec_06.R")
#   4. source("oct19.R")  -- in the same R session
#   5. source("dec_05.R")  -- (can be a fresh session)
#
# The sequential paths are read from the cached files
#   {china,france,germany}_path_tau{0.25,0.50,0.75,0.95}.rds
# so no estimator has to be re-run.
############################################################

rm(list = ls())
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

source("fixed_h_core.R")          # defines run_entry_exit(), run_country_fixed_h(), ...

# Daily series (created by compare_with_bar20_v2.R, or by jun22.R / jun25a.R / jun25b.R)
stopifnot(file.exists("covid_series_daily.csv"))
series <- readr::read_csv("covid_series_daily.csv",
                          col_types = readr::cols(), progress = FALSE)

I_china   <- series$cases[series$country == "China"]
I_france  <- series$cases[series$country == "France"]
I_germany <- series$cases[series$country == "Germany"]

# Horizons analysed and observed peak days (manuscript)
res_china_fh   <- run_country_fixed_h("China",   I_china,   4:35,  22)
res_france_fh  <- run_country_fixed_h("France",  I_france,  50:89, 78)
res_germany_fh <- run_country_fixed_h("Germany", I_germany, 40:75, 61)
