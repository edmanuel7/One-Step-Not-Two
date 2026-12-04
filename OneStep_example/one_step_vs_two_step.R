# one_step_vs_two_step.R
#
# A worked example for "One Step, Not Two: Estimating Dynamic Causal Effects in
# Macroeconomics with Control Variables" (Lloyd and Manuel).
#
# Question: what is the effect of a change in the federal funds rate on
# industrial production, consumer prices, unemployment and the funds rate
# itself, using the Romer and Romer (2004) identification?
#
#   Two-step (current practice): regress the change in the intended funds rate
#     on the Greenbook controls, keep the residual (the "shock"), then run a
#     local projection (LP) of the outcome on the shock.
#   One-step: run a single LP of the outcome on the change in the intended
#     funds rate, with the Greenbook controls included directly.
#
# The policy variable is observed at FOMC meetings and the outcomes are
# monthly, so the script also shows two ways to handle mixed-frequency data:
#
#   A. Meeting frequency. One observation per FOMC meeting. The outcome is
#      dated by the month of the meeting and moves forward month by month.
#   B. Monthly frequency. One observation per month. Meeting-level variables
#      are summed within the month and are zero in months without a meeting.
#
# Each is run without and with auxiliary controls (lags of the macro
# variables), the controls a researcher would typically add to an LP.
#
# Needs the packages readxl, sandwich and ggplot2. Run from this folder:
#   Rscript one_step_vs_two_step.R

library(readxl)
library(sandwich)
library(ggplot2)

args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
here <- if (length(args)) dirname(normalizePath(sub("^--file=", "", args[1]))) else getwd()

H     <- 0:48   # horizons, in months
NLAGS <- 6      # lags of the macro variables used as auxiliary controls

# The 18 first-stage controls of Romer and Romer (2004, equation 1)
controls <- c("OLDTARG",
              "GRADM", "GRAD0", "GRAD1", "GRAD2", "IGRDM", "IGRD0", "IGRD1", "IGRD2",
              "GRAYM", "GRAY0", "GRAY1", "GRAY2", "IGRYM", "IGRY0", "IGRY1", "IGRY2",
              "GRAU0")

# ------------------------------------------------------------------------------
# 1. Data
# ------------------------------------------------------------------------------
xlsx    <- file.path(here, "data", "RomerRomer2004_controls.xlsx")
meeting <- as.data.frame(read_excel(xlsx, sheet = "Meeting"))
monthly <- as.data.frame(read_excel(xlsx, sheet = "Monthly"))
macro   <- read.csv(file.path(here, "data", "macro_monthly.csv"))

# Outcomes: 100 x log for industrial production and consumer prices
Y <- data.frame(IP    = 100 * log(macro$INDPRO),
                CPI   = 100 * log(macro$CPIAUCSL),
                UNEMP = macro$UNRATE,
                FFR   = macro$FEDFUNDS)
labels <- c(IP = "Industrial production (percent)", CPI = "Consumer prices (percent)",
            UNEMP = "Unemployment rate (pp)", FFR = "Federal funds rate (pp)")
ym  <- substr(macro$DATE, 1, 7)                       # "YYYY-MM" of each row of Y
dY  <- rbind(NA, as.matrix(Y[-1, ] - Y[-nrow(Y), ]))  # monthly changes

# Use meetings with complete Greenbook data, and locate each observation's
# month in the macro data.
meeting     <- meeting[meeting$COMPLETE == 1, ]
meeting$row <- match(format(as.Date(meeting$DATE), "%Y-%m"), ym)
monthly$row <- match(format(as.Date(monthly$DATE), "%Y-%m"), ym)

# Left-hand side of the LP: y(m + h) - y(m - 1), where m is the observation's month
lhs <- function(row, v, h) Y[[v]][row + h] - Y[[v]][row - 1]

# Auxiliary controls: lags 1 to NLAGS of the monthly changes in the four
# variables, all dated before month m
aux_controls <- function(row) do.call(cbind, lapply(1:NLAGS, function(l) dY[row - l, , drop = FALSE]))

# ------------------------------------------------------------------------------
# 2. The two-step shock
# ------------------------------------------------------------------------------
# Meeting frequency: the residual from regressing the change in the intended
# funds rate on the 18 controls. This is the Romer-Romer shock.
first_stage   <- lm(reformulate(controls, response = "DTARG"), data = meeting)
meeting$SHOCK <- resid(first_stage)
cat(sprintf("First stage: %d meetings, R-squared %.2f\n", nrow(meeting), summary(first_stage)$r.squared))

# Monthly frequency, current practice: sum the meeting shocks within the month,
# zero in months without a meeting.
monthly$SHOCK <- 0
s <- tapply(meeting$SHOCK, format(as.Date(meeting$DATE), "%Y-%m"), sum)
monthly$SHOCK[match(names(s), format(as.Date(monthly$DATE), "%Y-%m"))] <- s

# Monthly frequency, alternative: run the first stage on the monthly data. D
# (a meeting took place) and N (number of meetings) are needed because the
# controls are zero in months without a meeting. There is no separate constant.
monthly_controls   <- c("D", "N", controls)
monthly$SHOCK_MFS  <- resid(lm(reformulate(c("0", monthly_controls), response = "DTARG"), data = monthly))

# ------------------------------------------------------------------------------
# 3. Local projections
# ------------------------------------------------------------------------------
# Coefficient and heteroskedasticity-robust (HC1) standard error on the first
# column of X, in a regression of y on X and a constant.
lp_coef <- function(y, X) {
  fit <- lm(y ~ X)
  c(b = unname(coef(fit)[2]), se = sqrt(vcovHC(fit, type = "HC1")[2, 2]))
}

# Run every LP for one dataset. `impulse` is the regressor of interest and
# `x1` the first-stage controls added alongside it (none for the two-step).
run_lps <- function(data, impulse, x1, frequency, estimator) {
  out <- list()
  for (with_lags in c(FALSE, TRUE)) {
    X <- as.matrix(data[, c(impulse, x1), drop = FALSE])
    if (with_lags) X <- cbind(X, aux_controls(data$row))
    for (v in names(Y)) for (h in H) {
      est <- lp_coef(lhs(data$row, v, h), X)
      out[[length(out) + 1]] <- data.frame(frequency, estimator, with_lags, outcome = v, h, b = est["b"], se = est["se"])
    }
  }
  do.call(rbind, out)
}

results <- rbind(
  # A. Meeting frequency
  run_lps(meeting, "SHOCK", NULL,             "Meeting", "Two-step"),
  run_lps(meeting, "DTARG", controls,         "Meeting", "One-step"),
  # B. Monthly frequency
  run_lps(monthly, "SHOCK", NULL,             "Monthly", "Two-step"),
  run_lps(monthly, "SHOCK_MFS", NULL,         "Monthly", "Two-step (monthly first stage)"),
  run_lps(monthly, "DTARG", monthly_controls, "Monthly", "One-step"))
rownames(results) <- NULL
dir.create(file.path(here, "output"), showWarnings = FALSE)
write.csv(results, file.path(here, "output", "lp_results.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Summary: how far apart are the two-step and the one-step?
# ------------------------------------------------------------------------------
# For each case: the largest gap in coefficients over the horizons, in two-step
# standard errors, and the average ratio of two-step to one-step standard errors.
cat("\nLargest coefficient gap (in two-step standard errors) and average ratio of standard errors (two-step / one-step)\n")
key <- c("frequency", "with_lags", "outcome", "h")
one <- results[results$estimator == "One-step", ]
for (est in setdiff(unique(results$estimator), "One-step")) {
  m <- merge(results[results$estimator == est, ], one, by = key, suffixes = c(".2s", ".1s"))
  for (f in unique(m$frequency)) for (wl in c(FALSE, TRUE)) {
    mm <- m[m$frequency == f & m$with_lags == wl, ]
    txt <- sapply(names(Y), function(v) with(mm[mm$outcome == v, ], sprintf("%s %.2f (%.2f)", v, max(abs(b.2s - b.1s) / se.2s), mean(se.2s / se.1s))))
    cat(sprintf("  %-8s %-31s %-9s %s\n", f, est, if (wl) "with lags" else "no lags", paste(txt, collapse = "   ")))
  }
}

# ------------------------------------------------------------------------------
# 5. Figures: impulse responses with 90 percent bands
# ------------------------------------------------------------------------------
z <- qnorm(0.95)
for (f in c("Meeting", "Monthly")) {
  d <- results[results$frequency == f & results$estimator %in% c("One-step", "Two-step"), ]
  d$outcome <- factor(labels[d$outcome], levels = labels)
  d$spec    <- factor(ifelse(d$with_lags, "With lagged macro controls", "No auxiliary controls"),
                      levels = c("No auxiliary controls", "With lagged macro controls"))
  p <- ggplot(d, aes(h, b, colour = estimator, fill = estimator)) +
    geom_hline(yintercept = 0) +
    geom_ribbon(aes(ymin = b - z * se, ymax = b + z * se), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1) +
    facet_wrap(~ spec + outcome, ncol = 4, scales = "free_y") +
    scale_colour_manual(values = c("One-step" = "#2166ac", "Two-step" = "#b2182b")) +
    scale_fill_manual(values = c("One-step" = "#2166ac", "Two-step" = "#b2182b")) +
    scale_x_continuous(breaks = seq(0, 48, 12)) +
    labs(x = "Months", y = NULL, colour = NULL, fill = NULL,
         title = paste0(f, "-frequency local projections: response to a one percentage point rise in the intended funds rate")) +
    theme_bw(base_size = 13) + theme(legend.position = "bottom")
  ggsave(file.path(here, "output", paste0("irf_", tolower(f), ".png")), p, width = 14, height = 7, dpi = 120)
}
cat("\nWrote output/lp_results.csv, output/irf_meeting.png and output/irf_monthly.png\n")
