library(dplyr)
library(ggplot2)
library(tidyr)

set.seed(42)

# ==========================================================
# GENERAL PARAMETERS
# ==========================================================
n_points   <- 288
n_patients <- 20000
max_tries  <- 5000
mu_limits <- c(0.05, 0.95)
phi_limits <- c(5, 40)
rho_limits <- c(0.90, 0.99) # illustrative latent autocorrelation

# ==========================================================
# UTILITY FUNCTIONS
# ==========================================================
gmi_from_mean <- function(mean_mgdl) {
  3.31 + 0.02392 * mean_mgdl
}

ugmi_from_mean <- function(mean_mgdl) {
  1 / (15.36 / mean_mgdl + 0.0425)
}

cv_percent <- function(x) {
  100 * sd(x) / mean(x)
}

count_max_strict <- function(prop, n) {
  ceiling(prop * n) - 1
}

count_min <- function(prop, n) {
  ceiling(prop * n)
}

# ==========================================================
# GENERIC DEFINITION OF A SET OF RECOMMENDATIONS
# ==========================================================
# p_lt70_max_strict    : strict upper bound for the proportion below 70 mg/dL
# p_target_min         : minimum proportion within the target range
# p_high_max_strict    : strict upper bound for the proportion above the high threshold
# p_high2_max_strict   : optional strict upper bound for the proportion above a second high threshold
#
# target_range = c(a, b)  -> [a, b)
# high1_range  = c(a, b)  -> [a, b) if high2 is defined
# high2_range  = c(a, b)  -> [a, b) or [a, cap_high] if b = Inf

make_reco <- function(name,
                      target_range,
                      high1_range,
                      high2_range = NULL,
                      p_lt70_max_strict,
                      p_target_min,
                      p_high_max_strict,
                      p_high2_max_strict = NULL,
                      cv_max = 36,
                      cap_high = 350) {
  list(
    name = name,
    target_range = target_range,
    high1_range = high1_range,
    high2_range = high2_range,
    p_lt70_max_strict = p_lt70_max_strict,
    p_target_min = p_target_min,
    p_high_max_strict = p_high_max_strict,
    p_high2_max_strict = p_high2_max_strict,
    cv_max = cv_max,
    cap_high = cap_high
  )
}

# ==========================================================
# SAMPLING ADMISSIBLE GLUCOSE COUNTS
# ==========================================================
generate_admissible_counts <- function(reco, n = 288) {
  max_lt70 <- count_max_strict(reco$p_lt70_max_strict, n)
  min_target <- count_min(reco$p_target_min, n)
  max_high <- count_max_strict(reco$p_high_max_strict, n)
  max_high2 <- if (is.null(reco$high2_range)) 0L else
    count_max_strict(reco$p_high2_max_strict, n)
  stopifnot(min(max_lt70, max_high, max_high2) >= 0)
  grid <- expand.grid(lt70 = 0:max_lt70, high1 = 0:max_high,
                      high2 = 0:max_high2) %>%
    mutate(target = n - lt70 - high1 - high2) %>%
    filter(target >= min_target, high1 + high2 <= max_high) %>%
    select(lt70, target, high1, high2)
  stopifnot(nrow(grid) > 0)
  as.matrix(grid)
}

draw_counts <- function(admissible_counts) {
  admissible_counts[sample.int(nrow(admissible_counts), 1), ]
}

# ==========================================================
# SIMULATION OF GLUCOSE VALUES
# ==========================================================
# Parameters specific to each patient and each glucose interval.
# The hyperparameters are assumed rather than clinically calibrated.
draw_glucose <- function(n, lower, upper) {
  if (n == 0) return(numeric(0))
  mu <- runif(1, mu_limits[1], mu_limits[2])
  phi <- runif(1, phi_limits[1], phi_limits[2])
  x <- rbeta(n, mu * phi, (1 - mu) * phi)
  lower + (upper - lower - 1e-8) * x
}

simulate_values_from_counts <- function(counts, reco) {
  upper1 <- min(reco$high1_range[2], reco$cap_high)
  g <- c(draw_glucose(counts['lt70'], 40, 70),
         draw_glucose(counts['target'], reco$target_range[1], reco$target_range[2]),
         draw_glucose(counts['high1'], reco$high1_range[1], upper1))
  if (!is.null(reco$high2_range)) {
    g <- c(g, draw_glucose(counts['high2'], reco$high2_range[1],
                           min(reco$high2_range[2], reco$cap_high)))
  }
  # Temporal ordering based on the ranks of a latent stationary AR(1) process.
  # Exactly preserves glucose values, TIR/TBR/TAR, CV, and GMI.
  # Does not guarantee physiological glucose kinetics (meals, rates of change).
  rho <- runif(1, rho_limits[1], rho_limits[2])
  z <- as.numeric(arima.sim(model = list(ar = rho), n = length(g)))
  sort(g)[rank(z, ties.method = "first")]
}

# ==========================================================
# PATIENT-LEVEL METRICS
# ==========================================================
compute_patient_metrics <- function(g, reco) {
  mean_g <- mean(g)
  sd_g   <- sd(g)
  cv_g   <- cv_percent(g)
  gmi_g  <- gmi_from_mean(mean_g)
  
  out <- data.frame(
    p_lt70        = mean(g < 70),
    p_target      = mean(g >= reco$target_range[1] & g < reco$target_range[2]),
    p_high_total  = mean(g >= reco$high1_range[1]),
    mean_glucose  = mean_g,
    sd_glucose    = sd_g,
    cv_percent    = cv_g,
    gmi           = gmi_g,
    ugmi          = ugmi_from_mean(mean_g),
    mean_in_target = mean(g[g >= reco$target_range[1] & g < reco$target_range[2]])
  )
  
  if (!is.null(reco$high2_range)) {
    out$p_high2 <- mean(g >= reco$high2_range[1])
  } else {
    out$p_high2 <- NA_real_
  }
  
  out
}

# ==========================================================
# SIMULATION OF AN INDIVIDUAL PATIENT
# ==========================================================
simulate_patient_day <- function(reco, admissible_counts, max_tries = 5000) {
  for (k in seq_len(max_tries)) {
    counts <- draw_counts(admissible_counts)
    g <- simulate_values_from_counts(counts, reco = reco)
    
    cv <- cv_percent(g)
    if (cv >= reco$cv_max) next
    
    return(list(metrics = compute_patient_metrics(g, reco), glucose = g, tries = k))
  }
  
  stop(paste("Unable to generate a patient profile satisfying CV <", reco$cv_max))
}

# ==========================================================
# COHORT SIMULATION
# ==========================================================
simulate_cohort <- function(reco,
                            n_patients = 10000,
                            n_points = 288,
                            max_tries = 5000,
                            progress_every = 1000) {
  admissible_counts <- generate_admissible_counts(reco, n_points)
  patients <- lapply(seq_len(n_patients), function(i) {
    if (i %% progress_every == 0) {
      message(reco$name, " - Simulated: ", i, " / ", n_patients)
    }
    simulate_patient_day(reco, admissible_counts, max_tries)
  })
  res <- bind_rows(lapply(patients, `[[`, "metrics"))
  res$group <- reco$name
  res$patient_id <- paste0(reco$name, "_", seq_len(n_patients))
  res$tries <- vapply(patients, function(p) p$tries, integer(1))
  glucose <- do.call(rbind, lapply(patients, `[[`, "glucose"))
  rownames(glucose) <- res$patient_id
  colnames(glucose) <- paste0("min_", seq(0, by = 5, length.out = n_points))
  stopifnot(!anyDuplicated(glucose, MARGIN = 1))
  list(metrics = res, glucose = glucose)
}

# ==========================================================
# VALIDATION OF SIMULATION CONSTRAINTS
# ==========================================================
check_results <- function(res, reco, tol = 1e-12) {
  stopifnot(all(res$p_lt70 < reco$p_lt70_max_strict))
  stopifnot(all(res$p_target >= reco$p_target_min))
  stopifnot(all(res$p_high_total < reco$p_high_max_strict))
  
  if (!is.null(reco$p_high2_max_strict)) {
    stopifnot(all(res$p_high2 < reco$p_high2_max_strict))
  }
  
  stopifnot(all(res$cv_percent < reco$cv_max))
  TRUE
}

# ==========================================================
# SUMMARY STATISTICS
# ==========================================================
summarize_gmi <- function(res) {
  data.frame(
    n    = nrow(res),
    mean = mean(res$gmi),
    sd   = sd(res$gmi),
    p05  = unname(quantile(res$gmi, 0.05)),
    p25  = unname(quantile(res$gmi, 0.25)),
    p50  = unname(quantile(res$gmi, 0.50)),
    p75  = unname(quantile(res$gmi, 0.75)),
    p95  = unname(quantile(res$gmi, 0.95)),
    min  = min(res$gmi),
    max  = max(res$gmi)
  )
}

# ==========================================================
# DEFINITION OF ADA 2027 HEALTH STATUS GROUPS
# ==========================================================

# HEALTHY
# <70   <4%
# 70-180 >70%
# >180  <25%, including >250 <5%
# CV <36%
reco_healthy <- make_reco(
  name = "Healthy",
  target_range = c(70, 180),
  high1_range = c(180, 250),
  high2_range = c(250, Inf),
  p_lt70_max_strict = 0.04,
  p_target_min = 0.70,
  p_high_max_strict = 0.25,
  p_high2_max_strict = 0.05,
  cv_max = 36,
  cap_high = 350
)

# INTERMEDIATE
# <70   <1%
# 70-180 >50%
# >180  <50%, including >250 <10%
# CV <36%
reco_intermediate <- make_reco(
  name = "Intermediate",
  target_range = c(70, 180),
  high1_range = c(180, 250),
  high2_range = c(250, Inf),
  p_lt70_max_strict = 0.01,
  p_target_min = 0.50,
  p_high_max_strict = 0.50,
  p_high2_max_strict = 0.10,
  cv_max = 36,
  cap_high = 350
)

# POOR HEALTH
# No ADA 2027 CGM targets

# ==========================================================
# SIMULATION
# ==========================================================
cohort_healthy <- simulate_cohort(reco_healthy, n_patients, n_points, max_tries)
cohort_intermediate <- simulate_cohort(reco_intermediate, n_patients, n_points, max_tries)
res_healthy <- cohort_healthy$metrics
res_intermediate <- cohort_intermediate$metrics
check_results(res_healthy, reco_healthy)
check_results(res_intermediate, reco_intermediate)
stopifnot(nrow(res_healthy) == n_patients, nrow(res_intermediate) == n_patients)
res_all <- bind_rows(res_healthy, res_intermediate)
glucose_all <- rbind(cohort_healthy$glucose, cohort_intermediate$glucose)
stopifnot(all(is.finite(glucose_all)), all(glucose_all >= 40 & glucose_all <= 350),
          all(abs(rowMeans(glucose_all) - res_all$mean_glucose) < 1e-10))
res_long <- res_all %>%
  pivot_longer(c(gmi, ugmi), names_to = "equation", values_to = "gmi_value") %>%
  mutate(equation = factor(equation, levels = c("gmi", "ugmi"),
                           labels = c("GMI 2018", "uGMI 2026")))
summary_all <- res_long %>% group_by(group, equation) %>%
  group_modify(~ summarize_gmi(data.frame(gmi = .x$gmi_value))) %>% ungroup()
print(summary_all)

# ==========================================================
# DENSITY PLOT
# ==========================================================
res_all$group <- factor(
  res_all$group,
  levels = c("Healthy", "Intermediate")
)

fill_vals <- c(
  "Healthy" = "#2166AC",
  "Intermediate" = "#E66101"
)

y_top <- Inf

p <- ggplot(res_long, aes(x = gmi_value, fill = group, color = group)) +
  facet_wrap(~ equation, ncol = 1) +
  geom_density(alpha = 0.28, linewidth = 1.1, adjust = 1.2) +
  scale_fill_manual(values = fill_vals) +
  scale_color_manual(values = fill_vals) +
  geom_vline(xintercept = c(7.0, 7.5, 8.0),
             linetype = "dashed", color = "black", alpha = 0.7) +
  annotate("label", x = 7.0, y = y_top, label = "A1C 7.0%", size = 4, vjust = 1.2) +
  annotate("label", x = 7.5, y = y_top, label = "A1C 7.5%", size = 4, vjust = 1.2) +
  annotate("label", x = 8.0, y = y_top, label = "A1C 8.0%", size = 4, vjust = 1.2) +
  labs(
    title = "Simulated GMI Distributions under ADA 2027 CGM Targets",
    x = "Glucose Management Indicator (GMI, %)",
    y = "Density",
    fill = "Patient Group",
    color = "Patient Group"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

print(p)

# ======================================
# COMPARISON WITH HbA1c TARGETS
# ======================================

# List of prespecified target bounds

targets_list <- list(
  ADA2027 = list(
    "Healthy" = list(upper = 7.0),
    "Intermediate" = list(upper = 8.0)
  ),
  ENDOCRINE_SOCIETY1 = list(
    "Healthy" = list(upper = 7.5),
    "Intermediate" = list(upper = 8.0)
  ),
  ENDOCRINE_SOCIETY2 = list(
    "Healthy" = list(lower = 7.0, upper = 7.5),
    "Intermediate" = list(lower = 7.5, upper = 8.0)
  ),
  EuGMS = list(
    "Healthy" = list(lower = 7.0, upper = 7.5),
    "Intermediate" = list(lower = 7.5, upper = 8.0)
  ),
  Canadian = list(
    "Healthy" = list(upper = 7.0),
    "Intermediate" = list(lower = 7.1, upper = 8.0)
  )
)

# Function to check target achievement

check_target <- function(x, target) {
  
  cond <- rep(TRUE, length(x))
  
  if (!is.null(target$lower)) {
    cond <- cond & (x >= target$lower)
  }
  
  if (!is.null(target$upper)) {
    cond <- cond & (x <= target$upper)
  }
  
  cond
}

# Function to count individuals achieving the target

compute_target_achievement <- function(res, targets) {
  
  res %>%
    group_by(group, equation) %>%
    summarise(
      n_total = n(),
      
      n_achieved = {
        g <- first(group)
        target <- targets[[as.character(g)]]
        sum(check_target(gmi_value, target))
      },
      
      pct_achieved = 100 * n_achieved / n_total,
      
      target_label = {
        g <- first(group)
        t <- targets[[as.character(g)]]
        
        if (!is.null(t$lower) & !is.null(t$upper)) {
          paste0("[", t$lower, ", ", t$upper, "]")
        } else if (!is.null(t$upper)) {
          paste0("≤ ", t$upper)
        } else if (!is.null(t$lower)) {
          paste0("≥ ", t$lower)
        } else {
          NA
        }
      },
      
      .groups = "drop"
    ) %>%
    mutate(
      result = paste0(n_achieved, " (", round(pct_achieved, 1), "%)")
    ) %>%
    select(group, equation, target_label, n_total, n_achieved, pct_achieved, result)
}

# Apply to the simulated data

results_all <- bind_rows(lapply(names(targets_list), function(name) {
  
  out <- compute_target_achievement(
    res = res_long,
    targets = targets_list[[name]]
  )
  
  out$set <- name
  out
}))

# Results

results_all %>%
  select(set, group, equation, target_label, result) %>%
  arrange(set, group, equation)


# ==========================================================
# INDIVIDUAL PROFILES AND PAIRED COMPARISON
# ==========================================================
set.seed(43)
ids <- unlist(lapply(split(res_all$patient_id, res_all$group), sample, size = 6))
profiles <- data.frame(patient_id = rep(ids, each = n_points),
                       minute = rep(seq(0, by = 5, length.out = n_points), length(ids)),
                       glucose = as.vector(t(glucose_all[ids, , drop = FALSE]))) %>%
  left_join(res_all %>% select(patient_id, group), by = "patient_id")
p_profiles <- ggplot(profiles, aes(minute / 60, glucose)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 70, ymax = 180, alpha = .12, fill = "green") +
  geom_line(linewidth = .35) + facet_wrap(~ patient_id, ncol = 3) +
  coord_cartesian(ylim = c(40, 350)) +
  labs(x = "Time (hours)", y = "Glucose (mg/dL)") + theme_minimal()
print(p_profiles)
print(res_all %>% group_by(group) %>% summarise(
  mean_difference = mean(ugmi - gmi),
  p05_difference = quantile(ugmi - gmi, .05),
  p95_difference = quantile(ugmi - gmi, .95),
  min_mean_TIR = min(mean_in_target), max_mean_TIR = max(mean_in_target),
  acceptance_rate = n() / sum(tries), .groups = "drop"))
# Optional export
# saveRDS(list(metrics = res_all, glucose = glucose_all, summary = summary_all,
#              targets = results_all), "CGM_simulation.rds")
# write.csv(results_all, "GMI_target_achievement.csv", row.names = FALSE)
# ggsave("GMI_distributions.png", p, width = 8, height = 8, dpi = 300)

# ==================================================
# DISTRIBUTION OF MEAN GLUCOSE WITHIN THE TARGET RANGE
# ==================================================

ggplot(res_all, aes(x = mean_in_target, fill = group)) +
  geom_density(alpha = 0.3) +
  facet_wrap(~ group) +
  labs(
    x = "Mean glucose within TIR (mg/dL)",
    y = "Density"
  ) +
  theme_minimal()

# ==========================================================
# DESCRIPTIVE CHARACTERISTICS OF SIMULATED CGM PROFILES
# ==========================================================

summary_cgm <- res_all %>%
  mutate(
    TIR = 100 * p_target,
    TBR = 100 * p_lt70,
    TAR = 100 * p_high_total,
    TAR250 = 100 * p_high2
  ) %>%
  select(
    group,
    mean_glucose,
    TIR,
    TBR,
    TAR,
    TAR250,
    cv_percent,
    mean_in_target
  ) %>%
  pivot_longer(
    cols = -group,
    names_to = "metric",
    values_to = "value"
  ) %>%
  group_by(group, metric) %>%
  summarise(
    mean = mean(value),
    sd = sd(value),
    min = min(value),
    p05 = quantile(value, 0.05),
    p25 = quantile(value, 0.25),
    median = median(value),
    p75 = quantile(value, 0.75),
    p95 = quantile(value, 0.95),
    max = max(value),
    .groups = "drop"
  )

print(summary_cgm, n = Inf, width = Inf)

table_cgm <- summary_cgm %>%
  mutate(
    result = sprintf(
      "%.1f (%.1f–%.1f)",
      median, p05, p95
    )
  ) %>%
  select(metric, group, result) %>%
  pivot_wider(
    names_from = group,
    values_from = result
  )

print(table_cgm, n = Inf)
