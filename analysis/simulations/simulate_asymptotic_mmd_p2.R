###############################################################################
# simulate_asymptotic_mmd_p2.R
#
# Monte Carlo assessment of the asymptotic multi-sample MMD homogeneity test
# for bivariate angular measures (p = 2, hence one Aitchison coordinate).
#
# The experiment estimates:
#   1. Type I error under three common angular measures;
#   2. power against location, scale, and shape differences;
#   3. the null p-value distribution.
#
# Candidate partitions would be learned from an independent training sample in
# the full K-selection procedure. Here, the training part is used only to select
# the Gaussian-kernel bandwidth. The homogeneity test is evaluated on the
# independent validation part.
#
# Required packages:
#   install.packages(c("CompQuadForm", "ggplot2"))
#
# CompQuadForm evaluates the tail probability of a weighted sum of chi-squared
# variables with the Davies algorithm. If Davies reports a numerical failure,
# the code automatically uses a three-cumulant matched chi-squared law.
###############################################################################

# =============================================================================
# User settings
# =============================================================================

MASTER_SEED <- 20261028L

# Number of retained angular observations per entity before the train/validation
# split. These are not the original time-series lengths.
SAMPLE_SIZES <- c(100L, 1000L)
TRAIN_FRACTION <- 0.50

# Number of distributions compared in one candidate cluster. In the power
# experiments, one of the three distributions differs from the other two.
N_GROUPS <- 3L
N_ALTERNATIVE_GROUPS <- 1L

# Five hundred replications give a useful first assessment. For final reported
# Monte Carlo size estimates, increase this to 2000 after the pilot run.
N_REPLICATIONS <- 500L
ALPHA <- 0.05

# "rff" is the recommended scalable implementation. "exact" constructs the
# complete Gaussian Gram matrix and should only be used for small diagnostics.
KERNEL_IMPLEMENTATION <- "rff"

# The RFF approximation uses 2 * N_FREQUENCIES features: cosine and sine at
# every sampled frequency. Increase this to 64 in a sensitivity analysis.
N_FREQUENCIES <- 32L

# Number of random pairs used by the training-sample median bandwidth rule.
N_BANDWIDTH_PAIRS <- 4000L

# Parallel execution uses only base R's parallel package and works on Windows.
detected_cores <- parallel::detectCores(logical = FALSE)
if (is.na(detected_cores)) {
  detected_cores <- 1L
}
N_WORKERS <- max(1L, min(6L, detected_cores - 1L))
BATCH_SIZE <- 50L

OUTPUT_DIR <- "asymptotic_mmd_p2_results"
RESUME <- TRUE

# Eigenvalues smaller than this relative tolerance are discarded.
MIN_EIGEN_REL <- 1e-10

# =============================================================================
# Package checks
# =============================================================================

required_packages <- c("CompQuadForm", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the required package(s) before running the script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

if (!KERNEL_IMPLEMENTATION %in% c("rff", "exact")) {
  stop("KERNEL_IMPLEMENTATION must be 'rff' or 'exact'.", call. = FALSE)
}

if (KERNEL_IMPLEMENTATION == "exact" &&
    max(SAMPLE_SIZES) * N_GROUPS * (1 - TRAIN_FRACTION) > 1000) {
  warning(
    "Exact mode will diagonalize a Gram matrix larger than 1000 x 1000. ",
    "Use KERNEL_IMPLEMENTATION = 'rff' for the main experiment."
  )
}

# =============================================================================
# Simulation scenarios
# =============================================================================

# In the shape alternatives, the altered distribution is
#   0.5 N(-mu, 1 - mu^2) + 0.5 N(mu, 1 - mu^2),
# and therefore has the same mean and variance as N(0, 1). The difference is
# purely in distributional shape.
SCENARIOS <- data.frame(
  scenario_id = c(
    "null_gaussian",
    "null_t5",
    "null_bimodal",
    "location_hard",
    "location_easy",
    "scale_hard",
    "scale_easy",
    "shape_hard",
    "shape_easy"
  ),
  truth = c(rep("Null", 3L), rep("Alternative", 6L)),
  family = c(
    "Gaussian", "Student t", "Bimodal",
    "Location", "Location",
    "Scale", "Scale",
    "Shape", "Shape"
  ),
  difficulty = c(
    rep("Null", 3L),
    "Hard", "Easy", "Hard", "Easy", "Hard", "Easy"
  ),
  effect = c(
    NA_real_, NA_real_, NA_real_,
    0.35, 0.75,
    1.25, 1.75,
    0.60, 0.90
  ),
  label = c(
    "Gaussian",
    "Standardized Student t(5)",
    "Symmetric bimodal mixture",
    "Location: shift = 0.35",
    "Location: shift = 0.75",
    "Scale: SD = 1.25",
    "Scale: SD = 1.75",
    "Shape: mixture separation = 0.60",
    "Shape: mixture separation = 0.90"
  ),
  stringsAsFactors = FALSE
)

# Fixed random frequencies make the finite-feature test exactly reproducible.
set.seed(MASTER_SEED + 1L)
RFF_BASE_FREQUENCIES <- stats::rnorm(N_FREQUENCIES)

# =============================================================================
# Data-generating mechanisms in Aitchison coordinates
# =============================================================================

# With the orthonormal ilr coordinate used here,
#   a = log(theta_1 / theta_2) / sqrt(2),
# and theta_1 = logistic(sqrt(2) * a). Every real a therefore corresponds to
# a valid angular observation in the open simplex.
aitchison_to_simplex <- function(a) {
  theta1 <- stats::plogis(sqrt(2) * a)
  cbind(theta1 = theta1, theta2 = 1 - theta1)
}

draw_aitchison_sample <- function(n, scenario, altered_group) {
  family <- scenario$family[[1L]]
  truth <- scenario$truth[[1L]]
  effect <- scenario$effect[[1L]]

  if (truth == "Null") {
    if (family == "Gaussian") {
      return(stats::rnorm(n))
    }

    if (family == "Student t") {
      # A t_5 variable has variance 5 / 3.
      return(stats::rt(n, df = 5) / sqrt(5 / 3))
    }

    if (family == "Bimodal") {
      component <- sample(c(-1, 1), n, replace = TRUE)
      mu <- 0.80
      component_sd <- sqrt(1 - mu^2)
      return(component * mu + stats::rnorm(n, sd = component_sd))
    }
  }

  # Under every power scenario, the unaltered distributions are N(0, 1).
  if (!altered_group) {
    return(stats::rnorm(n))
  }

  if (family == "Location") {
    return(stats::rnorm(n, mean = effect, sd = 1))
  }

  if (family == "Scale") {
    return(stats::rnorm(n, mean = 0, sd = effect))
  }

  if (family == "Shape") {
    component <- sample(c(-1, 1), n, replace = TRUE)
    component_sd <- sqrt(1 - effect^2)
    return(component * effect + stats::rnorm(n, sd = component_sd))
  }

  stop("Unknown simulation scenario.", call. = FALSE)
}

# =============================================================================
# Kernel bandwidth and weighted chi-squared calibration
# =============================================================================

median_pair_bandwidth <- function(x, n_pairs) {
  n <- length(x)

  if (n < 2L) {
    return(1)
  }

  first <- sample.int(n, n_pairs, replace = TRUE)
  second <- sample.int(n, n_pairs, replace = TRUE)
  different <- first != second

  distances <- abs(x[first[different]] - x[second[different]])
  distances <- distances[is.finite(distances) & distances > 0]

  if (length(distances) == 0L) {
    return(1)
  }

  sigma <- stats::median(distances)

  if (!is.finite(sigma) || sigma <= 0) {
    sigma <- stats::sd(x)
  }

  if (!is.finite(sigma) || sigma <= 0) {
    sigma <- 1
  }

  sigma
}

three_cumulant_p_value <- function(statistic, eigenvalues, df) {
  kappa1 <- df * sum(eigenvalues)
  kappa2 <- 2 * df * sum(eigenvalues^2)
  kappa3 <- 8 * df * sum(eigenvalues^3)

  if (!is.finite(kappa3) || kappa3 <= 0 || kappa2 <= 0) {
    return(NA_real_)
  }

  scale <- kappa3 / (4 * kappa2)
  degrees <- 8 * kappa2^3 / kappa3^2
  shift <- kappa1 - scale * degrees

  if (statistic <= shift) {
    return(1)
  }

  stats::pchisq(
    (statistic - shift) / scale,
    df = degrees,
    lower.tail = FALSE
  )
}

weighted_chisq_p_value <- function(statistic, eigenvalues, df) {
  eigenvalues <- eigenvalues[is.finite(eigenvalues) & eigenvalues > 0]

  if (length(eigenvalues) == 0L) {
    return(list(p_value = NA_real_, method = "no-positive-eigenvalue"))
  }

  davies_result <- tryCatch(
    CompQuadForm::davies(
      q = statistic,
      lambda = eigenvalues,
      h = rep.int(df, length(eigenvalues)),
      delta = rep.int(0, length(eigenvalues)),
      sigma = 0,
      lim = 10000,
      acc = 1e-6
    ),
    error = function(e) NULL
  )

  if (!is.null(davies_result) &&
      is.finite(davies_result$Qq) &&
      davies_result$Qq >= 0 &&
      davies_result$Qq <= 1 &&
      identical(as.integer(davies_result$ifault), 0L)) {
    return(list(
      p_value = davies_result$Qq,
      method = "Davies"
    ))
  }

  fallback <- three_cumulant_p_value(statistic, eigenvalues, df)

  list(
    p_value = fallback,
    method = "three-cumulant fallback"
  )
}

retain_positive_eigenvalues <- function(eigenvalues) {
  eigenvalues <- pmax(eigenvalues, 0)
  largest <- max(eigenvalues, 0)

  if (largest <= 0) {
    return(numeric(0))
  }

  eigenvalues[eigenvalues > MIN_EIGEN_REL * largest]
}

# =============================================================================
# MMD test: random-feature and exact implementations
# =============================================================================

rff_feature_matrix <- function(x, sigma) {
  frequencies <- RFF_BASE_FREQUENCIES / sigma
  angles <- outer(x, frequencies, `*`)

  cbind(cos(angles), sin(angles)) / sqrt(N_FREQUENCIES)
}

mmd_test_rff <- function(samples, sigma) {
  sample_sizes <- vapply(samples, length, integer(1))
  group <- rep.int(seq_along(samples), sample_sizes)
  x <- unlist(samples, use.names = FALSE)
  z <- rff_feature_matrix(x, sigma)

  group_means <- rowsum(z, group = group, reorder = FALSE) /
    as.numeric(sample_sizes)
  pooled_mean <- colMeans(z)

  centered_group_means <- sweep(
    group_means,
    MARGIN = 2L,
    STATS = pooled_mean,
    FUN = "-"
  )

  statistic <- sum(
    sample_sizes * rowSums(centered_group_means^2)
  )

  centered_features <- sweep(z, 2L, colMeans(z), FUN = "-")
  feature_covariance <- crossprod(centered_features) / nrow(z)
  eigenvalues <- eigen(
    feature_covariance,
    symmetric = TRUE,
    only.values = TRUE
  )$values
  eigenvalues <- retain_positive_eigenvalues(eigenvalues)

  calibration <- weighted_chisq_p_value(
    statistic = statistic,
    eigenvalues = eigenvalues,
    df = length(samples) - 1L
  )

  list(
    statistic = statistic,
    p_value = calibration$p_value,
    calibration = calibration$method,
    n_eigenvalues = length(eigenvalues)
  )
}

mmd_test_exact <- function(samples, sigma) {
  sample_sizes <- vapply(samples, length, integer(1))
  group <- rep.int(seq_along(samples), sample_sizes)
  x <- unlist(samples, use.names = FALSE)
  n <- length(x)

  squared_distances <- outer(x, x, function(a, b) (a - b)^2)
  gram <- exp(-squared_distances / (2 * sigma^2))

  within_terms <- vapply(seq_along(samples), function(index) {
    positions <- which(group == index)
    sum(gram[positions, positions, drop = FALSE]) / sample_sizes[index]
  }, numeric(1))

  statistic <- sum(within_terms) - sum(gram) / n

  row_means <- rowMeans(gram)
  grand_mean <- mean(gram)
  centered_gram <- sweep(gram, 1L, row_means, FUN = "-")
  centered_gram <- sweep(centered_gram, 2L, row_means, FUN = "-")
  centered_gram <- centered_gram + grand_mean

  eigenvalues <- eigen(
    centered_gram / n,
    symmetric = TRUE,
    only.values = TRUE
  )$values
  eigenvalues <- retain_positive_eigenvalues(eigenvalues)

  calibration <- weighted_chisq_p_value(
    statistic = statistic,
    eigenvalues = eigenvalues,
    df = length(samples) - 1L
  )

  list(
    statistic = statistic,
    p_value = calibration$p_value,
    calibration = calibration$method,
    n_eigenvalues = length(eigenvalues)
  )
}

mmd_homogeneity_test <- function(samples, sigma) {
  if (KERNEL_IMPLEMENTATION == "rff") {
    mmd_test_rff(samples, sigma)
  } else {
    mmd_test_exact(samples, sigma)
  }
}

# =============================================================================
# One Monte Carlo replication
# =============================================================================

run_one_task <- function(task) {
  start_time <- proc.time()[[3L]]
  set.seed(task$seed[[1L]])

  scenario <- SCENARIOS[
    match(task$scenario_id[[1L]], SCENARIOS$scenario_id),
    ,
    drop = FALSE
  ]

  total_size <- task$total_sample_size[[1L]]
  train_size <- floor(TRAIN_FRACTION * total_size)
  validation_size <- total_size - train_size

  altered_indices <- if (scenario$truth[[1L]] == "Alternative") {
    tail(seq_len(N_GROUPS), N_ALTERNATIVE_GROUPS)
  } else {
    integer(0)
  }

  training_samples <- vector("list", N_GROUPS)
  validation_samples <- vector("list", N_GROUPS)

  for (group_index in seq_len(N_GROUPS)) {
    altered <- group_index %in% altered_indices

    training_samples[[group_index]] <- draw_aitchison_sample(
      train_size,
      scenario,
      altered
    )

    validation_samples[[group_index]] <- draw_aitchison_sample(
      validation_size,
      scenario,
      altered
    )
  }

  sigma <- median_pair_bandwidth(
    unlist(training_samples, use.names = FALSE),
    N_BANDWIDTH_PAIRS
  )

  test_result <- mmd_homogeneity_test(validation_samples, sigma)

  data.frame(
    task_id = task$task_id[[1L]],
    replication = task$replication[[1L]],
    scenario_id = scenario$scenario_id,
    truth = scenario$truth,
    family = scenario$family,
    difficulty = scenario$difficulty,
    scenario_label = scenario$label,
    effect = scenario$effect,
    total_sample_size = total_size,
    train_size = train_size,
    validation_size = validation_size,
    n_groups = N_GROUPS,
    n_alternative_groups = length(altered_indices),
    bandwidth = sigma,
    statistic = test_result$statistic,
    p_value = test_result$p_value,
    rejected = is.finite(test_result$p_value) &&
      test_result$p_value <= ALPHA,
    calibration = test_result$calibration,
    n_positive_eigenvalues = test_result$n_eigenvalues,
    runtime_seconds = proc.time()[[3L]] - start_time,
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# Summaries and figures
# =============================================================================

binomial_interval <- function(successes, trials, confidence = 0.95) {
  if (trials == 0L) {
    return(c(NA_real_, NA_real_))
  }

  z <- stats::qnorm(1 - (1 - confidence) / 2)
  estimate <- successes / trials
  denominator <- 1 + z^2 / trials
  center <- (estimate + z^2 / (2 * trials)) / denominator
  half_width <- z * sqrt(
    estimate * (1 - estimate) / trials + z^2 / (4 * trials^2)
  ) / denominator

  c(max(0, center - half_width), min(1, center + half_width))
}

summarise_rejection_rates <- function(results) {
  grouping <- interaction(
    results$scenario_id,
    results$total_sample_size,
    drop = TRUE
  )

  summaries <- lapply(split(results, grouping), function(part) {
    valid <- is.finite(part$p_value)
    n_valid <- sum(valid)
    n_rejected <- sum(part$rejected[valid])
    interval <- binomial_interval(n_rejected, n_valid)

    data.frame(
      scenario_id = part$scenario_id[[1L]],
      truth = part$truth[[1L]],
      family = part$family[[1L]],
      difficulty = part$difficulty[[1L]],
      scenario_label = part$scenario_label[[1L]],
      effect = part$effect[[1L]],
      total_sample_size = part$total_sample_size[[1L]],
      validation_size = part$validation_size[[1L]],
      n_replications = nrow(part),
      n_valid = n_valid,
      n_rejected = n_rejected,
      rejection_rate = n_rejected / n_valid,
      ci_lower = interval[[1L]],
      ci_upper = interval[[2L]],
      mean_p_value = mean(part$p_value[valid]),
      median_runtime_seconds = stats::median(part$runtime_seconds),
      fallback_rate = mean(
        part$calibration != "Davies"
      ),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, summaries)
}

make_figures <- function(results, summary_results, figure_dir) {
  ggplot2 <- asNamespace("ggplot2")

  size_summary <- summary_results[summary_results$truth == "Null", ]
  power_summary <- summary_results[summary_results$truth == "Alternative", ]

  size_summary$sample_label <- factor(
    paste0("m = ", size_summary$total_sample_size),
    levels = paste0("m = ", SAMPLE_SIZES)
  )

  expected_lower <- stats::qbinom(
    0.025,
    size = N_REPLICATIONS,
    prob = ALPHA
  ) / N_REPLICATIONS
  expected_upper <- stats::qbinom(
    0.975,
    size = N_REPLICATIONS,
    prob = ALPHA
  ) / N_REPLICATIONS

  p_size <- ggplot2$ggplot(
    size_summary,
    ggplot2$aes(
      x = sample_label,
      y = rejection_rate,
      colour = scenario_label,
      group = scenario_label
    )
  ) +
    ggplot2$annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = expected_lower,
      ymax = expected_upper,
      fill = "grey85",
      alpha = 0.5
    ) +
    ggplot2$geom_hline(
      yintercept = ALPHA,
      linetype = "dashed",
      colour = "grey25"
    ) +
    ggplot2$geom_errorbar(
      ggplot2$aes(ymin = ci_lower, ymax = ci_upper),
      width = 0.08,
      linewidth = 0.55,
      position = ggplot2$position_dodge(width = 0.18)
    ) +
    ggplot2$geom_point(
      size = 2.8,
      position = ggplot2$position_dodge(width = 0.18)
    ) +
    ggplot2$scale_y_continuous(
      limits = c(0, max(0.12, size_summary$ci_upper, na.rm = TRUE)),
      breaks = seq(0, 0.15, by = 0.025)
    ) +
    ggplot2$labs(
      x = "Retained angular observations per entity before splitting",
      y = "Empirical rejection probability",
      colour = "Common distribution",
      title = "Type I error of the asymptotic MMD homogeneity test",
      subtitle = paste0(
        "Nominal level = ", ALPHA,
        "; bars are 95% Wilson intervals"
      )
    ) +
    ggplot2$theme_bw(base_size = 13) +
    ggplot2$theme(
      legend.position = "bottom",
      plot.title = ggplot2$element_text(face = "bold")
    )

  ggplot2$ggsave(
    filename = file.path(figure_dir, "type1_error.pdf"),
    plot = p_size,
    width = 8.5,
    height = 5.5,
    units = "in"
  )

  ggplot2$ggsave(
    filename = file.path(figure_dir, "type1_error.png"),
    plot = p_size,
    width = 8.5,
    height = 5.5,
    units = "in",
    dpi = 320
  )

  power_summary$sample_label <- factor(
    paste0("m = ", power_summary$total_sample_size),
    levels = paste0("m = ", SAMPLE_SIZES)
  )
  power_summary$difficulty <- factor(
    power_summary$difficulty,
    levels = c("Hard", "Easy")
  )

  p_power <- ggplot2$ggplot(
    power_summary,
    ggplot2$aes(
      x = sample_label,
      y = rejection_rate,
      colour = difficulty,
      group = difficulty
    )
  ) +
    ggplot2$geom_errorbar(
      ggplot2$aes(ymin = ci_lower, ymax = ci_upper),
      width = 0.08,
      linewidth = 0.55,
      position = ggplot2$position_dodge(width = 0.18)
    ) +
    ggplot2$geom_line(
      linewidth = 0.75,
      position = ggplot2$position_dodge(width = 0.18)
    ) +
    ggplot2$geom_point(
      size = 2.8,
      position = ggplot2$position_dodge(width = 0.18)
    ) +
    ggplot2$facet_wrap(~family, nrow = 1L) +
    ggplot2$scale_colour_manual(
      values = c("Hard" = "#0072B2", "Easy" = "#D55E00")
    ) +
    ggplot2$scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2)
    ) +
    ggplot2$labs(
      x = "Retained angular observations per entity before splitting",
      y = "Empirical power",
      colour = "Separation",
      title = "Power of the asymptotic MMD homogeneity test",
      subtitle = "One of three angular distributions differs"
    ) +
    ggplot2$theme_bw(base_size = 13) +
    ggplot2$theme(
      legend.position = "bottom",
      plot.title = ggplot2$element_text(face = "bold"),
      strip.text = ggplot2$element_text(face = "bold")
    )

  ggplot2$ggsave(
    filename = file.path(figure_dir, "power.pdf"),
    plot = p_power,
    width = 10,
    height = 5.2,
    units = "in"
  )

  ggplot2$ggsave(
    filename = file.path(figure_dir, "power.png"),
    plot = p_power,
    width = 10,
    height = 5.2,
    units = "in",
    dpi = 320
  )

  null_results <- results[results$truth == "Null", ]
  null_results$sample_label <- factor(
    paste0("m = ", null_results$total_sample_size),
    levels = paste0("m = ", SAMPLE_SIZES)
  )

  p_histogram <- ggplot2$ggplot(
    null_results,
    ggplot2$aes(x = p_value)
  ) +
    ggplot2$geom_histogram(
      bins = 20L,
      boundary = 0,
      colour = "white",
      fill = "#174A7E"
    ) +
    ggplot2$facet_grid(scenario_label ~ sample_label, scales = "free_y") +
    ggplot2$scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2)
    ) +
    ggplot2$labs(
      x = "Asymptotic p-value",
      y = "Frequency",
      title = "Null p-value distributions"
    ) +
    ggplot2$theme_bw(base_size = 12) +
    ggplot2$theme(
      plot.title = ggplot2$element_text(face = "bold"),
      strip.text = ggplot2$element_text(face = "bold")
    )

  ggplot2$ggsave(
    filename = file.path(figure_dir, "null_pvalue_histograms.pdf"),
    plot = p_histogram,
    width = 8.5,
    height = 8,
    units = "in"
  )

  invisible(list(size = p_size, power = p_power, histogram = p_histogram))
}

# =============================================================================
# Checkpoint helpers
# =============================================================================

atomic_save_rds <- function(object, path) {
  temporary_path <- paste0(path, ".tmp")
  saveRDS(object, temporary_path)

  if (file.exists(path)) {
    unlink(path)
  }

  if (!file.rename(temporary_path, path)) {
    stop("Could not create checkpoint: ", path, call. = FALSE)
  }
}

settings_object <- list(
  master_seed = MASTER_SEED,
  sample_sizes = SAMPLE_SIZES,
  train_fraction = TRAIN_FRACTION,
  n_groups = N_GROUPS,
  n_alternative_groups = N_ALTERNATIVE_GROUPS,
  n_replications = N_REPLICATIONS,
  alpha = ALPHA,
  kernel_implementation = KERNEL_IMPLEMENTATION,
  n_frequencies = N_FREQUENCIES,
  rff_base_frequencies = RFF_BASE_FREQUENCIES,
  n_bandwidth_pairs = N_BANDWIDTH_PAIRS,
  min_eigen_rel = MIN_EIGEN_REL,
  scenarios = SCENARIOS
)

# =============================================================================
# Main execution
# =============================================================================

main <- function() {
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  raw_dir <- file.path(OUTPUT_DIR, "raw")
  summary_dir <- file.path(OUTPUT_DIR, "summaries")
  figure_dir <- file.path(OUTPUT_DIR, "figures")
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  settings_path <- file.path(OUTPUT_DIR, "settings.rds")

  if (file.exists(settings_path)) {
    previous_settings <- readRDS(settings_path)

    if (!identical(previous_settings, settings_object)) {
      stop(
        "Existing results were produced with different settings. ",
        "Change OUTPUT_DIR or remove the old output directory.",
        call. = FALSE
      )
    }
  } else {
    saveRDS(settings_object, settings_path)
  }

  tasks <- expand.grid(
    replication = seq_len(N_REPLICATIONS),
    total_sample_size = SAMPLE_SIZES,
    scenario_id = SCENARIOS$scenario_id,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  tasks$task_id <- seq_len(nrow(tasks))
  tasks$seed <- MASTER_SEED + tasks$task_id
  tasks <- tasks[
    ,
    c(
      "task_id", "seed", "replication",
      "total_sample_size", "scenario_id"
    )
  ]

  checkpoint_path <- file.path(raw_dir, "simulation_results.rds")
  csv_path <- file.path(raw_dir, "simulation_results.csv")

  if (RESUME && file.exists(checkpoint_path)) {
    results <- readRDS(checkpoint_path)
    completed_ids <- results$task_id
  } else {
    results <- NULL
    completed_ids <- integer(0)
  }

  pending <- tasks[!tasks$task_id %in% completed_ids, , drop = FALSE]

  message("Asymptotic MMD simulation for p = 2")
  message("  implementation: ", KERNEL_IMPLEMENTATION)
  message("  entities per homogeneity test: ", N_GROUPS)
  message("  repetitions per scenario and sample size: ", N_REPLICATIONS)
  message("  completed tasks: ", length(completed_ids))
  message("  pending tasks: ", nrow(pending))
  message("  workers: ", min(N_WORKERS, max(1L, nrow(pending))))

  cluster <- NULL

  if (nrow(pending) > 0L && N_WORKERS > 1L) {
    cluster <- parallel::makeCluster(min(N_WORKERS, nrow(pending)))

    export_names <- c(
      "SCENARIOS", "TRAIN_FRACTION", "N_GROUPS",
      "N_ALTERNATIVE_GROUPS", "N_BANDWIDTH_PAIRS",
      "KERNEL_IMPLEMENTATION", "N_FREQUENCIES",
      "RFF_BASE_FREQUENCIES", "MIN_EIGEN_REL", "ALPHA",
      "draw_aitchison_sample", "median_pair_bandwidth",
      "three_cumulant_p_value", "weighted_chisq_p_value",
      "retain_positive_eigenvalues", "rff_feature_matrix",
      "mmd_test_rff", "mmd_test_exact", "mmd_homogeneity_test",
      "run_one_task"
    )

    parallel::clusterExport(
      cluster,
      varlist = export_names,
      envir = .GlobalEnv
    )
  }

  if (nrow(pending) > 0L) {
    progress <- utils::txtProgressBar(
      min = 0,
      max = nrow(pending),
      style = 3
    )
    completed_now <- 0L

    batch_starts <- seq.int(1L, nrow(pending), by = BATCH_SIZE)

    for (batch_start in batch_starts) {
      batch_end <- min(batch_start + BATCH_SIZE - 1L, nrow(pending))
      batch <- pending[batch_start:batch_end, , drop = FALSE]
      task_list <- split(batch, seq_len(nrow(batch)))

      batch_results <- if (is.null(cluster)) {
        lapply(task_list, run_one_task)
      } else {
        parallel::parLapplyLB(cluster, task_list, run_one_task)
      }

      batch_results <- do.call(rbind, batch_results)
      results <- if (is.null(results)) {
        batch_results
      } else {
        rbind(results, batch_results)
      }
      results <- results[order(results$task_id), , drop = FALSE]

      atomic_save_rds(results, checkpoint_path)
      utils::write.csv(results, csv_path, row.names = FALSE)

      completed_now <- completed_now + nrow(batch)
      utils::setTxtProgressBar(progress, completed_now)
    }

    close(progress)
  }

  if (!is.null(cluster)) {
    parallel::stopCluster(cluster)
  }

  if (is.null(results) || nrow(results) == 0L) {
    stop("No simulation results were produced.", call. = FALSE)
  }

  summary_results <- summarise_rejection_rates(results)
  size_summary <- summary_results[summary_results$truth == "Null", ]
  power_summary <- summary_results[summary_results$truth == "Alternative", ]

  utils::write.csv(
    summary_results,
    file.path(summary_dir, "rejection_rate_summary.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    size_summary,
    file.path(summary_dir, "type1_error_summary.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    power_summary,
    file.path(summary_dir, "power_summary.csv"),
    row.names = FALSE
  )

  make_figures(results, summary_results, figure_dir)

  capture.output(
    sessionInfo(),
    file = file.path(OUTPUT_DIR, "session_info.txt")
  )

  report_lines <- c(
    "Asymptotic MMD homogeneity test: p = 2",
    "",
    paste("Kernel implementation:", KERNEL_IMPLEMENTATION),
    paste("Number of frequencies:", N_FREQUENCIES),
    paste("Number of resulting RFF features:", 2 * N_FREQUENCIES),
    paste("Entities per test:", N_GROUPS),
    paste("Nominal level:", ALPHA),
    paste("Replications per setting:", N_REPLICATIONS),
    paste("Sample sizes before splitting:", paste(SAMPLE_SIZES, collapse = ", ")),
    paste("Train fraction:", TRAIN_FRACTION),
    "",
    "Main outputs:",
    "  raw/simulation_results.rds",
    "  raw/simulation_results.csv",
    "  summaries/type1_error_summary.csv",
    "  summaries/power_summary.csv",
    "  figures/type1_error.pdf",
    "  figures/power.pdf",
    "  figures/null_pvalue_histograms.pdf",
    "",
    paste(
      "Davies fallback proportion:",
      mean(results$calibration != "Davies")
    )
  )

  writeLines(
    report_lines,
    con = file.path(OUTPUT_DIR, "simulation_report.txt")
  )

  message("")
  message("Simulation complete. Results are in: ", OUTPUT_DIR)
  message("")
  message("Estimated Type I error:")
  print(
    size_summary[
      ,
      c(
        "scenario_label", "total_sample_size",
        "rejection_rate", "ci_lower", "ci_upper"
      )
    ],
    row.names = FALSE
  )

  message("")
  message("Estimated power:")
  print(
    power_summary[
      ,
      c(
        "scenario_label", "total_sample_size",
        "rejection_rate", "ci_lower", "ci_upper"
      )
    ],
    row.names = FALSE
  )

  invisible(list(raw = results, summary = summary_results))
}

simulation_results <- main()

