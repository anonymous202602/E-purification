
## =========================================================
## E-value + purification-adjustment DIF simulation
## Main study script
## =========================================================
## Design target:
## - Reduced Hladka-inspired fully crossed design
## - Sample size per group: 1000, 2000, 3000，4000
## - Test length: 40, 80
## - Focal ability distribution: no impact, mean impact
## - Local dependence: none, high testlet dependence
## - DIF proportion: 0%, 15%, 30%
## - DIF type: uniform, nonuniform
## - DIF size: 0.4, 0.8
##
## Evidence construction:
## - p-values: full-sample logistic-regression LRT DIF test
## - e-values: split likelihood-ratio e-values, multisplit 50/50 with B = 2 by default
## - correction: BH for p-values, eBH for e-values
## - E-combination: arithmetic mean of adjacent-run e-values
##
## Note:
## This is a clean main-study version. It deliberately uses only one e-value
## construction method: split LR e-values with a 50/50 split and B = 1.
## =========================================================


## -------------------------
## User settings
## -------------------------
out_dir <- "output_sim_purification_evalue3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

base_seed <- 20260609
n_reps_default <- 100      # use 10 or 20 for pilot debugging, then 100 for final
alpha_default <- 0.05
max_iter_default <- 50
min_anchor_items_default <- 5
save_item_flags <- FALSE    # TRUE produces larger files but helps debugging

## Main design factors
sample_sizes_per_group <- c(1000, 2000, 3000, 4000)
test_lengths <- c(40, 80)
ability_impact_levels <- c("no_impact", "mean_impact")
local_dependence_levels <- c("none", "high")
dif_prop_levels <- c(0.00, 0.15, 0.30)
dif_type_levels <- c("uniform", "nonuniform")
dif_size_levels <- c(0.40, 0.80)

## Data generation settings
focal_mean_impact <- -0.50
n_testlets_default <- 4
high_testlet_sd <- 1.00
no_testlet_sd <- 0.00

## e-value settings
split_prop_default <- 0.50
B_splits_default <- 2
max_evalue_default <- 1e6

## DIF detection setting
## omnibus = tests uniform + nonuniform DIF together via group and theta-by-group terms
## uniform = tests only group main effect
lr_test_type_default <- "omnibus"

## Strategy set.
## The theoretically clean main comparison does NOT pair BH with E-combination,
## because E-combination is defined on e-values. This gives 6 main strategies.
## If you insist on an 8-cell factorial table, add BH + E-combination only as
## an exploratory/sensitivity condition after deciding a valid p-value combination rule.
build_strategy_table <- function() {
  data.frame(
    strategy_id = c(
      "simple_BH_standard",
      "iterative_BH_standard",
      "simple_eBH_standard",
      "iterative_eBH_standard",
      "simple_eBH_Ecomb",
      "iterative_eBH_Ecomb"
    ),
    workflow = c(
      "simple", "iterative",
      "simple", "iterative",
      "simple", "iterative"
    ),
    correction = c(
      "BH", "BH",
      "eBH", "eBH",
      "eBH", "eBH"
    ),
    evidence_logic = c(
      "standard", "standard",
      "standard", "standard",
      "Ecomb", "Ecomb"
    ),
    stringsAsFactors = FALSE
  )
}

strategies <- build_strategy_table()
write.csv(strategies, file.path(out_dir, "strategy_map.csv"), row.names = FALSE)

## =========================================================
## Utility functions
## =========================================================

inv_logit <- function(x) {
  1 / (1 + exp(-x))
}

clip_prob <- function(p, eps = 1e-8) {
  pmin(pmax(p, eps), 1 - eps)
}

scale_safe <- function(x) {
  sx <- stats::sd(x, na.rm = TRUE)
  mx <- mean(x, na.rm = TRUE)
  if (!is.finite(sx) || sx < 1e-10) return(rep(0, length(x)))
  as.numeric((x - mx) / sx)
}

safe_div <- function(num, den) {
  if (!is.finite(den) || den <= 0) return(NA_real_)
  num / den
}

make_testlet_id <- function(I, n_testlets = 4) {
  rep(seq_len(n_testlets), length.out = I)
}

## Truncated normal by rejection sampling. Good enough for item parameters here.
rtruncnorm_simple <- function(n, mean = 0, sd = 1, lower = -Inf, upper = Inf) {
  out <- rep(NA_real_, n)
  remaining <- seq_len(n)
  while (length(remaining) > 0) {
    cand <- stats::rnorm(length(remaining) * 2, mean = mean, sd = sd)
    cand <- cand[cand >= lower & cand <= upper]
    if (length(cand) > 0) {
      fill_n <- min(length(remaining), length(cand))
      out[remaining[seq_len(fill_n)]] <- cand[seq_len(fill_n)]
      remaining <- remaining[-seq_len(fill_n)]
    }
  }
  out
}

## =========================================================
## Data generation
## =========================================================

simulate_dif_dataset <- function(
    I,
    n_per_group,
    ability_impact = c("no_impact", "mean_impact"),
    local_dependence = c("none", "high"),
    dif_prop = 0,
    dif_type = c("none", "uniform", "nonuniform"),
    dif_size = 0,
    focal_mean_impact = -0.50,
    n_testlets = 4,
    high_testlet_sd = 1.00,
    no_testlet_sd = 0.00,
    dif_direction = c("balanced", "same"),
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  ability_impact <- match.arg(ability_impact)
  local_dependence <- match.arg(local_dependence)
  dif_type <- match.arg(dif_type)
  dif_direction <- match.arg(dif_direction)
  
  N <- 2 * n_per_group
  group <- factor(rep(c("R", "F"), each = n_per_group), levels = c("R", "F"))
  
  theta_R <- stats::rnorm(n_per_group, mean = 0, sd = 1)
  theta_F_mu <- if (ability_impact == "mean_impact") focal_mean_impact else 0
  theta_F <- stats::rnorm(n_per_group, mean = theta_F_mu, sd = 1)
  theta <- c(theta_R, theta_F)
  
  ## Hladka-inspired binary IRT data generation:
  ## moderately heterogeneous item discriminations and centered item difficulties.
  a <- exp(rtruncnorm_simple(I, mean = 0.00, sd = 0.30, lower = -0.70, upper = 0.70))
  b <- rtruncnorm_simple(I, mean = 0.00, sd = 1.00, lower = -2.50, upper = 2.50)
  
  dif_truth <- rep(FALSE, I)
  dif_items <- integer(0)
  dif_sign <- rep(0, I)
  
  if (dif_prop > 0 && dif_type != "none") {
    n_dif <- max(1, round(I * dif_prop))
    dif_items <- sort(sample(seq_len(I), n_dif, replace = FALSE))
    dif_truth[dif_items] <- TRUE
    
    if (dif_direction == "balanced") {
      signs <- rep(c(1, -1), length.out = n_dif)
      signs <- sample(signs, length(signs), replace = FALSE)
    } else {
      signs <- rep(1, n_dif)
    }
    dif_sign[dif_items] <- signs
  }
  
  a_F <- a
  b_F <- b
  
  if (length(dif_items) > 0 && dif_type == "uniform") {
    ## Uniform DIF as focal-group difficulty shift.
    ## Positive sign makes the item harder for focal examinees; negative sign easier.
    b_F[dif_items] <- b[dif_items] + dif_sign[dif_items] * dif_size
  }
  
  if (length(dif_items) > 0 && dif_type == "nonuniform") {
    ## Nonuniform DIF as focal-group discrimination shift on the log-a scale.
    ## exp(+0.4) and exp(+0.8) create interpretable slope-ratio changes.
    a_F[dif_items] <- a[dif_items] * exp(dif_sign[dif_items] * dif_size)
  }
  
  testlet_id <- make_testlet_id(I, n_testlets = n_testlets)
  testlet_sd <- if (local_dependence == "high") high_testlet_sd else no_testlet_sd
  testlet_effects <- matrix(
    stats::rnorm(N * n_testlets, mean = 0, sd = testlet_sd),
    nrow = N,
    ncol = n_testlets
  )
  
  resp <- matrix(NA_integer_, nrow = N, ncol = I)
  for (j in seq_len(I)) {
    t_j <- testlet_id[j]
    eta_R <- a[j] * (theta[1:n_per_group] - b[j]) + testlet_effects[1:n_per_group, t_j]
    eta_F <- a_F[j] * (theta[(n_per_group + 1):N] - b_F[j]) +
      testlet_effects[(n_per_group + 1):N, t_j]
    p <- inv_logit(c(eta_R, eta_F))
    resp[, j] <- stats::rbinom(N, size = 1, prob = p)
  }
  
  colnames(resp) <- paste0("Item", seq_len(I))
  
  list(
    resp = resp,
    group = group,
    theta_true = theta,
    item_par = data.frame(
      item = seq_len(I),
      a_ref = a,
      b_ref = b,
      a_foc = a_F,
      b_foc = b_F,
      testlet_id = testlet_id,
      is_dif = dif_truth,
      dif_sign = dif_sign
    ),
    dif_truth = dif_truth,
    dif_items = dif_items
  )
}

## =========================================================
## Matching variable / anchor handling
## =========================================================

compute_matching_score <- function(resp, anchor_idx, target_j = NULL, min_anchor_items = 5) {
  I <- ncol(resp)
  anchor_idx <- sort(unique(anchor_idx))
  anchor_idx <- anchor_idx[anchor_idx >= 1 & anchor_idx <= I]
  
  cand <- anchor_idx
  if (!is.null(target_j) && target_j %in% cand && length(cand) > 1) {
    cand <- setdiff(cand, target_j)
  }
  
  ## Fallback if purification becomes too aggressive.
  if (length(cand) < min_anchor_items) {
    cand <- seq_len(I)
    if (!is.null(target_j) && length(cand) > 1) cand <- setdiff(cand, target_j)
  }
  
  score <- rowSums(resp[, cand, drop = FALSE], na.rm = TRUE)
  scale_safe(score)
}

## =========================================================
## Logistic-regression p-values
## =========================================================

fit_glm_safely <- function(formula, data) {
  out <- try(
    suppressWarnings(
      stats::glm(
        formula = formula,
        data = data,
        family = stats::binomial(),
        control = stats::glm.control(maxit = 80)
      )
    ),
    silent = TRUE
  )
  if (inherits(out, "try-error")) return(NULL)
  out
}

lr_pvalue_one_item <- function(y, theta, group, test_type = c("omnibus", "uniform")) {
  test_type <- match.arg(test_type)
  
  if (length(unique(y)) < 2) return(1)
  
  dat <- data.frame(
    y = as.integer(y),
    theta = as.numeric(theta),
    group_num = as.integer(group == "F")
  )
  
  fit0 <- fit_glm_safely(y ~ theta, dat)
  if (is.null(fit0)) return(1)
  
  if (test_type == "uniform") {
    fit1 <- fit_glm_safely(y ~ theta + group_num, dat)
  } else {
    fit1 <- fit_glm_safely(y ~ theta * group_num, dat)
  }
  if (is.null(fit1)) return(1)
  
  ll0 <- as.numeric(stats::logLik(fit0))
  ll1 <- as.numeric(stats::logLik(fit1))
  if (!is.finite(ll0) || !is.finite(ll1)) return(1)
  
  stat <- max(0, 2 * (ll1 - ll0))
  df_diff <- if (test_type == "uniform") 1 else 2
  p <- stats::pchisq(stat, df = df_diff, lower.tail = FALSE)
  if (!is.finite(p)) p <- 1
  pmin(pmax(p, 0), 1)
}

get_pvals_lr <- function(resp, group, anchor_idx, test_type = "omnibus", min_anchor_items = 5) {
  I <- ncol(resp)
  pvals <- rep(1, I)
  for (j in seq_len(I)) {
    theta_hat <- compute_matching_score(
      resp = resp,
      anchor_idx = anchor_idx,
      target_j = j,
      min_anchor_items = min_anchor_items
    )
    pvals[j] <- lr_pvalue_one_item(resp[, j], theta_hat, group, test_type = test_type)
  }
  names(pvals) <- colnames(resp)
  pvals
}

## =========================================================
## Split likelihood-ratio e-values
## =========================================================

make_stratified_split <- function(group, split_prop = 0.5) {
  idx_by_group <- split(seq_along(group), group)
  train_idx <- unlist(lapply(idx_by_group, function(ix) {
    n_train <- max(1, floor(length(ix) * split_prop))
    sample(ix, size = n_train, replace = FALSE)
  }))
  train_idx <- sort(as.integer(train_idx))
  test_idx <- setdiff(seq_along(group), train_idx)
  list(train = train_idx, test = test_idx)
}

loglik_bernoulli <- function(y, p) {
  p <- clip_prob(p)
  sum(stats::dbinom(as.integer(y), size = 1, prob = p, log = TRUE))
}

split_lr_evalue_one_item <- function(y, theta, group, train_idx, test_idx,
                                     test_type = c("omnibus", "uniform"),
                                     max_evalue = 1e6) {
  test_type <- match.arg(test_type)
  
  if (length(unique(y[train_idx])) < 2 || length(unique(y[test_idx])) < 2) return(1)
  
  dat <- data.frame(
    y = as.integer(y),
    theta = as.numeric(theta),
    group_num = as.integer(group == "F")
  )
  
  dat_train <- dat[train_idx, , drop = FALSE]
  dat_test <- dat[test_idx, , drop = FALSE]
  
  fit0 <- fit_glm_safely(y ~ theta, dat_train)
  if (is.null(fit0)) return(1)
  
  if (test_type == "uniform") {
    fit1 <- fit_glm_safely(y ~ theta + group_num, dat_train)
  } else {
    fit1 <- fit_glm_safely(y ~ theta * group_num, dat_train)
  }
  if (is.null(fit1)) return(1)
  
  p0 <- try(suppressWarnings(stats::predict(fit0, newdata = dat_test, type = "response")), silent = TRUE)
  p1 <- try(suppressWarnings(stats::predict(fit1, newdata = dat_test, type = "response")), silent = TRUE)
  
  if (inherits(p0, "try-error") || inherits(p1, "try-error")) return(1)
  if (any(!is.finite(p0)) || any(!is.finite(p1))) return(1)
  
  ll0 <- loglik_bernoulli(dat_test$y, p0)
  ll1 <- loglik_bernoulli(dat_test$y, p1)
  
  log_e <- ll1 - ll0
  if (!is.finite(log_e)) return(1)
  
  ## Truncating from above preserves the e-value property and avoids numerical explosion.
  e <- exp(min(log_e, log(max_evalue)))
  if (!is.finite(e) || e < 0) e <- 1
  e
}

get_evalues_split_lr <- function(resp, group, anchor_idx,
                                 split_prop = 0.5,
                                 B_splits = 2,
                                 seed = NULL,
                                 test_type = "omnibus",
                                 min_anchor_items = 5,
                                 max_evalue = 1e6) {
  if (!is.null(seed)) set.seed(seed)
  I <- ncol(resp)
  e_mat <- matrix(NA_real_, nrow = B_splits, ncol = I)
  
  for (b in seq_len(B_splits)) {
    sp <- make_stratified_split(group, split_prop = split_prop)
    for (j in seq_len(I)) {
      theta_hat <- compute_matching_score(
        resp = resp,
        anchor_idx = anchor_idx,
        target_j = j,
        min_anchor_items = min_anchor_items
      )
      e_mat[b, j] <- split_lr_evalue_one_item(
        y = resp[, j],
        theta = theta_hat,
        group = group,
        train_idx = sp$train,
        test_idx = sp$test,
        test_type = test_type,
        max_evalue = max_evalue
      )
    }
  }
  
  ## Arithmetic mean of e-values is again an e-value.
  evalues <- colMeans(e_mat, na.rm = TRUE)
  evalues[!is.finite(evalues)] <- 1
  names(evalues) <- colnames(resp)
  evalues
}

## =========================================================
## Multiple-testing corrections
## =========================================================

bh_flags <- function(pvals, alpha = 0.05) {
  stats::p.adjust(pvals, method = "BH") <= alpha
}

e_bh_flags <- function(evalues, alpha = 0.05) {
  evalues <- as.numeric(evalues)
  m <- length(evalues)
  flags <- rep(FALSE, m)
  if (m == 0) return(flags)
  
  ord <- order(evalues, decreasing = TRUE, na.last = NA)
  e_sorted <- evalues[ord]
  k_seq <- seq_along(e_sorted)
  
  pass <- which(e_sorted >= m / (alpha * k_seq))
  if (length(pass) == 0) return(flags)
  
  k_star <- max(pass)
  flags[ord[seq_len(k_star)]] <- TRUE
  flags
}

unadjusted_flags <- function(pvals, alpha = 0.05) {
  pvals <= alpha
}

combine_e_adjacent <- function(e_prev, e_curr) {
  if (is.null(e_prev)) return(e_curr)
  0.5 * as.numeric(e_prev) + 0.5 * as.numeric(e_curr)
}

make_decision <- function(pvals, evalues, correction, alpha) {
  if (correction == "BH") return(bh_flags(pvals, alpha = alpha))
  if (correction == "eBH") return(e_bh_flags(evalues, alpha = alpha))
  stop("Unknown correction method: ", correction)
}

## =========================================================
## Purification workflows
## =========================================================

run_unadjusted_purification <- function(resp, group, alpha = 0.05,
                                        max_iter = 20,
                                        min_anchor_items = 5,
                                        test_type = "omnibus") {
  I <- ncol(resp)
  anchors <- seq_len(I)
  prev_anchors <- anchors
  converged <- FALSE
  last_pvals <- rep(1, I)
  
  for (iter in seq_len(max_iter)) {
    last_pvals <- get_pvals_lr(
      resp = resp,
      group = group,
      anchor_idx = anchors,
      test_type = test_type,
      min_anchor_items = min_anchor_items
    )
    
    flags <- unadjusted_flags(last_pvals, alpha = alpha)
    new_anchors <- which(!flags)
    
    if (length(new_anchors) < min_anchor_items) {
      new_anchors <- anchors
      converged <- FALSE
      break
    }
    
    if (setequal(new_anchors, anchors)) {
      converged <- TRUE
      break
    }
    
    prev_anchors <- anchors
    anchors <- new_anchors
  }
  
  list(
    anchors = anchors,
    prev_anchors = prev_anchors,
    pvals = last_pvals,
    n_iter = iter,
    converged = converged
  )
}

run_strategy <- function(resp, group, truth_is_dif,
                         workflow = c("simple", "iterative"),
                         correction = c("BH", "eBH"),
                         evidence_logic = c("standard", "Ecomb"),
                         alpha = 0.05,
                         max_iter = 20,
                         min_anchor_items = 5,
                         split_prop = 0.5,
                         B_splits = 1,
                         seed = NULL,
                         test_type = "omnibus",
                         max_evalue = 1e6) {
  workflow <- match.arg(workflow)
  correction <- match.arg(correction)
  evidence_logic <- match.arg(evidence_logic)
  
  if (evidence_logic == "Ecomb" && correction != "eBH") {
    stop("E-combination is defined for e-values and should be paired with eBH.")
  }
  
  I <- ncol(resp)
  
  if (workflow == "simple") {
    ## Step 1: complete item purification using unadjusted p-value decisions.
    pur <- run_unadjusted_purification(
      resp = resp,
      group = group,
      alpha = alpha,
      max_iter = max_iter,
      min_anchor_items = min_anchor_items,
      test_type = test_type
    )
    
    anchors_final <- pur$anchors
    anchors_prev <- pur$prev_anchors
    
    ## Step 2: final evidence under the purified anchor set.
    p_final <- get_pvals_lr(
      resp = resp,
      group = group,
      anchor_idx = anchors_final,
      test_type = test_type,
      min_anchor_items = min_anchor_items
    )
    
    e_final <- get_evalues_split_lr(
      resp = resp,
      group = group,
      anchor_idx = anchors_final,
      split_prop = split_prop,
      B_splits = B_splits,
      seed = seed,
      test_type = test_type,
      min_anchor_items = min_anchor_items,
      max_evalue = max_evalue
    )
    
    if (evidence_logic == "Ecomb") {
      ## For simple E-combination, combine e-values from the final and immediately
      ## previous purification anchor sets. If the anchor set did not change, this
      ## averages two split-based e-value estimates under the same anchor set.
      e_prev <- get_evalues_split_lr(
        resp = resp,
        group = group,
        anchor_idx = anchors_prev,
        split_prop = split_prop,
        B_splits = B_splits,
        seed = seed + 17,
        test_type = test_type,
        min_anchor_items = min_anchor_items,
        max_evalue = max_evalue
      )
      e_for_decision <- combine_e_adjacent(e_prev, e_final)
    } else {
      e_for_decision <- e_final
    }
    
    flags <- make_decision(
      pvals = p_final,
      evalues = e_for_decision,
      correction = correction,
      alpha = alpha
    )
    
    return(list(
      flags = flags,
      pvals = p_final,
      evalues = e_for_decision,
      anchors = anchors_final,
      n_iter = pur$n_iter,
      converged = pur$converged
    ))
  }
  
  ## Iterative combination: adjustment is applied during each purification round.
  anchors <- seq_len(I)
  converged <- FALSE
  e_prev_raw <- NULL
  flags <- rep(FALSE, I)
  p_curr <- rep(1, I)
  e_for_decision <- rep(1, I)
  
  for (iter in seq_len(max_iter)) {
    p_curr <- get_pvals_lr(
      resp = resp,
      group = group,
      anchor_idx = anchors,
      test_type = test_type,
      min_anchor_items = min_anchor_items
    )
    
    e_curr_raw <- get_evalues_split_lr(
      resp = resp,
      group = group,
      anchor_idx = anchors,
      split_prop = split_prop,
      B_splits = B_splits,
      seed = seed + iter,
      test_type = test_type,
      min_anchor_items = min_anchor_items,
      max_evalue = max_evalue
    )
    
    if (evidence_logic == "Ecomb") {
      e_for_decision <- combine_e_adjacent(e_prev_raw, e_curr_raw)
    } else {
      e_for_decision <- e_curr_raw
    }
    
    flags <- make_decision(
      pvals = p_curr,
      evalues = e_for_decision,
      correction = correction,
      alpha = alpha
    )
    
    new_anchors <- which(!flags)
    if (length(new_anchors) < min_anchor_items) {
      new_anchors <- anchors
      converged <- FALSE
      break
    }
    
    if (setequal(new_anchors, anchors)) {
      converged <- TRUE
      break
    }
    
    anchors <- new_anchors
    e_prev_raw <- e_curr_raw
  }
  
  list(
    flags = flags,
    pvals = p_curr,
    evalues = e_for_decision,
    anchors = anchors,
    n_iter = iter,
    converged = converged
  )
}

## =========================================================
## Evaluation metrics
## =========================================================

calc_metrics <- function(flags, truth_is_dif) {
  flags <- as.logical(flags)
  truth_is_dif <- as.logical(truth_is_dif)
  
  TP <- sum(flags & truth_is_dif)
  FP <- sum(flags & !truth_is_dif)
  TN <- sum(!flags & !truth_is_dif)
  FN <- sum(!flags & truth_is_dif)
  R <- sum(flags)
  
  sensitivity <- safe_div(TP, TP + FN)
  specificity <- safe_div(TN, TN + FP)
  precision <- safe_div(TP, TP + FP)
  npv <- safe_div(TN, TN + FN)
  fdp <- if (R == 0) 0 else FP / R
  fwer <- as.integer(FP > 0)
  type1 <- safe_div(FP, FP + TN)
  type2 <- safe_div(FN, FN + TP)
  
  c(
    TP = TP,
    FP = FP,
    TN = TN,
    FN = FN,
    n_flagged = R,
    Sensitivity = sensitivity,
    Specificity = specificity,
    Precision = precision,
    NPV = npv,
    FDP = fdp,
    FWER = fwer,
    TypeI_error = type1,
    TypeII_error = type2
  )
}

## =========================================================
## Condition grid
## =========================================================

build_condition_grid <- function() {
  no_dif_grid <- expand.grid(
    n_per_group = sample_sizes_per_group,
    test_length = test_lengths,
    ability_impact = ability_impact_levels,
    local_dependence = local_dependence_levels,
    stringsAsFactors = FALSE
  )
  no_dif_grid$dif_prop <- 0.00
  no_dif_grid$dif_type <- "none"
  no_dif_grid$dif_size <- 0.00
  
  dif_grid <- expand.grid(
    n_per_group = sample_sizes_per_group,
    test_length = test_lengths,
    ability_impact = ability_impact_levels,
    local_dependence = local_dependence_levels,
    dif_prop = setdiff(dif_prop_levels, 0.00),
    dif_type = dif_type_levels,
    dif_size = dif_size_levels,
    stringsAsFactors = FALSE
  )
  
  grid <- rbind(
    no_dif_grid[, names(dif_grid)],
    dif_grid
  )
  
  grid$cond_id <- sprintf("COND%03d", seq_len(nrow(grid)))
  grid <- grid[, c("cond_id", setdiff(names(grid), "cond_id"))]
  rownames(grid) <- NULL
  grid
}

conditions_grid <- build_condition_grid()
write.csv(conditions_grid, file.path(out_dir, "conditions_map.csv"), row.names = FALSE)

cat("Number of data-generating conditions:", nrow(conditions_grid), "\n")
cat("Number of strategies:", nrow(strategies), "\n")
cat("Expected procedure-level rows:", nrow(conditions_grid) * n_reps_default * nrow(strategies), "\n")

## =========================================================
## Main simulation loop
## =========================================================

all_condition_files <- character(nrow(conditions_grid))

for (i in seq_len(nrow(conditions_grid))) {
  cond <- conditions_grid[i, ]
  cond_id <- cond$cond_id
  
  cat("\nRunning", cond_id, "(", i, "/", nrow(conditions_grid), ")\n")
  print(cond)
  
  cond_results <- vector("list", n_reps_default * nrow(strategies))
  row_counter <- 0L
  
  for (r in seq_len(n_reps_default)) {
    seed_r <- base_seed + i * 100000 + r
    
    sim <- simulate_dif_dataset(
      I = cond$test_length,
      n_per_group = cond$n_per_group,
      ability_impact = cond$ability_impact,
      local_dependence = cond$local_dependence,
      dif_prop = cond$dif_prop,
      dif_type = cond$dif_type,
      dif_size = cond$dif_size,
      focal_mean_impact = focal_mean_impact,
      n_testlets = n_testlets_default,
      high_testlet_sd = high_testlet_sd,
      no_testlet_sd = no_testlet_sd,
      dif_direction = "balanced",
      seed = seed_r
    )
    
    resp <- sim$resp
    group <- sim$group
    truth <- sim$dif_truth
    
    for (s in seq_len(nrow(strategies))) {
      strat <- strategies[s, ]
      row_counter <- row_counter + 1L
      
      res_s <- try(
        run_strategy(
          resp = resp,
          group = group,
          truth_is_dif = truth,
          workflow = strat$workflow,
          correction = strat$correction,
          evidence_logic = strat$evidence_logic,
          alpha = alpha_default,
          max_iter = max_iter_default,
          min_anchor_items = min_anchor_items_default,
          split_prop = split_prop_default,
          B_splits = B_splits_default,
          seed = seed_r + s * 1000,
          test_type = lr_test_type_default,
          max_evalue = max_evalue_default
        ),
        silent = TRUE
      )
      
      if (inherits(res_s, "try-error") || is.null(res_s)) {
        metric <- rep(NA_real_, 13)
        names(metric) <- c(
          "TP", "FP", "TN", "FN", "n_flagged",
          "Sensitivity", "Specificity", "Precision", "NPV",
          "FDP", "FWER", "TypeI_error", "TypeII_error"
        )
        out_row <- data.frame(
          cond_id = cond_id,
          rep = r,
          strategy_id = strat$strategy_id,
          workflow = strat$workflow,
          correction = strat$correction,
          evidence_logic = strat$evidence_logic,
          failed = TRUE,
          error_message = as.character(res_s)[1],
          n_iter = NA_integer_,
          converged = NA,
          anchor_size = NA_integer_,
          t(metric),
          stringsAsFactors = FALSE
        )
      } else {
        metric <- calc_metrics(res_s$flags, truth)
        out_row <- data.frame(
          cond_id = cond_id,
          rep = r,
          strategy_id = strat$strategy_id,
          workflow = strat$workflow,
          correction = strat$correction,
          evidence_logic = strat$evidence_logic,
          failed = FALSE,
          error_message = NA_character_,
          n_iter = res_s$n_iter,
          converged = res_s$converged,
          anchor_size = length(res_s$anchors),
          t(metric),
          stringsAsFactors = FALSE
        )
        
        if (isTRUE(save_item_flags)) {
          out_row$flagged_items <- paste(which(res_s$flags), collapse = ";")
          out_row$true_dif_items <- paste(which(truth), collapse = ";")
        }
      }
      
      ## Add condition metadata
      out_row$n_per_group <- cond$n_per_group
      out_row$sample_size_total <- 2 * cond$n_per_group
      out_row$test_length <- cond$test_length
      out_row$ability_impact <- cond$ability_impact
      out_row$local_dependence <- cond$local_dependence
      out_row$dif_prop <- cond$dif_prop
      out_row$dif_type <- cond$dif_type
      out_row$dif_size <- cond$dif_size
      out_row$alpha <- alpha_default
      out_row$split_prop <- split_prop_default
      out_row$B_splits <- B_splits_default
      out_row$lr_test_type <- lr_test_type_default
      
      cond_results[[row_counter]] <- out_row
    }
  }
  
  cond_df <- do.call(rbind, cond_results[seq_len(row_counter)])
  
  ## Reorder columns for readability
  front_cols <- c(
    "cond_id", "rep",
    "n_per_group", "sample_size_total", "test_length",
    "ability_impact", "local_dependence",
    "dif_prop", "dif_type", "dif_size",
    "strategy_id", "workflow", "correction", "evidence_logic",
    "alpha", "split_prop", "B_splits", "lr_test_type",
    "failed", "n_iter", "converged", "anchor_size"
  )
  cond_df <- cond_df[, c(front_cols, setdiff(names(cond_df), front_cols))]
  
  out_file <- file.path(out_dir, paste0("results_", cond_id, ".csv"))
  write.csv(cond_df, out_file, row.names = FALSE)
  all_condition_files[i] <- out_file
  
  rm(cond_results, cond_df, sim, resp, group, truth)
  gc()
}

## =========================================================
## Combine master results
## =========================================================

cat("\nCombining condition-level files...\n")
master_list <- lapply(all_condition_files, function(f) {
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE)
})
master_res <- do.call(rbind, master_list)

master_file <- file.path(out_dir, "master_results.csv")
write.csv(master_res, master_file, row.names = FALSE)

## Aggregated summaries
## Main manuscript metrics are aligned with Hladka-style simulation summaries:
## Type I error, power/sensitivity, rejection behavior, plus empirical FDP/FDR
## because eBH targets false discovery rate control.
summary_main <- aggregate(
  cbind(
    Sensitivity,
    TypeI_error,
    FDP,
    n_flagged
  ) ~ strategy_id + workflow + correction + evidence_logic +
    n_per_group + test_length + ability_impact + local_dependence +
    dif_prop + dif_type + dif_size,
  data = master_res,
  FUN = function(x) mean(x, na.rm = TRUE)
)

summary_main_file <- file.path(out_dir, "summary_main_metrics.csv")
write.csv(summary_main, summary_main_file, row.names = FALSE)

## Supplementary diagnostic metrics are kept for robustness checks.
summary_supplement <- aggregate(
  cbind(
    Sensitivity, Specificity, Precision, NPV,
    FDP, FWER, TypeI_error, TypeII_error,
    n_flagged, n_iter, anchor_size
  ) ~ strategy_id + workflow + correction + evidence_logic +
    n_per_group + test_length + ability_impact + local_dependence +
    dif_prop + dif_type + dif_size,
  data = master_res,
  FUN = function(x) mean(x, na.rm = TRUE)
)

summary_supplement_file <- file.path(out_dir, "summary_supplement_metrics.csv")
write.csv(summary_supplement, summary_supplement_file, row.names = FALSE)

cat("\nDone.\n")
cat("Output folder:", normalizePath(out_dir), "\n")
cat("Master file:", normalizePath(master_file), "\n")
cat("Main summary file:", normalizePath(summary_main_file), "\n")
cat("Supplement summary file:", normalizePath(summary_supplement_file), "\n")

master_res$failed <- as.logical(master_res$failed)
master_res$converged <- as.logical(master_res$converged)

master_ok <- subset(master_res, failed == FALSE)

convergence_summary <- aggregate(
  cbind(
    converged = as.numeric(converged),
    n_iter = n_iter,
    anchor_size = anchor_size
  ) ~ strategy_id + workflow + correction + evidence_logic,
  data = master_ok,
  FUN = function(x) mean(x, na.rm = TRUE)
)

names(convergence_summary)[names(convergence_summary) == "converged"] <- "convergence_rate"
names(convergence_summary)[names(convergence_summary) == "n_iter"] <- "mean_iterations"
names(convergence_summary)[names(convergence_summary) == "anchor_size"] <- "mean_anchor_size"

failure_summary <- aggregate(
  as.numeric(failed) ~ strategy_id + workflow + correction + evidence_logic,
  data = master_res,
  FUN = function(x) mean(x, na.rm = TRUE)
)

names(failure_summary)[names(failure_summary) == "as.numeric(failed)"] <- "failure_rate"

convergence_summary <- merge(
  failure_summary,
  convergence_summary,
  by = c("strategy_id", "workflow", "correction", "evidence_logic"),
  all = TRUE
)

write.csv(
  convergence_summary,
  file.path(out_dir, "convergence_summary.csv"),
  row.names = FALSE
)