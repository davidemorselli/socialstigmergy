#' Stage 2: Fast In-Memory Stigmergy Scoring and Signal Detection
#'
#' Computes text amplification, reach gain, temporal trend, empirical-Bayes
#' exposure lift (both pooled and within-wave, with symmetric capping and
#' delta-method confidence intervals), lagged centrality lift versus same-wave
#' non-users, a winsorized composite `stigmergy_score`, and multi-gate signal
#' flags from a precomputed `"stigmergy_base"` object.
#'
#' @param base An object of class `"stigmergy_base"` created by
#'   [compute_stigmergy_base_db()].
#' @param early_waves Integer vector of wave indices defining the early baseline
#'   period(s). Defaults to `1L`.
#' @param late_waves Optional integer vector of wave indices defining the late
#'   comparison period(s). Defaults to the last two waves when `T_waves >= 4`,
#'   otherwise the final wave.
#' @param exposure_mode Which exposure lift estimator to use in the composite
#'   score and gate: `"pooled"` (default) or `"within_wave"` (stratified within
#'   each period to avoid pooled-wave decay artifacts).
#' @param eb_prior_m Strictly positive Empirical Bayes shrinkage strength
#'   (default `5.0`). Pulls both exposed and unexposed adoption rates toward
#'   the word's overall base adoption rate `p0` using `m` pseudo-observations:
#'   `(n_adopt + m * p0) / (n_total + m)`. This prevents tiny-sample explosions
#'   (e.g., when `n_exp_total = 0`, the ratio cleanly becomes `p0 / p0 = 1`,
#'   giving `exposure_lift = 0`, while large samples are barely affected).
#'   Increase `eb_prior_m` (e.g., `10`–`20`) to be more conservative toward rare
#'   words; lower it (e.g., `1`–`2`) when the network is sparse.
#' @param cent_prior_m Non-negative optional empirical-Bayes shrinkage prior
#'   pulling small-sample centrality differences (`centrality_lift_raw`) toward
#'   zero via `n_cent_obs / (n_cent_obs + cent_prior_m)`. Defaults to `0.0`.
#' @param z_cap Numeric winsorization cap (default `4.0`) that caps each of the
#'   five standardized component scores (`z_lfc`, `z_reach`, `z_trend`, `z_exp`,
#'   `z_cent`) to `[-z_cap, +z_cap]` before averaging them into
#'   `stigmergy_score`. Prevents a single skewed text metric from hijacking the
#'   overall ranking when network metrics are near zero. Lowering it (e.g.,
#'   `3.0`) enforces stricter balance across dimensions; set to `NULL` or
#'   `Inf` to disable capping.
#' @param score_threshold Minimum composite `stigmergy_score` (default `1.5`,
#'   meaning +1.5 SD above the vocabulary average across all five capped
#'   dimensions) required to flag a word as detected. Raise toward `1.8`–`2.0`
#'   if too many words are flagged; lower toward `1.2` for a broader shortlist.
#' @param min_lfc Minimum log2 fold-change in token share required for
#'   detection.
#' @param min_reach_gain Minimum gain in active-author reach (`late_reach -
#'   early_reach`, default `0.01` = +1 percentage point). Filters out spam or
#'   hyper-niche jargon repeated by a few accounts. Lower it (e.g., `0.005`) to
#'   detect smaller sub-community cascades.
#' @param min_exposure_lift Minimum required log2 relative risk of new adoption
#'   among exposed vs. unexposed authors (default `0.25`, meaning exposed
#'   non-users are at least `2^0.25` ≈ 19% more likely to adopt the word next
#'   period). Acts as the main filter against outside broadcast shocks. Raise
#'   to `0.5` (≈ +41% lift) or `1.0` (2x lift) to isolate strongly contagious
#'   words.
#' @param min_centrality_lift Minimum required excess gain in normalized
#'   degree/strength share (`cent_share(u + 1) - cent_share(u)`) for users of
#'   the word at wave `u` compared with active overlap non-users in the same
#'   wave (default `0.0`, disqualifying words linked to relative connectivity
#'   loss). **Note on scale:** this threshold is in raw share units, *not*
#'   multiplied by 1,000 like the plot y-axis and summary table (to require
#'   +0.1 on the plot, pass `0.0001`). Set to `-Inf` to detect pure
#'   peer-to-peer contagion regardless of centrality gains.
#' @param exposure_cap Symmetric cap on the log2 scale (default `4.0`) applied
#'   to `exposure_lift` (used in `z_exp`) and to `exposure_lift_lo` /
#'   `exposure_lift_hi`; the uncapped point estimate stays in
#'   `exposure_lift_raw`. Set to `NULL` or `Inf` to disable capping.
#' @param exposure_gate Character string choosing how `pass_exp` is evaluated:
#'   `"lower_ci"` (default) requires the lower 95% confidence bound
#'   `exposure_lift_lo >= min_exposure_lift`; `"point"` uses the capped point
#'   estimate `exposure_lift >= min_exposure_lift`.
#'
#' @return An S3 object of class `"empirical_stigmergy"` containing:
#' \describe{
#'   \item{db_path}{Path to the persistent DuckDB database (if retained).}
#'   \item{params}{Combined list of Stage 1 metadata and Stage 2 scoring
#'     parameters (including `exposure_cap` and `exposure_gate`).}
#'   \item{detected_tokens}{Character vector of tokens passing all detection
#'     gates.}
#'   \item{ranking}{Tibble of all valid vocabulary tokens ranked by descending
#'     `stigmergy_score`, including exposure CIs (`exposure_lift_raw`,
#'     `exposure_lift_se`, `exposure_lift_lo`, `exposure_lift_hi`), centrality
#'     differences vs. non-users (`centrality_lift`, `cent_se`, `n_cent_obs`,
#'     `cent_nonuser_mean`, `cent_ci_lo`, `cent_ci_hi`), and gate flags.}
#'   \item{token_wave_stats}{Wave-by-token diffusion statistics.}
#'   \item{exposure_wave_stats}{Wave-by-token exposure and adoption counts.}
#'   \item{entropy_summary}{Wave-level author entropy summary.}
#'   \item{permutation}{`NULL` until populated by [permute_stigmergy_db()].}
#' }
#'
#' @seealso [compute_stigmergy_base_db()], [permute_stigmergy_db()],
#'   [plot_stigmergy_dashboard()]
#' @export
score_stigmergy <- function(
    base,
    early_waves = 1L,
    late_waves = NULL,
    exposure_mode = c("pooled", "within_wave"),
    eb_prior_m = 5.0,
    cent_prior_m = 0.0,
    z_cap = 4.0,
    score_threshold = 1.5,
    min_lfc = 0.75,
    min_reach_gain = 0.01,
    min_exposure_lift = 0.25,
    min_centrality_lift = 0.0,
    exposure_cap = 4.0,
    exposure_gate = c("lower_ci", "point")
) {
  if (!inherits(base, "stigmergy_base")) stop("`base` must be created by compute_stigmergy_base_db().")
  exposure_mode <- match.arg(exposure_mode)
  exposure_gate <- match.arg(exposure_gate)
  if (!is.null(exposure_cap) && (!is.numeric(exposure_cap) || length(exposure_cap) != 1L || is.na(exposure_cap) || exposure_cap <= 0)) {
    stop("`exposure_cap` must be NULL or a positive number.")
  }
  if (!is.numeric(eb_prior_m) || length(eb_prior_m) != 1L || is.na(eb_prior_m) || eb_prior_m <= 0) {
    stop("`eb_prior_m` must be > 0.")
  }
  if (!is.numeric(cent_prior_m) || length(cent_prior_m) != 1L || is.na(cent_prior_m) || cent_prior_m < 0) {
    stop("`cent_prior_m` must be >= 0.")
  }

  m <- base$meta
  T_waves <- m$T_waves
  if (is.null(late_waves)) late_waves <- if (T_waves >= 4L) c(T_waves - 1L, T_waves) else T_waves

  # 1. Core text metrics
  eps <- 1 / (2 * mean(base$wave_activity$wave_tokens))
  core_metrics <- base$token_wave_stats |>
    dplyr::group_by(.data$token) |>
    dplyr::summarise(
      early_share = mean(.data$share[.data$wave %in% early_waves]),
      late_share  = mean(.data$share[.data$wave %in% late_waves]),
      peak_share  = max(.data$share),
      peak_wave   = .data$wave[which.max(.data$reach)][1],
      early_reach = mean(.data$reach[.data$wave %in% early_waves]),
      late_reach  = mean(.data$reach[.data$wave %in% late_waves]),
      final_reach = .data$reach[.data$wave == T_waves][1],
      log_fold_change = log2((.data$late_share + eps) / (.data$early_share + eps)),
      reach_gain = .data$late_reach - .data$early_reach,
      trend_cor = {
        val <- suppressWarnings(stats::cor(.data$share, .data$wave))
        if (is.na(val)) 0 else val
      },
      .groups = "drop"
    )

  # 2. Empirical-Bayes exposure lift with cap and confidence interval
  if (isTRUE(m$has_exposure) && nrow(base$exposure_wave_stats) > 0L) {
    exposure_metrics <- .exposure_lift_from_counts(
      base$exposure_wave_stats, eb_prior_m, exposure_mode, exposure_cap
    )
    # Both raw variants are kept for the diagnostic explorers.
    for (md in c("pooled", "within_wave")) {
      r <- .exposure_lift_from_counts(base$exposure_wave_stats, eb_prior_m, md, NULL)
      exposure_metrics[[if (md == "pooled") "exposure_lift_pooled" else "exposure_lift_within"]] <-
        r$exposure_lift_raw[match(exposure_metrics$token, r$token)]
    }
  } else {
    exposure_metrics <- tibble::tibble(
      token = base$valid_vocab$token,
      exposure_lift = 0, exposure_lift_raw = 0, exposure_lift_se = NA_real_,
      exposure_lift_lo = NA_real_, exposure_lift_hi = NA_real_,
      n_exp_total = 0, n_exp_adopt = 0, n_tot_adopt = 0,
      p_adopt_exp = NA_real_, p_adopt_unexp = NA_real_, n_valid_exp_waves = 0L,
      exposure_lift_pooled = 0, exposure_lift_within = 0
    )
  }

  # 3. Centrality difference (users minus non-users) + standard errors
  cent_fit <- .centrality_diff_from_stats(base$centrality_wave_stats, cent_prior_m)
  cent_metrics <- base$valid_vocab |>
    dplyr::select("token") |>
    dplyr::left_join(cent_fit, by = "token") |>
    dplyr::mutate(
      n_cent_obs = tidyr::replace_na(as.integer(.data$n_cent_obs), 0L),
      centrality_lift_raw = tidyr::replace_na(.data$centrality_lift_raw, 0),
      centrality_lift = tidyr::replace_na(.data$centrality_lift, 0)
    ) |>
    dplyr::select(-dplyr::any_of("cent_sd"))

  # 4. Winsorized composite score & gates
  safe_z <- function(x, cap = z_cap) {
    s <- stats::sd(x, na.rm = TRUE)
    if (is.na(s) || s < 1e-12) return(rep(0, length(x)))
    z <- (x - mean(x, na.rm = TRUE)) / s
    if (!is.null(cap) && is.finite(cap)) z <- pmax(-cap, pmin(cap, z))
    z
  }

  n_comp <- 3L + as.integer(m$has_exposure) + as.integer(m$has_cent_lift)

  ranking <- base$valid_vocab |>
    dplyr::left_join(core_metrics, by = "token") |>
    dplyr::left_join(exposure_metrics, by = "token") |>
    dplyr::left_join(cent_metrics, by = "token") |>
    dplyr::mutate(
      z_lfc   = safe_z(.data$log_fold_change),
      z_reach = safe_z(.data$reach_gain),
      z_trend = safe_z(.data$trend_cor),
      z_exp   = if (m$has_exposure) safe_z(.data$exposure_lift) else 0, # capped lift
      z_cent  = if (m$has_cent_lift) safe_z(.data$centrality_lift) else 0,
      stigmergy_score = (.data$z_lfc + .data$z_reach + .data$z_trend + .data$z_exp + .data$z_cent) / n_comp,
      pass_score = .data$stigmergy_score >= score_threshold,
      pass_lfc   = .data$log_fold_change >= min_lfc,
      pass_reach = .data$reach_gain >= min_reach_gain,
      pass_exp   = !m$has_exposure | (
        if (exposure_gate == "lower_ci") {
          !is.na(.data$exposure_lift_lo) & .data$exposure_lift_lo >= min_exposure_lift
        } else {
          .data$exposure_lift >= min_exposure_lift
        }),
      pass_cent  = !m$has_cent_lift | (.data$centrality_lift >= min_centrality_lift),
      detected   = .data$pass_score & .data$pass_lfc & .data$pass_reach & .data$pass_exp & .data$pass_cent
    ) |>
    dplyr::arrange(dplyr::desc(.data$stigmergy_score))

  params <- c(m, list(
    early_waves = early_waves, late_waves = late_waves,
    exposure_mode = exposure_mode, eb_prior_m = eb_prior_m,
    cent_prior_m = cent_prior_m, z_cap = z_cap,
    score_threshold = score_threshold, min_lfc = min_lfc,
    min_reach_gain = min_reach_gain, min_exposure_lift = min_exposure_lift,
    min_centrality_lift = min_centrality_lift,
    exposure_cap = exposure_cap, exposure_gate = exposure_gate
  ))

  res <- list(
    db_path = base$db_path,
    params = params,
    detected_tokens = ranking$token[ranking$detected],
    ranking = ranking,
    token_wave_stats = base$token_wave_stats,
    exposure_wave_stats = base$exposure_wave_stats,
    entropy_summary = base$entropy_summary,
    permutation = NULL
  )
  class(res) <- "empirical_stigmergy"
  res
}

#' Print Method for `empirical_stigmergy` Objects
#'
#' @param x An object of class `"empirical_stigmergy"`.
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#' @export
print.empirical_stigmergy <- function(x, ...) {
  p <- x$params
  cat("<empirical_stigmergy>\n")
  cat(sprintf(
    "  Exposure mode: %s | Vocab: %d | Detected: %d | Permuted: %s\n",
    p$exposure_mode,
    p$K_vocab,
    length(x$detected_tokens),
    if (is.null(x$permutation)) "no" else sprintf("yes (B = %d)", x$permutation$n_perm)
  ))
  if (length(x$detected_tokens) > 0L) {
    shown <- utils::head(x$detected_tokens, 10L)
    suffix <- if (length(x$detected_tokens) > 10L) " ..." else ""
    cat("  Detected tokens:", paste(shown, collapse = ", "), suffix, "\n", sep = " ")
  }
  invisible(x)
}

#' Exposure lift with delta-method standard error (internal)
#'
#' Per token, log2 relative risk of adoption (exposed vs unexposed) from
#' EB-adjusted counts. For one set of counts, `A = a + m * p0`, `N = n + m`,
#' `p = A / N`, `Var(ln p) = 1/A - 1/N`; `Var(ln RR)` is the sum over the two
#' arms and the SE on the log2 scale divides by `ln 2`. `"pooled"` sums counts
#' over waves first; `"within_wave"` computes each valid wave and averages with
#' weights `n_exp_total_w`, `SE = sqrt(sum(w^2 se^2)) / sum(w)`.
#' Invalid cases (no adopters, no exposed or no unexposed) give lift 0 and NA SE.
#'
#' @param counts Tibble with `token`, `wave`, `M_elig_tok_w`, `n_exp_total_w`,
#'   `n_exp_adopt_w`, `n_tot_adopt_w`, `n_unexp_total_w`, `n_unexp_adopt_w`.
#' @param eb_prior_m EB prior strength (> 0).
#' @param exposure_mode `"pooled"` or `"within_wave"`.
#' @param exposure_cap Symmetric log2 cap or `NULL`/`Inf`.
#' @return Tibble: `token`, `exposure_lift` (capped), `exposure_lift_raw`,
#'   `exposure_lift_se`, `exposure_lift_lo`, `exposure_lift_hi` (capped),
#'   `n_exp_total`, `n_exp_adopt`, `n_tot_adopt`, `p_adopt_exp`,
#'   `p_adopt_unexp`, `n_valid_exp_waves`.
#' @keywords internal
#' @noRd
.exposure_lift_from_counts <- function(counts, eb_prior_m, exposure_mode = c("pooled", "within_wave"),
                                       exposure_cap = 4.0) {
  exposure_mode <- match.arg(exposure_mode)
  if (is.null(counts) || nrow(counts) == 0L) {
    return(tibble::tibble(
      token = character(0), exposure_lift = numeric(0), exposure_lift_raw = numeric(0),
      exposure_lift_se = numeric(0), exposure_lift_lo = numeric(0), exposure_lift_hi = numeric(0),
      n_exp_total = numeric(0), n_exp_adopt = numeric(0), n_tot_adopt = numeric(0),
      p_adopt_exp = numeric(0), p_adopt_unexp = numeric(0), n_valid_exp_waves = integer(0)
    ))
  }
  arm <- function(a, n, p0, m) {
    A <- a + m * p0
    N <- n + m
    list(p = A / N, v = 1 / A - 1 / N)
  }
  calc_vecs <- function(M_elig_tok, n_exp_total, n_exp_adopt, n_tot_adopt, n_unexp_total, n_unexp_adopt) {
    p0 <- ifelse(M_elig_tok > 0, n_tot_adopt / M_elig_tok, 0)
    e <- arm(n_exp_adopt, n_exp_total, p0, eb_prior_m)
    u <- arm(n_unexp_adopt, n_unexp_total, p0, eb_prior_m)
    valid <- n_tot_adopt > 0 & n_exp_total > 0 & n_unexp_total > 0 & p0 > 0
    list(
      valid = valid,
      p_e = e$p,
      p_u = u$p,
      lift = ifelse(valid, log2(e$p / u$p), 0),
      se = ifelse(valid, sqrt(pmax(e$v + u$v, 0)) / log(2), NA_real_)
    )
  }

  M_elig_tok    <- as.numeric(counts$M_elig_tok_w)
  n_exp_total   <- as.numeric(counts$n_exp_total_w)
  n_exp_adopt   <- as.numeric(counts$n_exp_adopt_w)
  n_tot_adopt   <- as.numeric(counts$n_tot_adopt_w)
  n_unexp_total <- as.numeric(counts$n_unexp_total_w)
  n_unexp_adopt <- as.numeric(counts$n_unexp_adopt_w)
  valid_w       <- as.numeric(n_tot_adopt > 0 & n_exp_total > 0 & n_unexp_total > 0 & M_elig_tok > 0)

  if (exposure_mode == "pooled") {
    mat <- cbind(M_elig_tok, n_exp_total, n_exp_adopt, n_tot_adopt, n_unexp_total, n_unexp_adopt, valid_w)
    S <- rowsum(mat, counts$token, reorder = TRUE)
    tok <- rownames(S)
    cc <- calc_vecs(S[, 1L], S[, 2L], S[, 3L], S[, 4L], S[, 5L], S[, 6L])
    exposure_lift_raw <- unname(cc$lift)
    exposure_lift_se  <- unname(cc$se)
    n_valid_exp_waves <- as.integer(round(unname(S[, 7L])))
    n_exp_tot_out     <- unname(S[, 2L])
    n_exp_adp_out     <- unname(S[, 3L])
    n_tot_adp_out     <- unname(S[, 4L])
    p_adopt_exp       <- unname(cc$p_e)
    p_adopt_unexp     <- unname(cc$p_u)
  } else {
    cw <- calc_vecs(M_elig_tok, n_exp_total, n_exp_adopt, n_tot_adopt, n_unexp_total, n_unexp_adopt)
    wt   <- ifelse(cw$valid, n_exp_total, 0)
    wse2 <- ifelse(cw$valid, (wt^2) * (cw$se^2), 0)
    wpe  <- ifelse(cw$valid, wt * cw$p_e, 0)
    wpu  <- ifelse(cw$valid, wt * cw$p_u, 0)
    mat  <- cbind(wt, wt * cw$lift, wse2, valid_w, n_exp_total, n_exp_adopt, n_tot_adopt, wpe, wpu)
    S    <- rowsum(mat, counts$token, reorder = TRUE)
    tok  <- rownames(S)
    sw   <- unname(S[, 1L])
    exposure_lift_raw <- ifelse(sw > 0, unname(S[, 2L]) / sw, 0)
    exposure_lift_se  <- ifelse(sw > 0, sqrt(unname(S[, 3L])) / sw, NA_real_)
    n_valid_exp_waves <- as.integer(round(unname(S[, 4L])))
    n_exp_tot_out     <- unname(S[, 5L])
    n_exp_adp_out     <- unname(S[, 6L])
    n_tot_adp_out     <- unname(S[, 7L])
    p_adopt_exp       <- ifelse(sw > 0, unname(S[, 8L]) / sw, NA_real_)
    p_adopt_unexp     <- ifelse(sw > 0, unname(S[, 9L]) / sw, NA_real_)
  }

  cap <- if (is.null(exposure_cap) || !is.finite(exposure_cap)) Inf else exposure_cap
  cp <- function(x) pmax(-cap, pmin(cap, x))
  tibble::tibble(
    token             = tok,
    exposure_lift     = cp(exposure_lift_raw),
    exposure_lift_raw = exposure_lift_raw,
    exposure_lift_se  = exposure_lift_se,
    exposure_lift_lo  = cp(exposure_lift_raw - 1.96 * exposure_lift_se),
    exposure_lift_hi  = cp(exposure_lift_raw + 1.96 * exposure_lift_se),
    n_exp_total       = n_exp_tot_out,
    n_exp_adopt       = n_exp_adp_out,
    n_tot_adopt       = n_tot_adp_out,
    p_adopt_exp       = p_adopt_exp,
    p_adopt_unexp     = p_adopt_unexp,
    n_valid_exp_waves = n_valid_exp_waves
  )
}

#' Centrality difference users minus non-users (internal)
#'
#' Per wave: `diff = mean_user - mean_nonuser` of the change in centrality
#' share (`cent_share(u + 1) - cent_share(u)`), Welch variance
#' `s2_u/n_u + s2_n/n_n` (groups with `< 2` observations borrow the other
#' group's variance in that wave). Waves with no users or no non-users are
#' dropped. Waves are combined with weights `n_user` (so
#' `n_cent_obs = sum(n_user)`): `raw = sum(n_u * diff) / sum(n_u)`,
#' `se = sqrt(sum(n_u^2 var)) / sum(n_u)`. Shrinkage:
#' `centrality_lift = raw * n / (n + cent_prior_m)`; `cent_se` is the unshrunk
#' SE and `cent_ci_lo`, `cent_ci_hi` are `centrality_lift +/- 1.96 * cent_se`.
#'
#' @param wave_stats `centrality_wave_stats` tibble (`token`, `wave`, `n_user`,
#'   `sum_user`, `ss_user`, `n_nonuser`, `sum_nonuser`, `ss_nonuser`).
#' @param cent_prior_m Shrinkage strength (>= 0).
#' @return Tibble: `token`, `centrality_lift`, `cent_se`, `n_cent_obs`,
#'   `centrality_lift_raw`, `cent_nonuser_mean`, `cent_ci_lo`, `cent_ci_hi`,
#'   `cent_sd`.
#' @keywords internal
#' @noRd
.centrality_diff_from_stats <- function(wave_stats, cent_prior_m = 0) {
  empty <- tibble::tibble(
    token = character(0), centrality_lift = numeric(0),
    cent_se = numeric(0), n_cent_obs = integer(0),
    centrality_lift_raw = numeric(0), cent_nonuser_mean = numeric(0),
    cent_ci_lo = numeric(0), cent_ci_hi = numeric(0), cent_sd = numeric(0)
  )
  if (is.null(wave_stats) || nrow(wave_stats) == 0L) return(empty)
  d <- wave_stats[wave_stats$n_user > 0 & wave_stats$n_nonuser > 0, , drop = FALSE]
  if (nrow(d) == 0L) return(empty)

  svar <- function(n, s, ss) ifelse(n > 1, pmax(ss - s^2 / n, 0) / (n - 1), NA_real_)
  n_u  <- as.numeric(d$n_user)
  n_n  <- as.numeric(d$n_nonuser)
  mu   <- as.numeric(d$sum_user) / n_u
  mn   <- as.numeric(d$sum_nonuser) / n_n
  vu   <- svar(n_u, as.numeric(d$sum_user), as.numeric(d$ss_user))
  vn   <- svar(n_n, as.numeric(d$sum_nonuser), as.numeric(d$ss_nonuser))
  vu   <- ifelse(is.na(vu), vn, vu)
  vn   <- ifelse(is.na(vn), vu, vn)
  vw   <- vu / n_u + vn / n_n
  na_v <- is.na(vw)
  vw_s <- ifelse(na_v, 0, vw)
  diff <- mu - mn

  mat <- cbind(n_u, n_u * diff, (n_u^2) * vw_s, n_u * mn, as.numeric(na_v))
  S   <- rowsum(mat, d$token, reorder = TRUE)
  tok <- rownames(S)
  su  <- unname(S[, 1L])
  n_obs <- as.integer(round(su))
  raw   <- unname(S[, 2L]) / su
  se    <- ifelse(n_obs > 1L & unname(S[, 5L]) == 0, sqrt(unname(S[, 3L])) / su, NA_real_)
  nonu  <- unname(S[, 4L]) / su
  csd   <- ifelse(is.na(se), 0, se * sqrt(n_obs))
  lift  <- if (cent_prior_m > 0) raw * n_obs / (n_obs + cent_prior_m) else raw

  tibble::tibble(
    token               = tok,
    centrality_lift     = lift,
    cent_se             = se,
    n_cent_obs          = n_obs,
    centrality_lift_raw = raw,
    cent_nonuser_mean   = nonu,
    cent_ci_lo          = lift - 1.96 * se,
    cent_ci_hi          = lift + 1.96 * se,
    cent_sd             = csd
  )
}
