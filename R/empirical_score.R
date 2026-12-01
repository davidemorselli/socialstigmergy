#' Stage 2: Fast In-Memory Stigmergy Scoring and Signal Detection
#'
#' Computes text amplification, reach gain, temporal trend, empirical-Bayes
#' exposure lift (both pooled and within-wave), lagged centrality lift, a
#' winsorized composite `stigmergy_score`, and multi-gate signal flags from a
#' precomputed `"stigmergy_base"` object.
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
#'   words; lower it (e.g., `1`–`2`) if your network is sparse.
#' @param cent_prior_m Non-negative optional empirical-Bayes shrinkage prior
#'   pulling small-sample centrality lifts toward zero. Defaults to `0.0`.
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
#' @param min_centrality_lift Minimum required within-author gain in normalized
#'   degree/strength share at period `t` after using the word at `t - 1`
#'   (default `0.0`, disqualifying words linked to a loss of connectivity).
#'   **Note on scale:** this threshold is in raw share units, *not* multiplied
#'   by 1,000 like the plot y-axis and summary table (to require +0.1 on the
#'   plot, pass `0.0001`). Set to `-Inf` to detect pure peer-to-peer contagion
#'   regardless of centrality gains.
#'
#' @return An S3 object of class `"empirical_stigmergy"` containing:
#' \describe{
#'   \item{db_path}{Path to the persistent DuckDB database (if retained).}
#'   \item{params}{Combined list of Stage 1 metadata and Stage 2 scoring
#'     parameters.}
#'   \item{detected_tokens}{Character vector of tokens passing all detection
#'     gates.}
#'   \item{ranking}{Tibble of all valid vocabulary tokens ranked by descending
#'     `stigmergy_score`, with all component metrics and pass/fail flags.}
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
    min_centrality_lift = 0.0
) {
  if (!inherits(base, "stigmergy_base")) stop("`base` must be created by compute_stigmergy_base_db().")
  exposure_mode <- match.arg(exposure_mode)
  if (eb_prior_m <= 0) stop("`eb_prior_m` must be > 0.")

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

  # 2. Both Pooled AND Within-Wave Empirical-Bayes Exposure Lift
  if (isTRUE(m$has_exposure) && nrow(base$exposure_wave_stats) > 0L) {
    ew <- base$exposure_wave_stats |>
      dplyr::mutate(
        p0_w      = ifelse(.data$M_elig_tok_w > 0, .data$n_tot_adopt_w / .data$M_elig_tok_w, 0),
        p_exp_w   = (.data$n_exp_adopt_w + eb_prior_m * .data$p0_w) / (.data$n_exp_total_w + eb_prior_m),
        p_unexp_w = (.data$n_unexp_adopt_w + eb_prior_m * .data$p0_w) / (.data$n_unexp_total_w + eb_prior_m),
        valid_w   = (.data$n_tot_adopt_w > 0) & (.data$n_exp_total_w > 0) & (.data$n_unexp_total_w > 0) & (.data$p0_w > 0),
        lift_w    = ifelse(.data$valid_w, log2(.data$p_exp_w / .data$p_unexp_w), 0),
        wt_w      = ifelse(.data$valid_w, .data$n_exp_total_w, 0)
      )

    exp_within <- ew |>
      dplyr::group_by(.data$token) |>
      dplyr::summarise(
        exposure_lift_within = ifelse(sum(.data$wt_w) > 0, sum(.data$wt_w * .data$lift_w) / sum(.data$wt_w), 0),
        n_valid_exp_waves = sum(.data$valid_w),
        .groups = "drop"
      )

    exp_pooled <- ew |>
      dplyr::group_by(.data$token) |>
      dplyr::summarise(
        M_elig_tok    = sum(.data$M_elig_tok_w),
        n_exp_total   = sum(.data$n_exp_total_w),
        n_exp_adopt   = sum(.data$n_exp_adopt_w),
        n_tot_adopt   = sum(.data$n_tot_adopt_w),
        n_unexp_total = sum(.data$n_unexp_total_w),
        n_unexp_adopt = sum(.data$n_unexp_adopt_w),
        .groups = "drop"
      ) |>
      dplyr::mutate(
        p0            = ifelse(.data$M_elig_tok > 0, .data$n_tot_adopt / .data$M_elig_tok, 0),
        p_adopt_exp   = (.data$n_exp_adopt + eb_prior_m * .data$p0) / (.data$n_exp_total + eb_prior_m),
        p_adopt_unexp = (.data$n_unexp_adopt + eb_prior_m * .data$p0) / (.data$n_unexp_total + eb_prior_m),
        exposure_lift_pooled = ifelse(
          .data$n_tot_adopt <= 0 | .data$n_exp_total <= 0 | .data$n_unexp_total <= 0 | .data$p0 <= 0,
          0, log2(.data$p_adopt_exp / .data$p_adopt_unexp)
        )
      )

    exposure_metrics <- exp_pooled |>
      dplyr::left_join(exp_within, by = "token") |>
      dplyr::mutate(
        exposure_lift = if (exposure_mode == "within_wave") .data$exposure_lift_within else .data$exposure_lift_pooled
      )
  } else {
    exposure_metrics <- tibble::tibble(
      token = base$valid_vocab$token,
      n_exp_total = 0, n_exp_adopt = 0, n_tot_adopt = 0,
      p_adopt_exp = NA_real_, p_adopt_unexp = NA_real_,
      exposure_lift_pooled = 0, exposure_lift_within = 0,
      n_valid_exp_waves = 0L, exposure_lift = 0
    )
  }

  # 3. Centrality lift with optional EB shrinkage + standard errors
  cent_metrics <- base$valid_vocab |>
    dplyr::select("token") |>
    dplyr::left_join(base$centrality_stats, by = "token") |>
    dplyr::mutate(
      n_cent_obs = tidyr::replace_na(as.integer(.data$n_cent_obs), 0L),
      centrality_lift_raw = tidyr::replace_na(.data$centrality_lift_raw, 0),
      cent_sd = tidyr::replace_na(.data$cent_sd, 0),
      cent_se = ifelse(.data$n_cent_obs > 1L, .data$cent_sd / sqrt(.data$n_cent_obs), NA_real_),
      centrality_lift = if (cent_prior_m > 0) {
        (.data$n_cent_obs * .data$centrality_lift_raw) / (.data$n_cent_obs + cent_prior_m)
      } else {
        .data$centrality_lift_raw
      }
    )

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
      z_exp   = if (m$has_exposure) safe_z(.data$exposure_lift) else 0,
      z_cent  = if (m$has_cent_lift) safe_z(.data$centrality_lift) else 0,
      stigmergy_score = (.data$z_lfc + .data$z_reach + .data$z_trend + .data$z_exp + .data$z_cent) / n_comp,
      pass_score = .data$stigmergy_score >= score_threshold,
      pass_lfc   = .data$log_fold_change >= min_lfc,
      pass_reach = .data$reach_gain >= min_reach_gain,
      pass_exp   = !m$has_exposure | (.data$exposure_lift >= min_exposure_lift),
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
    min_centrality_lift = min_centrality_lift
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
