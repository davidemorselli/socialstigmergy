#' Inspect Negative Pooled-Lift "Decay Cloud" (Simpson's Paradox Diagnostic)
#'
#' Audits tokens exhibiting strongly negative pooled exposure lift
#' (`exposure_lift_pooled <= max_pooled_lift`) to diagnose whether the negative
#' cloud reflects genuine avoidance or a pooled-wave decay artifact (Simpson's
#' Paradox from early-peaking tokens that collapse in later periods).
#'
#' @param obj An object of class `"empirical_stigmergy"` returned by
#'   [score_stigmergy()].
#' @param max_pooled_lift Numeric upper threshold on `exposure_lift_pooled`
#'   defining the negative cloud. Defaults to `-3.0`.
#' @param top_n Integer number of most-negative tokens to include in detailed
#'   wave breakdowns. Defaults to `20L`.
#' @param plot Logical; if `TRUE` (default), prints the diagnostic comparison
#'   and trajectory plots.
#'
#' @return A list with elements:
#' \describe{
#'   \item{table}{Tibble of tokens in the negative pooled-lift cloud with their
#'     within-wave lift and compact reach trajectories.}
#'   \item{tokens}{Character vector of the top `top_n` tokens in the cloud.}
#'   \item{wave_detail}{Wave-by-wave raw exposed vs. unexposed adoption
#'     breakdown for `tokens`.}
#'   \item{plots}{Named list of `ggplot` objects (`simpson` and
#'     `trajectories`).}
#' }
#'
#' @seealso [score_stigmergy()], [inspect_high_centrality_candidates()],
#'   [permute_stigmergy_db()]
#' @export
inspect_decay_cloud <- function(obj, max_pooled_lift = -3.0, top_n = 20L, plot = TRUE) {
  if (!inherits(obj, "empirical_stigmergy")) stop("`obj` must be of class 'empirical_stigmergy'.")
  p <- obj$params

  traj_str <- obj$token_wave_stats |>
    dplyr::arrange(.data$token, .data$wave) |>
    dplyr::group_by(.data$token) |>
    dplyr::summarise(
      reach_trajectory = paste(sprintf("%.1f%%", .data$reach * 100), collapse = " -> "),
      .groups = "drop"
    )

  cloud_tbl <- obj$ranking |>
    dplyr::filter(.data$exposure_lift_pooled <= max_pooled_lift) |>
    dplyr::left_join(traj_str, by = "token") |>
    dplyr::arrange(.data$exposure_lift_pooled) |>
    dplyr::select(
      "token", "total_users", "peak_wave",
      "exposure_lift_pooled", "exposure_lift_within",
      "n_exp_total", "n_exp_adopt", "n_tot_adopt",
      "log_fold_change", "reach_gain", "reach_trajectory"
    )

  top_toks <- utils::head(cloud_tbl$token, top_n)

  wave_detail <- obj$exposure_wave_stats |>
    dplyr::filter(.data$token %in% top_toks) |>
    dplyr::mutate(
      period = p$period_labels[.data$wave],
      p_exp_raw = ifelse(.data$n_exp_total_w > 0, .data$n_exp_adopt_w / .data$n_exp_total_w, NA_real_),
      p_unexp_raw = ifelse(.data$n_unexp_total_w > 0, .data$n_unexp_adopt_w / .data$n_unexp_total_w, NA_real_)
    ) |>
    dplyr::select(
      "token", "period", "n_exp_total_w", "n_exp_adopt_w",
      "n_unexp_total_w", "n_unexp_adopt_w", "p_exp_raw", "p_unexp_raw"
    )

  rk <- obj$ranking |>
    dplyr::mutate(in_cloud = .data$exposure_lift_pooled <= max_pooled_lift)

  p_simpson <- ggplot2::ggplot(
    rk,
    ggplot2::aes(x = .data$exposure_lift_pooled, y = .data$exposure_lift_within, color = .data$in_cloud)
  ) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "gray50") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "gray50") +
    ggplot2::geom_point(alpha = 0.65, size = 1.8) +
    ggplot2::scale_color_manual(values = c("FALSE" = "gray75", "TRUE" = "#7570b3")) +
    ggplot2::labs(
      title = "Pooled vs. Within-Wave Exposure Lift (Simpson's Paradox Test)",
      subtitle = "Purple cloud collapsing toward y = 0 confirms pooled-wave decay artifact",
      x = "Pooled EB Exposure Lift (across all waves)",
      y = "Within-Wave EB Exposure Lift (wave-stratified)",
      color = sprintf("Pooled <= %g", max_pooled_lift)
    ) +
    ggplot2::theme_minimal(base_size = 11)

  show_toks <- utils::head(top_toks, 8L)
  p_traj <- obj$token_wave_stats |>
    dplyr::filter(.data$token %in% show_toks) |>
    ggplot2::ggplot(ggplot2::aes(x = .data$wave, y = .data$reach * 100, color = .data$token)) +
    ggplot2::geom_line(linewidth = 1.2) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::scale_x_continuous(breaks = seq_len(p$T_waves), labels = p$period_labels) +
    ggplot2::labs(
      title = "Period Trajectories of Most Negative Pooled-Lift Tokens",
      subtitle = "Early spike (unexposed adopters) -> next-period drop (exposed non-adopters)",
      x = "Period",
      y = "Active Authors (%)",
      color = "Token"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  if (isTRUE(plot)) {
    if (requireNamespace("patchwork", quietly = TRUE)) {
      print(patchwork::wrap_plots(p_simpson, p_traj, ncol = 2))
    } else {
      print(p_simpson)
      print(p_traj)
    }
  }

  list(
    table = cloud_tbl,
    tokens = top_toks,
    wave_detail = wave_detail,
    plots = list(simpson = p_simpson, trajectories = p_traj)
  )
}

#' Inspect High-Centrality Non-Detected Candidates
#'
#' Identifies background (non-detected) tokens that nevertheless exhibit
#' positive exposure lift and elevated lagged centrality lift versus same-wave
#' non-users -- potentially indicating sub-community stigmergic cues -- and
#' reports which detection gate(s) disqualified each candidate alongside 95%
#' standard-error intervals.
#'
#' @param obj An object of class `"empirical_stigmergy"` returned by
#'   [score_stigmergy()].
#' @param min_cent_x1k Minimum lagged centrality lift versus same-wave non-users
#'   (multiplied by 1,000). Defaults to `0.40`.
#' @param min_exp Minimum capped exposure lift (strictly greater than
#'   `min_exp`). Defaults to `0.0`.
#' @param min_cent_obs Minimum number of lagged user-period observations
#'   (`n_cent_obs`) to include. Defaults to `1L`.
#' @param top_n Integer number of top candidates to plot and return in
#'   `$tokens`. Defaults to `25L`.
#' @param plot Logical; if `TRUE` (default) and at least one candidate is found,
#'   prints the precision vs. sample-size plot.
#'
#' @return A list with elements:
#' \describe{
#'   \item{table}{Tibble of all matching non-detected candidates sorted by
#'     descending `cent_x1k`, including `failed_gates` and reach trajectories.}
#'   \item{tokens}{Character vector of the top `top_n` candidate tokens.}
#'   \item{plot}{A `ggplot` object showing `cent_x1k` (+/- 1.96 SE) against
#'     `n_cent_obs`.}
#' }
#'
#' @seealso [score_stigmergy()], [inspect_decay_cloud()],
#'   [permute_stigmergy_db()]
#' @export
inspect_high_centrality_candidates <- function(
    obj,
    min_cent_x1k = 0.40,
    min_exp = 0.0,
    min_cent_obs = 1L,
    top_n = 25L,
    plot = TRUE
) {
  if (!inherits(obj, "empirical_stigmergy")) stop("`obj` must be of class 'empirical_stigmergy'.")

  traj_str <- obj$token_wave_stats |>
    dplyr::arrange(.data$token, .data$wave) |>
    dplyr::group_by(.data$token) |>
    dplyr::summarise(
      reach_trajectory = paste(sprintf("%.1f%%", .data$reach * 100), collapse = " -> "),
      .groups = "drop"
    )

  cands <- obj$ranking |>
    dplyr::filter(
      !.data$detected,
      .data$exposure_lift > min_exp,
      (.data$centrality_lift * 1000) >= min_cent_x1k,
      .data$n_cent_obs >= min_cent_obs
    ) |>
    dplyr::left_join(traj_str, by = "token")

  gate_cols <- list(
    pass_score = "score",
    pass_lfc   = "lfc",
    pass_reach = "reach_gain",
    pass_exp   = "exp_lift",
    pass_cent  = "cent_lift"
  )
  failed_vec <- if (nrow(cands) == 0L) {
    character(0)
  } else {
    vapply(seq_len(nrow(cands)), function(i) {
      parts <- unlist(lapply(names(gate_cols), function(col) {
        if (isFALSE(cands[[col]][i])) gate_cols[[col]] else NULL
      }))
      paste(parts, collapse = " + ")
    }, character(1))
  }

  cands <- cands |>
    dplyr::mutate(
      failed_gates = failed_vec,
      cent_x1k = .data$centrality_lift * 1000,
      cent_se_x1k = .data$cent_se * 1000,
      cent_ci_lo = .data$cent_x1k - 1.96 * .data$cent_se_x1k,
      cent_ci_hi = .data$cent_x1k + 1.96 * .data$cent_se_x1k
    ) |>
    dplyr::arrange(dplyr::desc(.data$cent_x1k))

  top_df <- utils::head(cands, top_n)
  eb_df <- dplyr::filter(top_df, !is.na(.data$cent_ci_lo), !is.na(.data$cent_ci_hi))

  p_precision <- ggplot2::ggplot(
    top_df,
    ggplot2::aes(x = .data$n_cent_obs, y = .data$cent_x1k, color = .data$failed_gates)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "gray50") +
    ggplot2::geom_errorbar(
      data = eb_df,
      ggplot2::aes(ymin = .data$cent_ci_lo, ymax = .data$cent_ci_hi),
      width = 0.05, alpha = 0.5
    ) +
    ggplot2::geom_point(ggplot2::aes(size = pmax(0.5, .data$exposure_lift)), alpha = 0.9) +
    ggplot2::scale_x_log10() +
    ggplot2::labs(
      title = "Upper-Right Gray Candidates: Centrality Lift vs. Sample Size",
      subtitle = "Right side with narrow error bars above 0 = robust sub-community cues; left side = small-N noise",
      x = "Lagged User-Period Observations (n_cent_obs, log10 scale)",
      y = "Gain in Connections vs. Non-Users x 1,000 (+/- 1.96 SE)",
      color = "Disqualified By",
      size = "Exposure Lift"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p_precision <- p_precision + ggrepel::geom_text_repel(
      ggplot2::aes(label = .data$token),
      size = 3.1, fontface = "bold", max.overlaps = 20, show.legend = FALSE
    )
  } else {
    p_precision <- p_precision + ggplot2::geom_text(
      ggplot2::aes(label = .data$token),
      vjust = -0.8, size = 3.1, show.legend = FALSE
    )
  }

  if (isTRUE(plot) && nrow(top_df) > 0L) print(p_precision)

  list(
    table = cands |> dplyr::select(dplyr::any_of(c(
      "token", "failed_gates", "stigmergy_score", "total_users", "n_cent_obs",
      "cent_x1k", "cent_se_x1k", "exposure_lift", "exposure_lift_lo",
      "exposure_lift_within", "log_fold_change", "reach_gain", "reach_trajectory"
    ))),
    tokens = top_df$token,
    plot = p_precision
  )
}
