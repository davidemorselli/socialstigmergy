#' Plot Diagnostic Dashboard for Empirical Stigmergy Results
#'
#' Builds and optionally prints a multi-panel diagnostic dashboard for an
#' `"empirical_stigmergy"` object: (1) Growth vs. Reach scatter plot,
#' (2) Exposure Lift vs. Lagged Centrality Lift scatter plot, (3) Period-level
#' adoption trajectories, (4) Author-level vocabulary entropy trajectory, and
#' (5) Permutation null-interval comparison (when [permute_stigmergy_db()] has
#' been run).
#'
#' @param obj An object of class `"empirical_stigmergy"` returned by
#'   [score_stigmergy()] or [permute_stigmergy_db()].
#' @param print_plots Logical; if `TRUE` (default), prints the plots to the
#'   active graphics device.
#'
#' @return Invisibly returns a named list of `ggplot` objects: `detection`,
#'   `network`, `adoption`, `entropy`, and `permutation` (`NULL` if not
#'   permuted).
#'
#' @seealso [score_stigmergy()], [permute_stigmergy_db()],
#'   [summary.empirical_stigmergy()]
#' @export
plot_stigmergy_dashboard <- function(obj, print_plots = TRUE) {
  if (!inherits(obj, "empirical_stigmergy")) stop("`obj` must be of class 'empirical_stigmergy'.")
  p <- obj$params
  rk <- obj$ranking
  det_tokens <- obj$detected_tokens

  scope_lbl <- if (isTRUE(p$core_network_only)) "Core Only" else "Full Corpus"
  wt_lbl    <- if (isTRUE(p$unweighted)) "Unweighted" else "Weighted"
  exp_lbl   <- if (p$exposure_mode == "within_wave") "Peer-to-Peer Spread (Within-Wave)" else "Peer-to-Peer Spread (Pooled)"

  rk_plot <- rk |>
    dplyr::mutate(status = ifelse(.data$detected, "Detected Signal", "Background")) |>
    dplyr::arrange(.data$detected)

  label_df <- if (length(det_tokens) > 0L) {
    dplyr::filter(rk_plot, .data$detected) |>
      dplyr::arrange(dplyr::desc(.data$stigmergy_score)) |>
      utils::head(15)
  } else {
    rk_plot |>
      dplyr::arrange(dplyr::desc(.data$stigmergy_score)) |>
      utils::head(5)
  }

  add_lbl <- function(data) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      ggrepel::geom_text_repel(
        data = data,
        ggplot2::aes(label = .data$token),
        size = 3.1, fontface = "bold", max.overlaps = 20, show.legend = FALSE
      )
    } else {
      ggplot2::geom_text(
        data = data,
        ggplot2::aes(label = .data$token),
        vjust = -0.9, size = 3.1, fontface = "bold", show.legend = FALSE
      )
    }
  }

  p_detection <- ggplot2::ggplot(
    rk_plot,
    ggplot2::aes(x = .data$log_fold_change, y = .data$reach_gain * 100, color = .data$status)
  ) +
    ggplot2::geom_point(ggplot2::aes(size = pmax(0.5, .data$stigmergy_score)), alpha = 0.85) +
    add_lbl(label_df) +
    ggplot2::scale_color_manual(values = c("Background" = "gray72", "Detected Signal" = "#d95f02")) +
    ggplot2::labs(
      title = "Empirical Stigmergy Detection (Growth vs. Reach)",
      subtitle = sprintf(
        "%s | %s (%s) | Authors = %d | Overlap = %d (%.1f%%)",
        scope_lbl, p$edge_mode, wt_lbl, p$n_text_authors, p$n_overlap_users, p$overlap_pct_text
      ),
      x = "Word Growth (Log2 Fold-Change)",
      y = "Author Reach Gain (% pts)",
      color = "Classification",
      size = "Score"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  cent_ylab <- if (p$edge_mode == "undirected") {
    if (p$unweighted) "Gain in Connections vs. Non-Users (x 1,000)" else "Gain in Weighted Connections vs. Non-Users (x 1,000)"
  } else {
    if (p$unweighted) "Gain in Incoming Connections vs. Non-Users (x 1,000)" else "Gain in Incoming Interactions vs. Non-Users (x 1,000)"
  }

  p_network <- ggplot2::ggplot(
    rk_plot,
    ggplot2::aes(x = .data$exposure_lift, y = .data$centrality_lift * 1000, color = .data$status)
  ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "gray50") +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "gray50") +
    ggplot2::geom_point(ggplot2::aes(size = pmax(0.5, .data$stigmergy_score)), alpha = 0.85) +
    add_lbl(label_df) +
    ggplot2::scale_color_manual(values = c("Background" = "gray72", "Detected Signal" = "#d95f02")) +
    ggplot2::labs(
      title = "Network-Mediated Convergence vs. Lagged Centrality Lift",
      subtitle = sprintf(
        "%s | Mode = %s | EB m = %g | Eligible user-periods = %d",
        wt_lbl, p$exposure_mode, p$eb_prior_m, p$n_eligible_uw
      ),
      x = exp_lbl,
      y = cent_ylab,
      color = "Classification",
      size = "Score"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  det_toks <- utils::head(det_tokens, 5)
  bg_toks <- utils::head(setdiff(rk$token, det_toks), 4)
  traj <- obj$token_wave_stats |> dplyr::mutate(reach_pct = .data$reach * 100)

  p_adoption <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = dplyr::filter(traj, .data$token %in% bg_toks),
      ggplot2::aes(x = .data$wave, y = .data$reach_pct, group = .data$token),
      color = "gray65", linetype = "dashed", linewidth = 0.75, alpha = 0.85
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq_len(p$T_waves),
      labels = p$period_labels,
      expand = ggplot2::expansion(mult = c(0.05, 0.30))
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      title = sprintf("Diffusion Across Periods (%s)", scope_lbl),
      subtitle = if (length(det_toks) > 0L) paste("Detected:", paste(det_toks, collapse = ", ")) else "NONE detected",
      x = "Period",
      y = "Active Authors Using Word (%)"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  if (length(det_toks) > 0L) {
    det_df <- dplyr::filter(traj, .data$token %in% det_toks)
    p_adoption <- p_adoption +
      ggplot2::labs(color = "Detected Signal") +
      ggplot2::geom_line(
        data = det_df,
        ggplot2::aes(x = .data$wave, y = .data$reach_pct, color = .data$token),
        linewidth = 1.5
      ) +
      ggplot2::geom_point(
        data = det_df,
        ggplot2::aes(x = .data$wave, y = .data$reach_pct, color = .data$token),
        size = 2.4
      ) +
      ggplot2::geom_text(
        data = dplyr::filter(det_df, .data$wave == p$T_waves),
        ggplot2::aes(x = .data$wave, y = .data$reach_pct, label = .data$token, color = .data$token),
        hjust = -0.12, size = 3.2, fontface = "bold", show.legend = FALSE
      )
  }

  ent_df <- obj$entropy_summary |>
    dplyr::mutate(
      ymin = pmax(0, .data$mean_entropy - .data$sd_entropy),
      ymax = if (p$normalize_entropy) pmin(1, .data$mean_entropy + .data$sd_entropy) else .data$mean_entropy + .data$sd_entropy
    )

  p_entropy <- ggplot2::ggplot(ent_df, ggplot2::aes(x = .data$wave, y = .data$mean_entropy)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax), fill = "#2c7fb8", alpha = 0.2) +
    ggplot2::geom_hline(yintercept = p$H_W, linetype = "dashed", color = "gray40", linewidth = 0.8) +
    ggplot2::geom_line(color = "#2c7fb8", linewidth = 1.15) +
    ggplot2::geom_point(color = "#2c7fb8", size = 2.4) +
    ggplot2::annotate(
      "text",
      x = p$T_waves, y = p$H_W,
      label = sprintf("Corpus H(W) = %.2f", p$H_W),
      hjust = 1, vjust = 1.4, size = 3.2, color = "gray35"
    ) +
    ggplot2::scale_x_continuous(breaks = seq_len(p$T_waves), labels = p$period_labels) +
    ggplot2::labs(
      title = sprintf("Author-Level Vocabulary Entropy (%s)", scope_lbl),
      subtitle = "Mean +/- 1 SD across active authors",
      x = "Period",
      y = if (p$normalize_entropy) "Vocabulary Diversity (0-1)" else "Vocabulary Diversity (bits)"
    ) +
    ggplot2::theme_minimal(base_size = 11)
  if (p$normalize_entropy) p_entropy <- p_entropy + ggplot2::scale_y_continuous(limits = c(0, 1))

  p_perm <- NULL
  if (!is.null(obj$permutation)) {
    pt <- obj$permutation$results |>
      dplyr::left_join(rk |> dplyr::select("token", "stigmergy_score"), by = "token") |>
      dplyr::arrange(dplyr::desc(.data$stigmergy_score)) |>
      utils::head(25)
    tok_ord <- rev(pt$token)
    perm_long <- dplyr::bind_rows(
      pt |> dplyr::transmute(
        token = factor(.data$token, levels = tok_ord),
        metric = "EB Exposure Lift",
        obs = .data$exp_obs_perm,
        null_mean = .data$exp_null_mean,
        null_lo = .data$exp_null_lo,
        null_hi = .data$exp_null_hi,
        sig = dplyr::case_when(
          !is.na(.data$p_exp_fdr) & .data$p_exp_fdr < 0.05 ~ "FDR < 0.05",
          !is.na(.data$p_exp) & .data$p_exp < 0.05 ~ "Raw p < 0.05",
          TRUE ~ "n.s."
        )
      ),
      pt |> dplyr::transmute(
        token = factor(.data$token, levels = tok_ord),
        metric = cent_ylab,
        obs = .data$cent_obs_perm * 1000,
        null_mean = .data$cent_null_mean * 1000,
        null_lo = .data$cent_null_lo * 1000,
        null_hi = .data$cent_null_hi * 1000,
        sig = dplyr::case_when(
          !is.na(.data$p_cent_fdr) & .data$p_cent_fdr < 0.05 ~ "FDR < 0.05",
          !is.na(.data$p_cent) & .data$p_cent < 0.05 ~ "Raw p < 0.05",
          TRUE ~ "n.s."
        )
      )
    ) |>
      dplyr::filter(!is.na(.data$obs))

    null_lbl <- obj$permutation$null_model
    if (is.null(null_lbl) || !nzchar(null_lbl)) null_lbl <- obj$permutation$rewire_engine
    if (is.null(null_lbl) || !nzchar(null_lbl)) null_lbl <- "token sets shuffled within strata"

    p_perm <- ggplot2::ggplot(perm_long, ggplot2::aes(y = .data$token)) +
      ggplot2::geom_segment(
        ggplot2::aes(x = .data$null_lo, xend = .data$null_hi, yend = .data$token),
        color = "gray65", linewidth = 2.6, alpha = 0.7
      ) +
      ggplot2::geom_point(ggplot2::aes(x = .data$null_mean), color = "gray35", shape = "|", size = 3.5) +
      ggplot2::geom_point(ggplot2::aes(x = .data$obs, color = .data$sig), size = 3.0) +
      ggplot2::facet_wrap(~ metric, scales = "free_x") +
      ggplot2::scale_color_manual(values = c("FDR < 0.05" = "#d95f02", "Raw p < 0.05" = "#2c7fb8", "n.s." = "gray50")) +
      ggplot2::labs(
        title = "Observed Network Lifts vs. 95% Null Intervals (token sets shuffled among authors)",
        subtitle = sprintf(
          "B = %d | Mode = %s | Null: %s",
          obj$permutation$n_perm, obj$permutation$exposure_mode, null_lbl
        ),
        x = "Metric Value",
        y = NULL,
        color = "Significance"
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(axis.text.y = ggplot2::element_text(face = "bold"))
  }

  plots <- list(
    detection = p_detection,
    network = p_network,
    adoption = p_adoption,
    entropy = p_entropy,
    permutation = p_perm
  )

  if (isTRUE(print_plots)) {
    if (requireNamespace("patchwork", quietly = TRUE)) {
      print(patchwork::wrap_plots(p_detection, p_network, p_adoption, p_entropy, ncol = 2))
    } else {
      print(p_detection)
      print(p_network)
      print(p_adoption)
      print(p_entropy)
    }
    if (!is.null(p_perm)) print(p_perm)
  }
  invisible(plots)
}

#' Plot Method for `empirical_stigmergy` Objects
#'
#' @param x An object of class `"empirical_stigmergy"`.
#' @param ... Additional arguments passed to [plot_stigmergy_dashboard()].
#'
#' @return Invisibly returns the list of `ggplot` objects from
#'   [plot_stigmergy_dashboard()].
#' @export
plot.empirical_stigmergy <- function(x, ...) {
  plot_stigmergy_dashboard(x, ...)
}

#' Summary Method for `empirical_stigmergy` Objects
#'
#' Prints dataset diagnostics, detected tokens, and the top-ranked token table,
#' and optionally displays the diagnostic dashboard via
#' [plot_stigmergy_dashboard()].
#'
#' @param object An object of class `"empirical_stigmergy"`.
#' @param plot Logical; if `TRUE` (default), prints the diagnostic dashboard.
#' @param top_n Integer number of top-ranked tokens to display. Defaults to `15`.
#' @param ... Unused.
#'
#' @return Invisibly returns `object$ranking`.
#' @export
summary.empirical_stigmergy <- function(object, plot = TRUE, top_n = 15, ...) {
  p <- object$params
  cat("==========================================================================\n")
  cat(sprintf(
    "Stigmergy Summary | %s | %s (%s) | Exposure: %s\n",
    ifelse(p$core_network_only, "CORE ONLY", "FULL CORPUS"),
    p$edge_mode, ifelse(p$unweighted, "unweighted", "weighted"), p$exposure_mode
  ))
  cat("==========================================================================\n")
  cat(sprintf(
    "Authors: %d | Edges: %d | Overlap: %d (%.1f%%) | Vocab: %d | H(W): %.3f\n",
    p$n_text_authors, p$n_rts, p$n_overlap_users, p$overlap_pct_text, p$K_vocab, p$H_W
  ))
  cat("Detected:", if (length(object$detected_tokens) > 0L) paste(object$detected_tokens, collapse = ", ") else "NONE", "\n\n")

  cols <- c(
    "token", "stigmergy_score", "detected", "total_users", "log_fold_change",
    "reach_gain", "exposure_lift", "exposure_lift_lo", "exposure_lift_within",
    "centrality_lift", "n_cent_obs"
  )
  if (!is.null(object$permutation)) cols <- c(cols, "p_exp_fdr", "p_cent_fdr")

  tbl <- object$ranking |>
    dplyr::select(dplyr::any_of(cols)) |>
    utils::head(top_n)
  if ("centrality_lift" %in% names(tbl)) {
    tbl <- dplyr::mutate(tbl, centrality_lift = .data$centrality_lift * 1000)
  }
  tbl <- dplyr::mutate(tbl, dplyr::across(dplyr::where(is.numeric), ~ round(.x, 3)))
  print(as.data.frame(tbl), row.names = FALSE)

  if (isTRUE(plot)) plot_stigmergy_dashboard(object, print_plots = TRUE)
  invisible(object$ranking)
}
