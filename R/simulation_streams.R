#' Simulate Longitudinal Stigmergic Text Streams on a Small-World Network
#'
#' Runs an agent-based longitudinal simulation of text production, quoting,
#' environmental trace deposition/evaporation, and endogenous network weight
#' attraction on a small-world network. Supports three simulation regimes:
#' \describe{
#'   \item{`"hidden"`}{Selects `n_hidden` ordinary Zipfian vocabulary words as
#'     secret reactive tokens, then applies [detect_stigmergic_tokens()] blindly
#'     to test recovery against ground truth.}
#'   \item{`"emergent"`}{Assigns equal potential reactivity to all vocabulary
#'     tokens with surprise-driven trace deposition (spontaneous symmetry
#'     breaking), followed by blind post-hoc detection.}
#'   \item{`"seeded"`}{Injects an identical count (`seed_count`) of a reactive
#'     signal token (`"SIG_A"`) and an inert control token (`"CTRL_B"`) into
#'     `seed_nodes` in Wave 1 and tracks their comparative diffusion.}
#' }
#'
#' @param N Integer number of nodes (agents). Defaults to `25`.
#' @param T_waves Integer number of longitudinal waves. Defaults to `15`.
#' @param steps_per_wave Integer number of text-generation/quoting steps per
#'   wave. Defaults to `750`.
#' @param lambda Positive numeric Poisson mean for the number of words emitted
#'   per step. Defaults to `3`.
#' @param vocab_size Integer size of the baseline Zipfian background vocabulary.
#'   Defaults to `200`.
#' @param mode Simulation regime: `"hidden"` (default), `"emergent"`, or
#'   `"seeded"`.
#' @param n_hidden Integer number of secret reactive tokens when
#'   `mode = "hidden"`. Defaults to `1L`.
#' @param hidden_rank_range Length-2 integer vector specifying the inclusive
#'   Zipf rank range from which hidden reactive tokens are sampled when
#'   `mode = "hidden"`. Defaults to `c(30L, 90L)`.
#' @param surprise_thresh Numeric z-excess threshold above baseline Zipfian
#'   expectations required to deposit environmental trace when
#'   `mode = "emergent"`. Defaults to `2.2`.
#' @param seed_nodes Integer vector of node IDs seeded with `"SIG_A"` and
#'   `"CTRL_B"` in Wave 1 when `mode = "seeded"`. Defaults to `c(1L, 2L)`.
#' @param seed_count Integer count of `"SIG_A"` and `"CTRL_B"` tokens injected
#'   per seed node in Wave 1 when `mode = "seeded"`. Defaults to `10L`.
#' @param rho Numeric pheromone evaporation rate per wave in `[0, 1]`.
#' @param gamma Non-negative numeric environmental trace deposition strength.
#' @param tau_max Positive numeric saturation ceiling (attention cap).
#' @param K_sat Positive numeric half-saturation constant.
#' @param beta Non-negative numeric micro-amplification parameter (salience bias
#'   favoring trace-rich spans during quoting).
#' @param kappa Non-negative numeric macro-amplification parameter (network
#'   weight attraction toward signaling neighbors).
#' @param eta Numeric network weight adaptation speed per wave in `[0, 1]`.
#' @param self_weight Numeric baseline probability of fresh text generation
#'   (`i == j`) in `[0, 1]`.
#' @param normalize_entropy Logical; if `TRUE` (default), normalizes Shannon
#'   entropy by `log2(K_vocab)` onto `[0, 1]`.
#' @param score_threshold Numeric composite z-score cutoff passed to
#'   [detect_stigmergic_tokens()] in `"hidden"` and `"emergent"` modes.
#' @param seed Integer random seed for reproducibility (or `NULL` to leave the
#'   RNG state untouched). Defaults to `42`.
#'
#' @return An S3 object of class `"stigmergy"` containing `params`,
#'   `wave_streams`, `P_history`, `P_base`, `summary`, `node_panel`, `plots`,
#'   and (for `"hidden"` and `"emergent"` modes) `detection` and `hidden_truth`.
#'
#' @examples
#' sim <- simulate_stigmergic_streams(
#'   N = 12, T_waves = 6, steps_per_wave = 150,
#'   mode = "hidden", n_hidden = 1, seed = 101
#' )
#' summary(sim, plot = FALSE)
#'
#' @seealso [build_small_world_baseline()], [detect_stigmergic_tokens()],
#'   [summary.stigmergy()]
#' @export
simulate_stigmergic_streams <- function(
    N = 25,
    T_waves = 15,
    steps_per_wave = 750,
    lambda = 3,
    vocab_size = 200,
    mode = c("hidden", "emergent", "seeded"),
    n_hidden = 1L,
    hidden_rank_range = c(30L, 90L),
    surprise_thresh = 2.2,
    seed_nodes = c(1L, 2L),
    seed_count = 10L,
    rho = 0.25,
    gamma = 1.8,
    tau_max = 6.0,
    K_sat = 2.0,
    beta = 6.0,
    kappa = 12.0,
    eta = 0.65,
    self_weight = 0.45,
    normalize_entropy = TRUE,
    score_threshold = 2.5,
    seed = 42
) {
  mode <- match.arg(mode)
  if (rho < 0 || rho > 1) stop("rho must be between 0 and 1.")
  if (eta < 0 || eta > 1) stop("eta must be between 0 and 1.")
  if (self_weight < 0 || self_weight > 1) stop("self_weight must be between 0 and 1.")
  if (beta < 0 || kappa < 0 || gamma < 0) stop("beta, kappa, and gamma must be non-negative.")

  if (!is.null(seed)) set.seed(seed)

  if (mode == "seeded") {
    return(.simulate_seeded_stigmergy(
      N = N, T_waves = T_waves, steps_per_wave = steps_per_wave,
      lambda = lambda, vocab_size = vocab_size,
      seed_nodes = seed_nodes, seed_count = seed_count,
      rho = rho, gamma = gamma, tau_max = tau_max, K_sat = K_sat,
      beta = beta, kappa = kappa, eta = eta, self_weight = self_weight,
      normalize_entropy = normalize_entropy
    ))
  }

  # --- Blind Modes ("hidden" and "emergent") ---
  vocab <- paste0("w", seq_len(vocab_size))
  K_vocab <- length(vocab)

  W_probs <- 1 / seq_len(K_vocab)
  W_probs <- W_probs / sum(W_probs)
  H_W_raw <- -sum(W_probs * log2(W_probs))
  H_W <- if (isTRUE(normalize_entropy)) H_W_raw / log2(K_vocab) else H_W_raw

  reactivity <- stats::setNames(rep(0, K_vocab), vocab)
  hidden_truth <- character(0)

  if (mode == "hidden") {
    lo <- max(1L, hidden_rank_range[1])
    hi <- min(K_vocab, hidden_rank_range[2])
    hidden_idx <- sample(seq(lo, hi), size = min(n_hidden, hi - lo + 1L), replace = FALSE)
    hidden_truth <- vocab[hidden_idx]
    reactivity[hidden_truth] <- 1.0
  } else {
    reactivity[] <- 1.0
  }

  P_base <- build_small_world_baseline(N = N, k = 4, p_rewire = 0.15, self_weight = self_weight)
  P_0 <- diag(N)

  P_history <- vector("list", T_waves)
  wave_streams <- vector("list", T_waves)
  tau <- stats::setNames(rep(0, K_vocab), vocab)
  max_tau_end <- numeric(T_waves)
  mean_entropy <- numeric(T_waves)
  sd_entropy <- numeric(T_waves)

  calc_entropy <- function(stream) {
    if (length(stream) == 0) return(NA_real_)
    p <- table(stream) / length(stream)
    h <- -sum(p * log2(p))
    if (isTRUE(normalize_entropy)) h / log2(K_vocab) else h
  }

  for (t in seq_len(T_waves)) {
    P_active <- if (t == 1L) P_0 else P_history[[t - 1L]]
    p_vec <- as.vector(P_active) / sum(P_active)
    tau_eff <- (tau_max * tau) / (K_sat + tau)

    pair_indices <- sample.int(N * N, size = steps_per_wave, replace = TRUE, prob = p_vec)
    lengths <- stats::rpois(steps_per_wave, lambda = lambda)

    curr_wave <- replicate(N, character(0), simplify = FALSE)

    for (s in seq_len(steps_per_wave)) {
      idx <- pair_indices[s]
      i <- ((idx - 1L) %% N) + 1L
      j <- ((idx - 1L) %/% N) + 1L
      n <- lengths[s]
      if (n == 0L) next

      j_history <- if (t == 1L) character(0) else wave_streams[[t - 1L]][[j]]

      if (i == j || length(j_history) == 0L) {
        new_words <- sample(vocab, size = n, replace = TRUE, prob = W_probs)
      } else {
        hist_len <- length(j_history)
        w_scores <- 1 + beta * unname(tau_eff[j_history])

        if (hist_len >= n) {
          cs <- c(0, cumsum(w_scores))
          win_weights <- cs[(n + 1L):(hist_len + 1L)] - cs[1L:(hist_len - n + 1L)]
          start_pos <- sample.int(length(win_weights), size = 1L, prob = win_weights)
          new_words <- j_history[start_pos:(start_pos + n - 1L)]
        } else {
          new_words <- sample(j_history, size = n, replace = TRUE, prob = w_scores)
        }
      }
      curr_wave[[i]] <- c(curr_wave[[i]], new_words)
    }

    wave_streams[[t]] <- curr_wave

    all_words_t <- unlist(curr_wave, use.names = FALSE)
    total_words_t <- length(all_words_t)
    counts_t <- tabulate(match(all_words_t, vocab), nbins = K_vocab)

    if (mode == "hidden") {
      tau <- (1 - rho) * tau + gamma * reactivity * (counts_t / N)
    } else {
      expected_t <- total_words_t * W_probs
      z_excess <- pmax(0, (counts_t - expected_t) / sqrt(expected_t + 1) - surprise_thresh)
      tau <- (1 - rho) * tau + gamma * (z_excess / sqrt(N))
    }

    max_tau_end[t] <- max(tau)
    tau_eff_now <- (tau_max * tau) / (K_sat + tau)

    node_salience <- sapply(curr_wave, function(st) {
      if (length(st) == 0) return(0)
      mean(unname(tau_eff_now[st])) / tau_max
    })

    P_prev <- if (t == 1L) P_base else P_history[[t - 1L]]
    P_target <- P_base

    for (i in seq_len(N)) {
      off_idx <- setdiff(seq_len(N), i)
      boosted <- P_base[i, off_idx] * (1 + kappa * node_salience[off_idx])
      if (sum(boosted) > 0) {
        nbr_weights <- P_base[i, off_idx] / sum(P_base[i, off_idx])
        local_sal <- sum(nbr_weights * node_salience[off_idx])
        ext_pull <- min(0.85, (1 - self_weight) * (1 + 0.5 * kappa * local_sal))
        P_target[i, i] <- 1 - ext_pull
        P_target[i, off_idx] <- ext_pull * (boosted / sum(boosted))
      }
    }

    P_next <- (1 - eta) * P_prev + eta * P_target
    P_next <- P_next / rowSums(P_next)
    P_history[[t]] <- P_next

    node_entropies <- sapply(curr_wave, calc_entropy)
    mean_entropy[t] <- mean(node_entropies, na.rm = TRUE)
    sd_entropy[t] <- stats::sd(node_entropies, na.rm = TRUE)
  }

  detection <- detect_stigmergic_tokens(
    wave_streams = wave_streams,
    P_history = P_history,
    vocab = vocab,
    score_threshold = score_threshold
  )

  top_tok <- detection$ranking$token[1]
  n_detected <- length(detection$detected_tokens)

  wave_summary <- data.frame(
    wave = seq_len(T_waves),
    top_tok_share = detection$share_mat[, top_tok],
    top_tok_nodes = round(detection$reach_mat[, top_tok] * N),
    mean_entropy = mean_entropy,
    sd_entropy = sd_entropy,
    max_tau_end = max_tau_end
  )

  node_panel_list <- vector("list", T_waves)
  for (t in seq_len(T_waves)) {
    dens <- sapply(wave_streams[[t]], function(st) {
      if (length(st) == 0) return(0)
      mean(st == top_tok)
    })
    node_panel_list[[t]] <- data.frame(wave = t, node = seq_len(N), density = dens)
  }
  node_panel <- do.call(rbind, node_panel_list)

  param_label <- sprintf("Mode = %s | Beta = %g | Rho = %g | Kappa = %g", mode, beta, rho, kappa)

  rk <- detection$ranking
  rk$status <- ifelse(rk$detected, "Detected Signal", "Background")
  label_df <- if (n_detected > 0) rk[rk$detected, , drop = FALSE] else utils::head(rk, 3)

  p_detection <- ggplot2::ggplot(
    rk,
    ggplot2::aes(x = .data$log_fold_change, y = .data$reach_gain, color = .data$status)
  ) +
    ggplot2::geom_point(ggplot2::aes(size = pmax(0.5, .data$stigmergy_score)), alpha = 0.75) +
    ggplot2::geom_text(
      data = label_df,
      ggplot2::aes(label = .data$token),
      vjust = -0.8, size = 3.4, fontface = "bold", show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = c("Background" = "gray65", "Detected Signal" = "#d95f02")) +
    ggplot2::labs(
      title = "Blind Post-Hoc Stigmergy Detection",
      subtitle = param_label,
      x = "Share Amplification (Log2 Fold-Change)",
      y = "Network Reach Gain (Delta Active Nodes)",
      color = "Classification",
      size = "Score"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  show_toks <- unique(c(detection$detected_tokens, utils::head(rk$token, 4)))
  show_toks <- utils::head(show_toks, 5)

  traj_list <- lapply(show_toks, function(tk) {
    is_det <- tk %in% detection$detected_tokens
    data.frame(
      wave = seq_len(T_waves),
      token = tk,
      active_nodes = detection$reach_mat[, tk] * N,
      status = ifelse(is_det, "Detected Signal", "Top Background")
    )
  })
  traj_df <- do.call(rbind, traj_list)

  p_adoption <- ggplot2::ggplot(
    traj_df,
    ggplot2::aes(x = .data$wave, y = .data$active_nodes, color = .data$token, linetype = .data$status)
  ) +
    ggplot2::geom_line(linewidth = 1.1) +
    ggplot2::scale_x_continuous(breaks = seq_len(T_waves)) +
    ggplot2::scale_y_continuous(limits = c(0, N)) +
    ggplot2::scale_linetype_manual(values = c("Detected Signal" = "solid", "Top Background" = "dashed")) +
    ggplot2::labs(
      title = "Diffusion of Top Ranked Candidate Tokens",
      subtitle = param_label,
      x = "Wave (t)",
      y = sprintf("Active Nodes (out of %d)", N),
      color = "Token",
      linetype = "Status"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  entropy_ylab  <- if (isTRUE(normalize_entropy)) "Normalized Shannon Entropy [0, 1]" else "Shannon Entropy (bits)"
  entropy_label <- if (isTRUE(normalize_entropy)) sprintf("Baseline H(W) = %.2f", H_W) else sprintf("Baseline H(W) = %.2f bits", H_W)
  wave_summary$entropy_ymin <- pmax(0, wave_summary$mean_entropy - wave_summary$sd_entropy)
  wave_summary$entropy_ymax <- if (isTRUE(normalize_entropy)) {
    pmin(1, wave_summary$mean_entropy + wave_summary$sd_entropy)
  } else {
    wave_summary$mean_entropy + wave_summary$sd_entropy
  }

  p_entropy <- ggplot2::ggplot(wave_summary, ggplot2::aes(x = .data$wave, y = .data$mean_entropy)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$entropy_ymin, ymax = .data$entropy_ymax),
      fill = "#2c7fb8", alpha = 0.2
    ) +
    ggplot2::geom_hline(yintercept = H_W, linetype = "dashed", color = "gray40", linewidth = 0.8) +
    ggplot2::geom_line(color = "#2c7fb8", linewidth = 1.15) +
    ggplot2::annotate(
      "text", x = T_waves, y = H_W, label = entropy_label,
      hjust = 1, vjust = 1.4, size = 3.2, color = "gray35"
    ) +
    ggplot2::scale_x_continuous(breaks = seq_len(T_waves)) +
    ggplot2::labs(
      title = "Node-Level Shannon Entropy Across Waves",
      subtitle = param_label,
      x = "Wave (t)",
      y = entropy_ylab
    ) +
    ggplot2::theme_minimal(base_size = 11)
  if (isTRUE(normalize_entropy)) p_entropy <- p_entropy + ggplot2::scale_y_continuous(limits = c(0, 1))

  heat_title <- if (n_detected > 0) {
    sprintf("Spatiotemporal Wavefront of Detected Signal (%s)", top_tok)
  } else {
    sprintf("Wavefront of Top Candidate (%s - None Flagged)", top_tok)
  }

  p_heatmap <- ggplot2::ggplot(
    node_panel,
    ggplot2::aes(x = .data$wave, y = factor(.data$node), fill = .data$density)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.2) +
    ggplot2::scale_fill_viridis_c(option = "magma", labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::scale_x_continuous(breaks = seq_len(T_waves)) +
    ggplot2::labs(
      title = heat_title,
      subtitle = param_label,
      x = "Wave (t)",
      y = "Node ID",
      fill = paste(top_tok, "Share")
    ) +
    ggplot2::theme_minimal(base_size = 11)

  wave_summary$entropy_ymin <- NULL
  wave_summary$entropy_ymax <- NULL

  result <- list(
    params = list(
      mode = mode, N = N, T_waves = T_waves, steps_per_wave = steps_per_wave,
      lambda = lambda, vocab_size = vocab_size, rho = rho, gamma = gamma,
      tau_max = tau_max, K_sat = K_sat, beta = beta, kappa = kappa,
      eta = eta, self_weight = self_weight, surprise_thresh = surprise_thresh,
      score_threshold = score_threshold, normalize_entropy = normalize_entropy, H_W = H_W
    ),
    detection = detection,
    hidden_truth = hidden_truth,
    wave_streams = wave_streams,
    P_history = P_history,
    P_base = P_base,
    summary = wave_summary,
    node_panel = node_panel,
    plots = list(
      detection = p_detection,
      adoption = p_adoption,
      entropy = p_entropy,
      heatmap = p_heatmap
    )
  )

  class(result) <- "stigmergy"
  result
}

# Internal helper implementing the Wave-1 seeded SIG_A vs. CTRL_B regime
.simulate_seeded_stigmergy <- function(
    N, T_waves, steps_per_wave, lambda, vocab_size,
    seed_nodes, seed_count, rho, gamma, tau_max, K_sat,
    beta, kappa, eta, self_weight, normalize_entropy
) {
  bg_vocab <- paste0("w", seq_len(vocab_size))
  vocab <- c(bg_vocab, "SIG_A", "CTRL_B")
  K_vocab <- length(vocab)

  W_probs <- c(1 / seq_len(vocab_size), 0, 0)
  W_probs <- W_probs / sum(W_probs)
  H_W_raw <- -sum(W_probs[W_probs > 0] * log2(W_probs[W_probs > 0]))
  H_W <- if (isTRUE(normalize_entropy)) H_W_raw / log2(K_vocab) else H_W_raw

  reactivity <- stats::setNames(rep(0, K_vocab), vocab)
  reactivity["SIG_A"] <- 1.0

  P_base <- build_small_world_baseline(N = N, k = 4, p_rewire = 0.15, self_weight = self_weight)
  P_0 <- diag(N)

  P_history <- vector("list", T_waves)
  wave_streams <- vector("list", T_waves)
  tau <- stats::setNames(rep(0, K_vocab), vocab)

  wave_summary <- data.frame(
    wave = seq_len(T_waves),
    sig_count = integer(T_waves),
    ctrl_count = integer(T_waves),
    sig_share = numeric(T_waves),
    ctrl_share = numeric(T_waves),
    sig_nodes_active = integer(T_waves),
    ctrl_nodes_active = integer(T_waves),
    tau_sig_end = numeric(T_waves),
    mean_entropy = numeric(T_waves),
    sd_entropy = numeric(T_waves),
    mean_inweight_signalers = numeric(T_waves)
  )

  node_signal_panel <- vector("list", T_waves)

  calc_entropy <- function(stream) {
    if (length(stream) == 0) return(NA_real_)
    p <- table(stream) / length(stream)
    h <- -sum(p * log2(p))
    if (isTRUE(normalize_entropy)) h / log2(K_vocab) else h
  }

  for (t in seq_len(T_waves)) {
    P_active <- if (t == 1L) P_0 else P_history[[t - 1L]]
    p_vec <- as.vector(P_active) / sum(P_active)
    tau_eff <- (tau_max * tau) / (K_sat + tau)

    pair_indices <- sample.int(N * N, size = steps_per_wave, replace = TRUE, prob = p_vec)
    lengths <- stats::rpois(steps_per_wave, lambda = lambda)

    curr_wave <- replicate(N, character(0), simplify = FALSE)

    for (s in seq_len(steps_per_wave)) {
      idx <- pair_indices[s]
      i <- ((idx - 1L) %% N) + 1L
      j <- ((idx - 1L) %/% N) + 1L
      n <- lengths[s]
      if (n == 0L) next

      j_history <- if (t == 1L) character(0) else wave_streams[[t - 1L]][[j]]

      if (i == j || length(j_history) == 0L) {
        new_words <- sample(vocab, size = n, replace = TRUE, prob = W_probs)
      } else {
        hist_len <- length(j_history)
        w_scores <- 1 + beta * unname(tau_eff[j_history])

        if (hist_len >= n) {
          cs <- c(0, cumsum(w_scores))
          win_weights <- cs[(n + 1L):(hist_len + 1L)] - cs[1L:(hist_len - n + 1L)]
          start_pos <- sample.int(length(win_weights), size = 1L, prob = win_weights)
          new_words <- j_history[start_pos:(start_pos + n - 1L)]
        } else {
          new_words <- sample(j_history, size = n, replace = TRUE, prob = w_scores)
        }
      }

      curr_wave[[i]] <- c(curr_wave[[i]], new_words)
    }

    if (t == 1L) {
      for (sn in seed_nodes) {
        st <- curr_wave[[sn]]
        if (length(st) >= 2L * seed_count) {
          pos <- sample.int(length(st), size = 2L * seed_count, replace = FALSE)
          st[pos[1:seed_count]] <- "SIG_A"
          st[pos[(seed_count + 1L):(2L * seed_count)]] <- "CTRL_B"
          curr_wave[[sn]] <- st
        } else {
          curr_wave[[sn]] <- c(st, rep("SIG_A", seed_count), rep("CTRL_B", seed_count))
        }
      }
    }

    wave_streams[[t]] <- curr_wave

    all_words_t <- unlist(curr_wave, use.names = FALSE)
    total_words_t <- length(all_words_t)

    counts_t <- tabulate(match(all_words_t, vocab), nbins = K_vocab)
    tau <- (1 - rho) * tau + gamma * reactivity * (counts_t / N)

    sig_per_node   <- sapply(curr_wave, function(x) sum(x == "SIG_A"))
    ctrl_per_node  <- sapply(curr_wave, function(x) sum(x == "CTRL_B"))
    len_per_node   <- sapply(curr_wave, length)
    sig_density    <- ifelse(len_per_node > 0, sig_per_node / len_per_node, 0)
    node_entropies <- sapply(curr_wave, calc_entropy)

    P_prev <- if (t == 1L) P_base else P_history[[t - 1L]]
    P_target <- P_base

    for (i in seq_len(N)) {
      off_idx <- setdiff(seq_len(N), i)
      boosted <- P_base[i, off_idx] * (1 + kappa * sig_density[off_idx])
      if (sum(boosted) > 0) {
        nbr_weights <- P_base[i, off_idx] / sum(P_base[i, off_idx])
        local_sig   <- sum(nbr_weights * sig_density[off_idx])
        ext_pull    <- min(0.85, (1 - self_weight) * (1 + 0.5 * kappa * local_sig))
        P_target[i, i] <- 1 - ext_pull
        P_target[i, off_idx] <- ext_pull * (boosted / sum(boosted))
      }
    }

    P_next <- (1 - eta) * P_prev + eta * P_target
    P_next <- P_next / rowSums(P_next)
    P_history[[t]] <- P_next

    signalers  <- which(sig_per_node > 0)
    in_weights <- colSums(P_next) - diag(P_next)

    wave_summary$sig_count[t]               <- sum(sig_per_node)
    wave_summary$ctrl_count[t]              <- sum(ctrl_per_node)
    wave_summary$sig_share[t]               <- sum(sig_per_node) / total_words_t
    wave_summary$ctrl_share[t]              <- sum(ctrl_per_node) / total_words_t
    wave_summary$sig_nodes_active[t]        <- length(signalers)
    wave_summary$ctrl_nodes_active[t]       <- sum(ctrl_per_node > 0)
    wave_summary$tau_sig_end[t]             <- tau["SIG_A"]
    wave_summary$mean_entropy[t]            <- mean(node_entropies, na.rm = TRUE)
    wave_summary$sd_entropy[t]              <- stats::sd(node_entropies, na.rm = TRUE)
    wave_summary$mean_inweight_signalers[t] <- if (length(signalers) > 0) mean(in_weights[signalers]) else NA_real_

    node_signal_panel[[t]] <- data.frame(
      wave = t,
      node = seq_len(N),
      sig_density = sig_density,
      ctrl_density = ifelse(len_per_node > 0, ctrl_per_node / len_per_node, 0),
      entropy = node_entropies,
      in_weight = in_weights
    )
  }

  node_panel <- do.call(rbind, node_signal_panel)
  param_label <- sprintf("Beta = %g | Rho = %g | Kappa = %g", beta, rho, kappa)

  adoption_df <- rbind(
    data.frame(wave = wave_summary$wave, token = "SIG_A (Stigmergic)", active_nodes = wave_summary$sig_nodes_active),
    data.frame(wave = wave_summary$wave, token = "CTRL_B (Control)", active_nodes = wave_summary$ctrl_nodes_active)
  )

  p_adoption <- ggplot2::ggplot(
    adoption_df,
    ggplot2::aes(x = .data$wave, y = .data$active_nodes, color = .data$token)
  ) +
    ggplot2::geom_line(linewidth = 1.15) +
    ggplot2::scale_x_continuous(breaks = seq_len(T_waves)) +
    ggplot2::scale_y_continuous(limits = c(0, N)) +
    ggplot2::labs(
      title = sprintf("Stigmergic Token Diffusion Across %d Nodes", N),
      subtitle = paste("SIG_A vs. inert CTRL_B |", param_label),
      x = "Wave (t)",
      y = sprintf("Active Nodes (out of %d)", N),
      color = "Token Type"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  p_heatmap <- ggplot2::ggplot(
    node_panel,
    ggplot2::aes(x = .data$wave, y = factor(.data$node), fill = .data$sig_density)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.2) +
    ggplot2::scale_fill_viridis_c(option = "magma", labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::scale_x_continuous(breaks = seq_len(T_waves)) +
    ggplot2::labs(
      title = "Spatiotemporal Wavefront of Stigmergic Signal (SIG_A)",
      subtitle = paste("Node-level signal share across waves |", param_label),
      x = "Wave (t)",
      y = "Node ID",
      fill = "SIG_A Share"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  entropy_ylab  <- if (isTRUE(normalize_entropy)) "Normalized Shannon Entropy [0, 1]" else "Shannon Entropy (bits)"
  entropy_label <- if (isTRUE(normalize_entropy)) sprintf("Baseline H(W) = %.2f", H_W) else sprintf("Baseline H(W) = %.2f bits", H_W)
  ent_plot_df <- wave_summary
  ent_plot_df$entropy_ymin <- pmax(0, ent_plot_df$mean_entropy - ent_plot_df$sd_entropy)
  ent_plot_df$entropy_ymax <- if (isTRUE(normalize_entropy)) {
    pmin(1, ent_plot_df$mean_entropy + ent_plot_df$sd_entropy)
  } else {
    ent_plot_df$mean_entropy + ent_plot_df$sd_entropy
  }

  p_entropy <- ggplot2::ggplot(ent_plot_df, ggplot2::aes(x = .data$wave, y = .data$mean_entropy)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$entropy_ymin, ymax = .data$entropy_ymax),
      fill = "#2c7fb8", alpha = 0.2
    ) +
    ggplot2::geom_hline(yintercept = H_W, linetype = "dashed", color = "gray40", linewidth = 0.8) +
    ggplot2::geom_line(color = "#2c7fb8", linewidth = 1.15) +
    ggplot2::annotate(
      "text", x = T_waves, y = H_W, label = entropy_label,
      hjust = 1, vjust = 1.4, size = 3.2, color = "gray35"
    ) +
    ggplot2::scale_x_continuous(breaks = seq_len(T_waves)) +
    ggplot2::labs(
      title = "Node-Level Shannon Entropy Across Waves",
      subtitle = paste("Mean +/- 1 SD across nodes |", param_label),
      x = "Wave (t)",
      y = entropy_ylab
    ) +
    ggplot2::theme_minimal(base_size = 11)

  if (isTRUE(normalize_entropy)) {
    p_entropy <- p_entropy + ggplot2::scale_y_continuous(limits = c(0, 1))
  }

  result <- list(
    params = list(
      mode = "seeded", N = N, T_waves = T_waves, steps_per_wave = steps_per_wave,
      lambda = lambda, vocab_size = vocab_size, seed_nodes = seed_nodes,
      seed_count = seed_count, rho = rho, gamma = gamma,
      tau_max = tau_max, K_sat = K_sat, beta = beta, kappa = kappa,
      eta = eta, self_weight = self_weight,
      normalize_entropy = normalize_entropy, H_W = H_W
    ),
    wave_streams = wave_streams,
    P_history = P_history,
    P_base = P_base,
    summary = wave_summary,
    node_panel = node_panel,
    plots = list(adoption = p_adoption, heatmap = p_heatmap, entropy = p_entropy)
  )

  class(result) <- "stigmergy"
  result
}

#' Print Method for `stigmergy` Simulation Objects
#'
#' @param x An object of class `"stigmergy"`.
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#' @export
print.stigmergy <- function(x, ...) {
  p <- x$params
  mode_lbl <- if (!is.null(p$mode)) p$mode else "seeded"
  cat("<stigmergy simulation>\n")
  cat(sprintf(
    "  Mode: %s | N = %d nodes | T = %d waves | Vocab = %d | beta = %g | rho = %g | kappa = %g\n",
    mode_lbl, p$N, p$T_waves, p$vocab_size, p$beta, p$rho, p$kappa
  ))
  if (!is.null(x$detection)) {
    det <- x$detection$detected_tokens
    cat("  Detected tokens:", if (length(det) > 0L) paste(det, collapse = ", ") else "NONE", "\n")
  } else {
    cat(sprintf(
      "  Final active nodes: SIG_A = %d/%d | CTRL_B = %d/%d\n",
      utils::tail(x$summary$sig_nodes_active, 1L), p$N,
      utils::tail(x$summary$ctrl_nodes_active, 1L), p$N
    ))
  }
  invisible(x)
}

#' Plot Method for `stigmergy` Simulation Objects
#'
#' Displays the embedded diagnostic plots for a simulated `"stigmergy"` object.
#'
#' @param x An object of class `"stigmergy"`.
#' @param ... Unused.
#'
#' @return Invisibly returns `x$plots`.
#' @export
plot.stigmergy <- function(x, ...) {
  if (!inherits(x, "stigmergy")) stop("Object must be of class 'stigmergy'.")
  is_seeded <- identical(x$params$mode, "seeded") || is.null(x$detection)

  if (requireNamespace("patchwork", quietly = TRUE)) {
    if (is_seeded) {
      top_row <- patchwork::wrap_plots(x$plots$adoption, x$plots$entropy, ncol = 2)
      combined <- patchwork::wrap_plots(top_row, x$plots$heatmap, ncol = 1, heights = c(1, 1.35))
      print(combined)
    } else {
      combined <- patchwork::wrap_plots(
        x$plots$detection, x$plots$adoption,
        x$plots$entropy, x$plots$heatmap,
        ncol = 2
      )
      print(combined)
    }
  } else {
    for (plt in x$plots) print(plt)
  }
  invisible(x$plots)
}

#' Summary Method for `stigmergy` Simulation Objects
#'
#' Prints parameter tables, wave dynamics (and blind detection plus ground-truth
#' audit for `"hidden"` and `"emergent"` modes), and optionally renders the
#' combined simulation plots.
#'
#' @param object An object of class `"stigmergy"` created by
#'   [simulate_stigmergic_streams()].
#' @param plot Logical; if `TRUE` (default), prints the embedded plots.
#' @param top_n Integer number of top blindly ranked candidate tokens to display
#'   in `"hidden"` and `"emergent"` modes. Defaults to `8`.
#' @param show_table Optional logical controlling whether the wave-by-wave
#'   summary table is printed. Defaults to `TRUE` in `"seeded"` mode and `FALSE`
#'   in `"hidden"`/`"emergent"` modes.
#' @param ... Unused.
#'
#' @return Invisibly returns a list containing `parameters`, `summary`, and
#'   (for `"hidden"`/`"emergent"` modes) `ranking`.
#' @export
summary.stigmergy <- function(object, plot = TRUE, top_n = 8, show_table = NULL, ...) {
  if (!inherits(object, "stigmergy")) stop("Object must be of class 'stigmergy'.")

  p <- object$params
  is_seeded <- identical(p$mode, "seeded") || is.null(object$detection)
  if (is.null(show_table)) show_table <- is_seeded
  h_unit <- if (isTRUE(p$normalize_entropy)) "(normalized)" else "bits"

  if (is_seeded) {
    cat("==========================================================================\n")
    cat("Stigmergic Network Text-Stream Simulation Summary\n")
    cat("==========================================================================\n")
    cat(sprintf(
      "Setup: N = %d nodes | T = %d waves | %d steps/wave | Vocab = %d | H(W) = %.3f %s\n\n",
      p$N, p$T_waves, p$steps_per_wave, p$vocab_size, p$H_W, h_unit
    ))

    cat("Model Parameters:\n")
    param_info <- data.frame(
      Parameter = c("beta", "kappa", "rho", "gamma", "eta", "tau_max", "K_sat", "self_weight", "lambda"),
      Value = c(p$beta, p$kappa, p$rho, p$gamma, p$eta, p$tau_max, p$K_sat, p$self_weight, p$lambda),
      Description = c(
        "Micro amplification: salience bias favoring signal-rich spans during quoting",
        "Macro amplification: network weight boost toward neighbors emitting signals",
        "Evaporation rate: fraction of environmental trace decaying between waves",
        "Deposition strength: amount of trace added per emitted signal token",
        "Adaptation speed: weight update rate per wave (1 - eta = network inertia)",
        "Saturation ceiling: upper cap on effective attention to environmental trace",
        "Half-saturation constant: trace level required to reach 50% of tau_max",
        "Baseline autonomy: default probability of original text generation (i == j)",
        "Message length: Poisson mean for number of words generated per timestep"
      ),
      stringsAsFactors = FALSE
    )
    print(param_info, row.names = FALSE, right = FALSE)

    if (isTRUE(show_table)) {
      cat("\nWave-Level Dynamics:\n")
      tbl <- object$summary
      tbl$sig_share <- round(tbl$sig_share, 4)
      tbl$ctrl_share <- round(tbl$ctrl_share, 4)
      tbl$tau_sig_end <- round(tbl$tau_sig_end, 3)
      tbl$mean_entropy <- round(tbl$mean_entropy, 3)
      tbl$sd_entropy <- round(tbl$sd_entropy, 3)
      tbl$mean_inweight_signalers <- round(tbl$mean_inweight_signalers, 3)
      print(tbl, row.names = FALSE)
    }

    if (isTRUE(plot)) plot.stigmergy(object)
    return(invisible(list(parameters = param_info, summary = object$summary)))
  }

  det <- object$detection
  cat("==========================================================================\n")
  cat("Blind Stigmergic Network Simulation Summary\n")
  cat("==========================================================================\n")
  cat(sprintf(
    "Mode: %s | N = %d nodes | T = %d waves | Vocab = %d | H(W) = %.3f %s\n\n",
    toupper(p$mode), p$N, p$T_waves, p$vocab_size, p$H_W, h_unit
  ))

  param_info <- data.frame(
    Parameter = c("beta", "kappa", "rho", "gamma", "eta", "self_weight", "score_threshold"),
    Value = c(p$beta, p$kappa, p$rho, p$gamma, p$eta, p$self_weight, p$score_threshold),
    Description = c(
      "Micro amplification: salience bias favoring trace-rich spans during quoting",
      "Macro amplification: network weight boost toward high-salience neighbors",
      "Evaporation rate: fraction of environmental trace decaying per wave [0, 1]",
      "Deposition strength: environmental trace added per signal emission",
      "Adaptation speed: network weight update rate per wave [0, 1]",
      "Baseline autonomy: default probability of original text generation [0, 1]",
      "Detection cutoff: minimum composite z-score to flag a stigmergic token"
    ),
    stringsAsFactors = FALSE
  )
  print(param_info, row.names = FALSE, right = FALSE)

  cat("\nBlind Post-Hoc Identification Results:\n")
  if (length(det$detected_tokens) > 0) {
    cat("  Detected stigmergic token(s):", paste(det$detected_tokens, collapse = ", "), "\n")
  } else {
    cat("  Detected stigmergic token(s): NONE (no token crossed threshold)\n")
  }

  if (p$mode == "hidden" && length(object$hidden_truth) > 0) {
    tp <- sum(det$detected_tokens %in% object$hidden_truth)
    prec <- if (length(det$detected_tokens) > 0) tp / length(det$detected_tokens) else NA_real_
    rec  <- tp / length(object$hidden_truth)
    cat(sprintf(
      "  Hidden ground truth: %s | Recall: %.0f%% | Precision: %s\n",
      paste(object$hidden_truth, collapse = ", "),
      100 * rec,
      if (is.na(prec)) "N/A" else sprintf("%.0f%%", 100 * prec)
    ))
  }

  cat(sprintf("\nTop %d Candidate Tokens (Ranked Blindly):\n", top_n))
  top_tbl <- utils::head(det$ranking, top_n)
  num_cols <- c(
    "stigmergy_score", "log_fold_change", "reach_gain", "trend_cor",
    "inweight_cor", "early_share", "late_share", "final_reach"
  )
  top_tbl[num_cols] <- lapply(top_tbl[num_cols], round, 3)
  print(top_tbl, row.names = FALSE)

  if (isTRUE(show_table)) {
    cat(sprintf("\nWave-Level Dynamics (Tracking #1 Candidate: %s):\n", det$ranking$token[1]))
    wt <- object$summary
    wt$top_tok_share <- round(wt$top_tok_share, 4)
    wt$mean_entropy  <- round(wt$mean_entropy, 3)
    wt$sd_entropy    <- round(wt$sd_entropy, 3)
    wt$max_tau_end   <- round(wt$max_tau_end, 3)
    print(wt, row.names = FALSE)
  }

  if (isTRUE(plot)) plot.stigmergy(object)
  invisible(list(parameters = param_info, ranking = det$ranking, summary = object$summary))
}

