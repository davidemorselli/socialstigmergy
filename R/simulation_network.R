#' Build a Baseline Small-World Network Affinity Matrix
#'
#' Constructs an `N x N` row-stochastic baseline interaction/quoting affinity
#' matrix on a directed Watts-Strogatz small-world ring lattice. Each node
#' retains `self_weight` on the diagonal (probability of generating original
#' text) and distributes `1 - self_weight` uniformly across its outgoing
#' network neighbors.
#'
#' @param N Integer number of nodes (agents) in the network. Defaults to `25`.
#' @param k Integer number of initial ring-lattice neighbors per node (even;
#'   `floor(k / 2)` neighbors on each side). Defaults to `4`.
#' @param p_rewire Numeric rewiring probability in `[0, 1]`. Defaults to `0.15`.
#' @param self_weight Numeric baseline self-loop weight in `[0, 1]`
#'   representing the probability of original text generation (`i == j`).
#'   Defaults to `0.45`.
#'
#' @return A numeric `N x N` row-stochastic matrix `P_base`.
#'
#' @examples
#' set.seed(1)
#' P <- build_small_world_baseline(N = 10, k = 4, p_rewire = 0.2)
#' rowSums(P)
#'
#' @seealso [simulate_stigmergic_streams()]
#' @export
build_small_world_baseline <- function(N = 25, k = 4, p_rewire = 0.15, self_weight = 0.45) {
  adj <- matrix(0, nrow = N, ncol = N)
  half_k <- floor(k / 2)

  for (i in seq_len(N)) {
    for (offset in seq_len(half_k)) {
      nbr_r <- ((i - 1L + offset) %% N) + 1L
      nbr_l <- ((i - 1L - offset) %% N) + 1L
      adj[i, nbr_r] <- 1
      adj[i, nbr_l] <- 1
    }
  }

  for (i in seq_len(N)) {
    nbrs <- which(adj[i, ] == 1)
    for (j in nbrs) {
      if (stats::runif(1) < p_rewire) {
        candidates <- setdiff(seq_len(N), c(i, which(adj[i, ] == 1)))
        if (length(candidates) > 0) {
          new_j <- sample(candidates, 1L)
          adj[i, j] <- 0
          adj[i, new_j] <- 1
        }
      }
    }
  }

  P_base <- matrix(0, nrow = N, ncol = N)
  for (i in seq_len(N)) {
    deg <- sum(adj[i, ])
    P_base[i, i] <- self_weight
    if (deg > 0) {
      P_base[i, adj[i, ] == 1] <- (1 - self_weight) / deg
    } else {
      P_base[i, i] <- 1
    }
  }
  P_base
}

#' Blind Post-Hoc Stigmergic Token Detector for Simulated Streams
#'
#' Operates purely on observable node-level token streams (`wave_streams`) and
#' optional longitudinal network affinity matrices (`P_history`) without
#' knowledge of hidden trace variables. Computes share amplification
#' (`log_fold_change`), network reach gain (`reach_gain`), temporal momentum
#' (`trend_cor`), and (when `P_history` varies across waves) within-node
#' incoming-weight correlation (`inweight_cor`), combining them into a
#' standardized `stigmergy_score`.
#'
#' @param wave_streams List of length `T_waves`, where each element is a list
#'   of length `N` containing character vectors of tokens emitted by each node
#'   in that wave.
#' @param P_history Optional list of `T_waves` row-stochastic `N x N`
#'   interaction matrices. When supplied and time-varying, adds the
#'   `inweight_cor` component to the composite score.
#' @param vocab Optional character vector of vocabulary tokens to evaluate.
#'   Defaults to all unique tokens observed in `wave_streams`.
#' @param score_threshold Numeric minimum composite z-score required to flag a
#'   token as stigmergic. Defaults to `2.5`.
#' @param min_lfc Numeric minimum log2 fold-change in token share (late vs.
#'   early waves). Defaults to `1.0` (a 2x share increase).
#' @param min_reach_gain Numeric minimum increase in the fraction of active
#'   nodes emitting the token. Defaults to `0.15`.
#'
#' @return A list with elements:
#' \describe{
#'   \item{detected_tokens}{Character vector of tokens passing all detection
#'     gates.}
#'   \item{ranking}{Data frame of all vocabulary tokens ranked by descending
#'     `stigmergy_score`.}
#'   \item{share_mat}{Numeric `T_waves x K` matrix of token shares.}
#'   \item{reach_mat}{Numeric `T_waves x K` matrix of node-reach proportions.}
#'   \item{used_network_metric}{Logical indicating whether `inweight_cor` was
#'     included in `stigmergy_score`.}
#' }
#'
#' @seealso [simulate_stigmergic_streams()]
#' @export
detect_stigmergic_tokens <- function(
    wave_streams,
    P_history = NULL,
    vocab = NULL,
    score_threshold = 2.5,
    min_lfc = 1.0,
    min_reach_gain = 0.15
) {
  T_waves <- length(wave_streams)
  N <- length(wave_streams[[1]])
  if (is.null(vocab)) {
    vocab <- sort(unique(unlist(wave_streams, use.names = FALSE)))
  }
  K <- length(vocab)

  count_mat <- matrix(0, nrow = T_waves, ncol = K, dimnames = list(NULL, vocab))
  reach_mat <- matrix(0, nrow = T_waves, ncol = K, dimnames = list(NULL, vocab))

  for (t in seq_len(T_waves)) {
    all_t <- unlist(wave_streams[[t]], use.names = FALSE)
    count_mat[t, ] <- tabulate(match(all_t, vocab), nbins = K)
    node_uniques <- unlist(lapply(wave_streams[[t]], unique), use.names = FALSE)
    reach_mat[t, ] <- tabulate(match(node_uniques, vocab), nbins = K) / N
  }

  wave_totals <- rowSums(count_mat)
  share_mat <- count_mat / pmax(1, wave_totals)

  # Metric 1: Log2 fold-change in token share (late waves vs. early waves)
  early_idx <- seq_len(min(2L, T_waves))
  late_idx  <- seq(max(1L, T_waves - 2L), T_waves)

  early_share <- colMeans(share_mat[early_idx, , drop = FALSE])
  late_share  <- colMeans(share_mat[late_idx, , drop = FALSE])
  eps <- 1 / (2 * max(1, mean(wave_totals)))
  log_fold_change <- log2((late_share + eps) / (early_share + eps))

  # Metric 2: Spatial diffusion (gain in fraction of active nodes)
  reach_gain <- colMeans(reach_mat[late_idx, , drop = FALSE]) -
    colMeans(reach_mat[early_idx, , drop = FALSE])

  # Metric 3: Temporal momentum (correlation of share with wave index t)
  trend_cor <- suppressWarnings(as.numeric(stats::cor(share_mat, seq_len(T_waves))))
  trend_cor[is.na(trend_cor)] <- 0

  # Metric 4 (optional): Within-node correlation between token density & incoming weight gain
  inweight_cor <- rep(0, K)
  use_network_metric <- FALSE

  if (!is.null(P_history) && length(P_history) == T_waves) {
    in_w_mat <- matrix(0, nrow = T_waves, ncol = N)
    for (t in seq_len(T_waves)) {
      in_w_mat[t, ] <- colSums(P_history[[t]]) - diag(P_history[[t]])
    }
    in_w_dev <- sweep(in_w_mat, 2, colMeans(in_w_mat), "-")
    in_w_vec <- as.vector(t(in_w_dev))

    if (stats::sd(in_w_vec) > 1e-10) {
      use_network_metric <- TRUE
      D_mat <- matrix(0, nrow = T_waves * N, ncol = K)
      for (t in seq_len(T_waves)) {
        for (j in seq_len(N)) {
          st <- wave_streams[[t]][[j]]
          if (length(st) > 0) {
            r <- (t - 1L) * N + j
            D_mat[r, ] <- tabulate(match(st, vocab), nbins = K) / length(st)
          }
        }
      }
      inweight_cor <- suppressWarnings(as.numeric(stats::cor(D_mat, in_w_vec)))
      inweight_cor[is.na(inweight_cor)] <- 0
    }
  }

  safe_z <- function(x) {
    s <- stats::sd(x, na.rm = TRUE)
    if (is.na(s) || s < 1e-12) return(rep(0, length(x)))
    (x - mean(x, na.rm = TRUE)) / s
  }

  z_lfc   <- safe_z(log_fold_change)
  z_reach <- safe_z(reach_gain)
  z_trend <- safe_z(trend_cor)

  if (use_network_metric) {
    z_inw <- safe_z(inweight_cor)
    stigmergy_score <- (z_lfc + z_reach + z_trend + z_inw) / 4
  } else {
    stigmergy_score <- (z_lfc + z_reach + z_trend) / 3
  }

  detected <- (stigmergy_score >= score_threshold) &
    (log_fold_change >= min_lfc) &
    (reach_gain >= min_reach_gain)

  ranking <- data.frame(
    token = vocab,
    stigmergy_score = stigmergy_score,
    detected = detected,
    log_fold_change = log_fold_change,
    reach_gain = reach_gain,
    trend_cor = trend_cor,
    inweight_cor = inweight_cor,
    early_share = early_share,
    late_share = late_share,
    final_reach = reach_mat[T_waves, ],
    stringsAsFactors = FALSE
  )

  ranking <- ranking[order(-ranking$stigmergy_score), ]
  rownames(ranking) <- NULL

  list(
    detected_tokens = ranking$token[ranking$detected],
    ranking = ranking,
    share_mat = share_mat,
    reach_mat = reach_mat,
    used_network_metric = use_network_metric
  )
}

