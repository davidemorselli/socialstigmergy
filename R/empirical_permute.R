#' Stage 3: Null Test for Exposure and Centrality (Token-Set Shuffling)
#'
#' Tests whether the exposure gain and the centrality gain of each word are
#' larger than expected by chance, using a null model that keeps the network
#' and each author's activity fixed. It reads the compacted DuckDB file written
#' by [compute_stigmergy_base_db()] (`keep_db = TRUE` is required) in read-only
#' mode and never modifies it.
#'
#' @section What the null controls:
#' Within each period, the set of words used by an author is moved to another
#' author in the same stratum. A stratum groups authors who used the exact same
#' number of distinct vocabulary words in that period (their *activity*) and,
#' when `degree_strata = TRUE`, who fall in the same log2 network-degree bin
#' (`floor(log2(1 + degree))`) in that period. Under every shuffle:
#' \itemize{
#'   \item the network is untouched (every tie and every author's degree remain
#'     identical to the observed data);
#'   \item every author emits the exact same number of distinct words in each
#'     period (author activity is fixed), and every word is used by the exact
#'     same number of authors per period;
#'   \item what is broken is the alignment between *which specific words* an
#'     author uses and *whom that author is connected to* (as well as that
#'     author's subsequent change in network connections).
#' }
#' The same shuffled assignment is used simultaneously for both statistics:
#' shuffled word sets determine which words neighbors emit at period `u`
#' (exposure at `u + 1`) and which authors used the word at period `u`
#' (centrality change from `u` to `u + 1`). Ego-side outcomes in `u + 1`
#' (new adoption, connectivity change, and, when `new_adopters_only = TRUE`, own
#' prior use at `u`) remain as observed. Both observed and permuted statistics
#' are evaluated with the exact internal estimators used by [score_stigmergy()].
#'
#' @section What the null does not control:
#' The null model does not remove homophily or shared latent context beyond
#' activity and degree (for example, connected authors belonging to the same
#' topical community or reacting simultaneously to an external event). A word
#' may therefore exceed the null because connected peers share topical focus
#' rather than direct interpersonal influence. Because shuffles are drawn
#' independently within each period, across-period persistence in word choice
#' is not preserved under the null. When `degree_strata = TRUE`, strata
#' containing a single author cannot swap word sets and retain their observed
#' words. Exposure counts in the permutation test use the persistent one-hop
#' tie table (`ties_1hop`); if two-hop exposure (`include_2hop_via_absent = TRUE`)
#' was enabled in Stage 1, `exp_obs_perm` reflects one-hop ties only and can
#' differ slightly from `ranking$exposure_lift`.
#'
#' @param obj An object of class `"empirical_stigmergy"` created by
#'   [score_stigmergy()].
#' @param n_perm Integer number of permutation shuffles. Defaults to `200L`.
#' @param tokens Words to test. `NULL` (default) tests all detected words plus
#'   the top `50` words ranked by `stigmergy_score`. `"all"` tests every word
#'   in the filtered vocabulary. A character vector tests the specified subset
#'   of vocabulary words.
#' @param seed Optional integer seed for reproducible results. When supplied,
#'   the caller's random number generator state is restored on exit.
#' @param show_progress Logical; if `TRUE` (default), displays a progress bar
#'   with estimated time remaining across permutation batches.
#' @param degree_strata Logical; if `TRUE` (default), stratifies author swaps
#'   by both exact period activity and log2 degree bin (`floor(log2(1 + degree))`).
#'   If `FALSE`, stratifies by exact period activity only.
#' @param threads Integer number of parallel worker processes used on Unix-like
#'   systems via [parallel::mclapply()] (defaults to
#'   `max(1L, parallel::detectCores() - 1L)`). Automatically falls back to `1L`
#'   on Windows or when `n_perm < threads`.
#' @param ... Unused; included for future extensibility.
#'
#' @return The updated `"empirical_stigmergy"` object with `$permutation`
#'   populated as a list containing `n_perm`, `exposure_mode`, `null_model`,
#'   `degree_strata`, `seed`, and `results` (a tibble with one row per tested
#'   word and columns `token`, `exp_obs_perm`, `exp_null_mean`, `exp_null_lo`,
#'   `exp_null_hi`, `p_exp`, `p_exp_fdr`, `cent_obs_perm`, `cent_null_mean`,
#'   `cent_null_lo`, `cent_null_hi`, `p_cent`, and `p_cent_fdr`). Null bounds
#'   are the 2.5th and 97.5th percentiles; p-values are upper one-sided with
#'   the `+1` correction `(1 + sum(null >= obs)) / (n_perm + 1)`, and `_fdr`
#'   columns apply Benjamini-Hochberg adjustment across tested words. The four
#'   p-value columns (`p_exp`, `p_exp_fdr`, `p_cent`, `p_cent_fdr`) are also
#'   joined onto `$ranking`.
#'
#' @seealso [compute_stigmergy_base_db()], [score_stigmergy()],
#'   [plot_stigmergy_dashboard()]
#' @export
permute_stigmergy_db <- function(
    obj,
    n_perm = 200L,
    tokens = NULL,
    seed = NULL,
    show_progress = TRUE,
    degree_strata = TRUE,
    threads = max(1L, parallel::detectCores() - 1L),
    ...
) {
  if (!inherits(obj, "empirical_stigmergy")) stop("`obj` must come from score_stigmergy().")
  if (is.null(obj$db_path)) {
    stop("`obj$db_path` is NULL: the DuckDB file was not kept. Re-run compute_stigmergy_base_db(..., keep_db = TRUE).")
  }
  if (!file.exists(obj$db_path)) stop("DuckDB file not found: ", obj$db_path)
  n_perm <- as.integer(n_perm)[1L]
  if (is.na(n_perm) || n_perm < 1L) stop("`n_perm` must be a positive integer.")

  threads <- suppressWarnings(as.integer(threads)[1L])
  if (is.na(threads) || threads < 1L) threads <- 1L

  p <- obj$params
  rk <- obj$ranking

  # ---- tokens to test ----
  if (is.null(tokens)) {
    top <- utils::head(rk$token[order(-rk$stigmergy_score)], 50L)
    tokens <- unique(c(obj$detected_tokens, top))
  } else if (length(tokens) == 1L && identical(tokens, "all")) {
    tokens <- rk$token
  } else {
    tokens <- intersect(unique(as.character(tokens)), rk$token)
  }
  K <- length(tokens)
  if (K == 0L) stop("No valid tokens to test.")

  # ---- read-only DuckDB load ----
  con <- suppressMessages(DBI::dbConnect(duckdb::duckdb(), dbdir = obj$db_path, read_only = TRUE))
  con_open <- TRUE
  on.exit({
    if (con_open) suppressWarnings(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE))
  }, add = TRUE)
  need <- c("active_uw_text", "overlap_users", "ties_1hop", "user_cent_panel", "user_tok_wave", "valid_vocab")
  miss <- setdiff(need, DBI::dbListTables(con))
  if (length(miss) > 0L) {
    stop(
      "DuckDB file is missing table(s): ", paste(miss, collapse = ", "),
      ". Re-run compute_stigmergy_base_db(..., keep_db = TRUE)."
    )
  }
  dat <- .perm_load(con, tokens)
  DBI::dbDisconnect(con, shutdown = TRUE)
  con_open <- FALSE

  prep <- .perm_prepare(
    dat = dat,
    tokens = tokens,
    T_waves = p$T_waves,
    degree_strata = degree_strata,
    new_adopters_only = isTRUE(p$new_adopters_only)
  )
  exposure_mode <- p$exposure_mode
  eb_m   <- p$eb_prior_m
  cent_m <- if (is.null(p$cent_prior_m)) 0 else p$cent_prior_m
  e_cap  <- if ("exposure_cap" %in% names(p)) p$exposure_cap else 4.0
  has_exp  <- isTRUE(p$has_exposure) && prep$n_exp_waves > 0L
  has_cent <- isTRUE(p$has_cent_lift) && prep$n_cent_waves > 0L

  # ---- RNG handling (pre-draw all permutations on main process for determinism) ----
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = globalenv())
      } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        rm(".Random.seed", envir = globalenv())
      }
    }, add = TRUE)
    set.seed(as.integer(seed)[1L])
  }

  obs_res <- .perm_eval_batch(
    prep = prep,
    perm_list = list(.perm_identity(prep)),
    eb_m = eb_m,
    exposure_mode = exposure_mode,
    e_cap = e_cap,
    cent_m = cent_m,
    has_exp = has_exp,
    has_cent = has_cent
  )
  obs <- list(exp = obs_res$exp[1L, ], cent = obs_res$cent[1L, ])

  all_perms <- lapply(seq_len(n_perm), function(b) .perm_draw(prep))

  # ---- progress bar ----
  use_cli <- isTRUE(show_progress) && requireNamespace("cli", quietly = TRUE)
  pb_id <- NULL
  pb <- NULL
  if (isTRUE(show_progress)) {
    if (use_cli) {
      pb_id <- cli::cli_progress_bar(
        total = n_perm,
        format = "{cli::pb_spin} {cli::pb_bar} {cli::pb_percent} | shuffle {cli::pb_current}/{cli::pb_total} | ETA {cli::pb_eta} [{cli::pb_elapsed}]",
        clear = FALSE
      )
      on.exit(try(cli::cli_progress_done(id = pb_id), silent = TRUE), add = TRUE)
    } else {
      pb <- utils::txtProgressBar(min = 0, max = n_perm, style = 3)
      on.exit(try(close(pb), silent = TRUE), add = TRUE)
    }
  }

  # ---- batched parallel / serial evaluation ----
  n_workers <- if (.Platform$OS.type != "windows" && threads > 1L && n_perm >= threads) threads else 1L
  batch_size <- if (K > 1000L) {
    max(1L, n_workers)
  } else if (n_workers > 1L) {
    max(n_workers, min(n_workers * 4L, as.integer(ceiling(n_perm / 10))))
  } else {
    max(1L, min(10L, as.integer(ceiling(n_perm / 20))))
  }
  starts <- seq.int(1L, n_perm, by = batch_size)

  exp_null  <- matrix(NA_real_, nrow = n_perm, ncol = K, dimnames = list(NULL, tokens))
  cent_null <- matrix(NA_real_, nrow = n_perm, ncol = K, dimnames = list(NULL, tokens))

  eval_sub <- function(sub_perms) {
    .perm_eval_batch(
      prep = prep,
      perm_list = sub_perms,
      eb_m = eb_m,
      exposure_mode = exposure_mode,
      e_cap = e_cap,
      cent_m = cent_m,
      has_exp = has_exp,
      has_cent = has_cent
    )
  }

  for (s_idx in starts) {
    e_idx <- min(n_perm, s_idx + batch_size - 1L)
    idx_vec <- s_idx:e_idx
    if (n_workers > 1L && length(idx_vec) > 1L) {
      mc <- min(n_workers, length(idx_vec))
      grp <- split(idx_vec, cut(seq_along(idx_vec), breaks = mc, labels = FALSE))
      parts <- parallel::mclapply(
        grp,
        function(ii) eval_sub(all_perms[ii]),
        mc.cores = mc,
        mc.preschedule = TRUE
      )
      for (g_i in seq_along(grp)) {
        ii <- grp[[g_i]]
        exp_null[ii, ]  <- parts[[g_i]]$exp
        cent_null[ii, ] <- parts[[g_i]]$cent
      }
    } else {
      part <- eval_sub(all_perms[idx_vec])
      exp_null[idx_vec, ]  <- part$exp
      cent_null[idx_vec, ] <- part$cent
    }

    if (isTRUE(show_progress)) {
      if (use_cli) {
        cli::cli_progress_update(id = pb_id, set = e_idx, force = TRUE)
      } else {
        utils::setTxtProgressBar(pb, e_idx)
      }
    }
  }

  summ <- function(null_mat, observed, pfx) {
    ok <- !is.na(observed)
    pv <- rep(NA_real_, length(observed))
    if (any(ok)) {
      obs_m <- matrix(observed[ok] - 1e-12, nrow = n_perm, ncol = sum(ok), byrow = TRUE)
      pv[ok] <- (1 + colSums(null_mat[, ok, drop = FALSE] >= obs_m, na.rm = TRUE)) / (n_perm + 1)
    }
    lo <- hi <- mn <- rep(NA_real_, length(observed))
    if (any(ok)) {
      mn[ok] <- colMeans(null_mat[, ok, drop = FALSE], na.rm = TRUE)
      q <- apply(
        null_mat[, ok, drop = FALSE], 2L, stats::quantile,
        probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE
      )
      if (is.null(dim(q))) q <- matrix(q, nrow = 2L)
      lo[ok] <- q[1L, ]
      hi[ok] <- q[2L, ]
    }
    out <- list(
      obs  = observed,
      mean = mn,
      lo   = lo,
      hi   = hi,
      p    = pv,
      fdr  = stats::p.adjust(pv, method = "BH")
    )
    nms <- c(
      paste0(pfx, "_obs_perm"),
      paste0(pfx, "_null_mean"),
      paste0(pfx, "_null_lo"),
      paste0(pfx, "_null_hi"),
      paste0("p_", pfx),
      paste0("p_", pfx, "_fdr")
    )
    stats::setNames(out, nms)
  }

  e_sum <- summ(exp_null, obs$exp, "exp")
  c_sum <- summ(cent_null, obs$cent, "cent")
  results <- tibble::as_tibble(c(list(token = tokens), e_sum, c_sum))

  null_desc <- if (isTRUE(degree_strata)) {
    "token sets shuffled within activity x degree strata"
  } else {
    "token sets shuffled within activity strata"
  }

  obj$permutation <- list(
    n_perm = n_perm,
    exposure_mode = exposure_mode,
    null_model = null_desc,
    degree_strata = isTRUE(degree_strata),
    seed = seed,
    results = results
  )

  pcols <- c("p_exp", "p_exp_fdr", "p_cent", "p_cent_fdr")
  obj$ranking <- obj$ranking |>
    dplyr::select(-dplyr::any_of(pcols)) |>
    dplyr::left_join(dplyr::select(results, "token", dplyr::all_of(pcols)), by = "token")
  obj
}

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

# Read required tables via SQL in deterministic order.
.perm_load <- function(con, tokens) {
  q <- function(s) tibble::as_tibble(DBI::dbGetQuery(con, s))
  act <- q("SELECT wave, user_id, COUNT(*) AS n_act FROM user_tok_wave GROUP BY wave, user_id ORDER BY wave, user_id")
  if (length(tokens) <= 5000L) {
    inl <- paste(vapply(tokens, function(x) as.character(DBI::dbQuoteString(con, x)), character(1)), collapse = ", ")
    ut <- q(sprintf("SELECT wave, user_id, token FROM user_tok_wave WHERE token IN (%s)", inl))
  } else {
    ut <- q("SELECT wave, user_id, token FROM user_tok_wave")
    ut <- ut[ut$token %in% tokens, ]
  }
  list(
    act = act,
    ut = ut,
    ties = q("SELECT wave, ego, alter_id FROM ties_1hop"),
    overlap = q("SELECT user_id FROM overlap_users ORDER BY user_id")$user_id,
    panel = q("SELECT wave, user_id, node_w, cent_share FROM user_cent_panel")
  )
}

# Strata IDs: authors sharing an ID have identical activity (and log2 degree bin).
.perm_strata <- function(activity, degree_bin = NULL) {
  key <- if (is.null(degree_bin)) as.character(activity) else paste(activity, degree_bin, sep = "|")
  match(key, unique(key))
}

# Uniform permutation within strata: author i receives the token set of author perm[i].
.perm_within_strata <- function(strata) {
  n <- length(strata)
  if (n < 2L) return(seq_len(n))
  o1 <- order(strata)
  o2 <- order(strata, stats::runif(n))
  perm <- integer(n)
  perm[o1] <- o2
  perm
}

# Select columns `idx` of a K x n pattern matrix `tY` (NA -> empty column), returning ngCMatrix.
.perm_cols <- function(tY, idx) {
  ok <- which(!is.na(idx))
  S <- Matrix::sparseMatrix(i = idx[ok], j = ok, dims = c(ncol(tY), length(idx)))
  tY %*% S
}

# Difference of two same-dimension pattern matrices A & !B as ngCMatrix.
.perm_pat_diff <- function(A, B) {
  if (length(A@i) == 0L) return(A)
  if (length(B@i) == 0L) return(A)
  ja <- rep.int(seq_len(ncol(A)), diff(A@p))
  jb <- rep.int(seq_len(ncol(B)), diff(B@p))
  ka <- (as.numeric(ja) - 1) * nrow(A) + (A@i + 1L)
  kb <- (as.numeric(jb) - 1) * nrow(B) + (B@i + 1L)
  keep <- is.na(match(ka, kb))
  Matrix::sparseMatrix(i = A@i[keep] + 1L, j = ja[keep], dims = dim(A))
}

# Precompute per-wave boolean pattern matrices (ngCMatrix) and centrality vectors once.
.perm_prepare <- function(dat, tokens, T_waves, degree_strata, new_adopters_only) {
  K <- length(tokens)
  panel <- dat$panel
  ov <- dat$overlap
  waves <- vector("list", T_waves - 1L)
  tYs <- authors <- vector("list", T_waves)

  for (w in seq_len(T_waves)) {
    a <- dat$act[dat$act$wave == w, ]
    authors[[w]] <- a$user_id
    ut <- dat$ut[dat$ut$wave == w, ]
    i_tok <- match(ut$token, tokens)
    j_usr <- match(ut$user_id, a$user_id)
    keep <- !is.na(i_tok) & !is.na(j_usr)
    # K x n_w boolean pattern matrix (ngCMatrix) for fast column slicing
    tYs[[w]] <- Matrix::sparseMatrix(
      i = i_tok[keep], j = j_usr[keep], dims = c(K, nrow(a))
    )
  }

  n_exp_waves <- 0L
  n_cent_waves <- 0L

  for (u in seq_len(T_waves - 1L)) {
    a <- dat$act[dat$act$wave == u, ]
    n_u <- nrow(a)
    deg_bin <- NULL
    if (isTRUE(degree_strata)) {
      pw <- panel[panel$wave == u, ]
      nw <- pw$node_w[match(a$user_id, pw$user_id)]
      nw[is.na(nw)] <- 0
      deg_bin <- floor(log2(1 + nw))
    }
    wv <- list(
      n_u = n_u,
      n_act = a$n_act,
      deg_bin = deg_bin,
      strata = .perm_strata(a$n_act, deg_bin)
    )

    # Exposure side (outcome wave u + 1)
    tw <- dat$ties[dat$ties$wave == u + 1L, ]
    if (nrow(tw) > 0L) {
      egos <- sort(unique(tw$ego))
      ia <- match(tw$ego, egos)
      ja <- match(tw$alter_id, authors[[u]])
      ok <- !is.na(ja)
      A <- Matrix::sparseMatrix(i = ia[ok], j = ja[ok], dims = c(length(egos), n_u))
      tP <- if (isTRUE(new_adopters_only)) {
        .perm_cols(tYs[[u]], match(egos, authors[[u]]))
      } else {
        Matrix::sparseMatrix(i = integer(0), j = integer(0), dims = c(K, length(egos)))
      }
      tAd <- .perm_cols(tYs[[u + 1L]], match(egos, authors[[u + 1L]]))
      tAdnp <- if (isTRUE(new_adopters_only)) .perm_pat_diff(tAd, tP) else tAd
      n_prior <- as.numeric(Matrix::rowSums(tP))
      n_tot_adopt <- as.numeric(Matrix::rowSums(tAdnp))
      wv$expo <- list(
        wave = u + 1L,
        A = A,
        tP = tP,
        tAdnp = tAdnp,
        M = as.numeric(length(egos)),
        n_prior = n_prior,
        n_tot_adopt = n_tot_adopt,
        M_tok = pmax(0, as.numeric(length(egos)) - n_prior)
      )
      n_exp_waves <- n_exp_waves + 1L
    }

    # Centrality side (outcome wave u + 1): overlap authors active in text at wave u
    pop <- which(a$user_id %in% ov)
    if (length(pop) > 0L) {
      p1 <- panel[panel$wave == u, ]
      p2 <- panel[panel$wave == u + 1L, ]
      s1 <- p1$cent_share[match(a$user_id[pop], p1$user_id)]
      s2 <- p2$cent_share[match(a$user_id[pop], p2$user_id)]
      d <- s2 - s1
      okp <- !is.na(d)
      if (any(okp)) {
        dv <- as.numeric(d[okp])
        wv$cent <- list(
          wave = u,
          rows = pop[okp],
          d = dv,
          d2 = dv * dv,
          N = as.numeric(length(dv)),
          S = sum(dv),
          Q = sum(dv * dv)
        )
        n_cent_waves <- n_cent_waves + 1L
      }
    }
    waves[[u]] <- wv
  }

  list(
    K = K,
    tokens = tokens,
    T_waves = T_waves,
    tYs = tYs,
    waves = waves,
    n_exp_waves = n_exp_waves,
    n_cent_waves = n_cent_waves
  )
}

.perm_identity <- function(prep) {
  lapply(seq_len(prep$T_waves - 1L), function(u) seq_len(prep$waves[[u]]$n_u))
}

.perm_draw <- function(prep) {
  lapply(seq_len(prep$T_waves - 1L), function(u) .perm_within_strata(prep$waves[[u]]$strata))
}

# Evaluate a batch of permutation index lists without per-iteration data.frame allocations,
# then pass stacked counts once to .exposure_lift_from_counts() and .centrality_diff_from_stats().
.perm_eval_batch <- function(prep, perm_list, eb_m, exposure_mode, e_cap, cent_m, has_exp, has_cent) {
  B <- length(perm_list)
  K <- prep$K
  tokens <- prep$tokens

  exp_mat  <- matrix(NA_real_, nrow = B, ncol = K)
  cent_mat <- matrix(NA_real_, nrow = B, ncol = K)

  n_ew <- prep$n_exp_waves
  n_cw <- prep$n_cent_waves

  if (has_exp && n_ew > 0L) {
    tot_e <- B * n_ew * K
    ew_wave    <- integer(tot_e)
    ew_M_tok   <- numeric(tot_e)
    ew_exp_tot <- numeric(tot_e)
    ew_exp_adp <- numeric(tot_e)
    ew_tot_adp <- numeric(tot_e)
    ew_unx_tot <- numeric(tot_e)
    ew_unx_adp <- numeric(tot_e)
  }

  if (has_cent && n_cw > 0L) {
    tot_c <- B * n_cw * K
    cw_wave <- integer(tot_c)
    cw_nu   <- numeric(tot_c)
    cw_su   <- numeric(tot_c)
    cw_ssu  <- numeric(tot_c)
    cw_nn   <- numeric(tot_c)
    cw_sn   <- numeric(tot_c)
    cw_ssn  <- numeric(tot_c)
  }

  pos_e <- 0L
  pos_c <- 0L

  for (b in seq_len(B)) {
    perms <- perm_list[[b]]
    for (u in seq_len(prep$T_waves - 1L)) {
      wv <- prep$waves[[u]]
      tXp <- prep$tYs[[u]][, perms[[u]], drop = FALSE]

      if (has_exp && !is.null(wv$expo)) {
        ex <- wv$expo
        # Pure boolean pattern multiplication (ngCMatrix): K x M_egos
        tE <- Matrix::tcrossprod(tXp, ex$A)
        n_all <- as.numeric(Matrix::rowSums(tE))
        n_prior_exp <- if (length(ex$tP@i) > 0L) as.numeric(Matrix::rowSums(tE & ex$tP)) else 0
        n_exp_total <- n_all - n_prior_exp
        n_exp_adopt <- if (length(ex$tAdnp@i) > 0L) as.numeric(Matrix::rowSums(tE & ex$tAdnp)) else 0

        rng <- (pos_e + 1L):(pos_e + K)
        ew_wave[rng]    <- ex$wave
        ew_M_tok[rng]   <- ex$M_tok
        ew_exp_tot[rng] <- n_exp_total
        ew_exp_adp[rng] <- n_exp_adopt
        ew_tot_adp[rng] <- ex$n_tot_adopt
        ew_unx_tot[rng] <- pmax(0, ex$M_tok - n_exp_total)
        ew_unx_adp[rng] <- pmax(0, ex$n_tot_adopt - n_exp_adopt)
        pos_e <- pos_e + K
      }

      if (has_cent && !is.null(wv$cent)) {
        ce <- wv$cent
        tXo <- tXp[, ce$rows, drop = FALSE]
        nu  <- as.numeric(Matrix::rowSums(tXo))
        su  <- as.numeric(tXo %*% ce$d)
        ssu <- as.numeric(tXo %*% ce$d2)

        rng <- (pos_c + 1L):(pos_c + K)
        cw_wave[rng] <- ce$wave
        cw_nu[rng]   <- nu
        cw_su[rng]   <- su
        cw_ssu[rng]  <- ssu
        cw_nn[rng]   <- ce$N - nu
        cw_sn[rng]   <- ce$S - su
        cw_ssn[rng]  <- ce$Q - ssu
        pos_c <- pos_c + K
      }
    }
  }

  if (has_exp && n_ew > 0L) {
    keys_b_e <- if (B == 1L) {
      rep.int(tokens, n_ew)
    } else {
      paste(rep(seq_len(B), each = n_ew * K), rep.int(tokens, B * n_ew), sep = "\t")
    }
    exp_df <- list(
      token = keys_b_e,
      wave = ew_wave,
      M_elig_tok_w = ew_M_tok,
      n_exp_total_w = ew_exp_tot,
      n_exp_adopt_w = ew_exp_adp,
      n_tot_adopt_w = ew_tot_adp,
      n_unexp_total_w = ew_unx_tot,
      n_unexp_adopt_w = ew_unx_adp
    )
    attr(exp_df, "class") <- "data.frame"
    attr(exp_df, "row.names") <- .set_row_names(tot_e)
    r_exp <- .exposure_lift_from_counts(exp_df, eb_m, exposure_mode, e_cap)
    lookup_e <- if (B == 1L) tokens else paste(rep(seq_len(B), each = K), rep.int(tokens, B), sep = "\t")
    vals_e <- r_exp$exposure_lift[match(lookup_e, r_exp$token)]
    vals_e[is.na(vals_e)] <- 0
    exp_mat <- matrix(vals_e, nrow = B, ncol = K, byrow = TRUE)
  }

  if (has_cent && n_cw > 0L) {
    keys_b_c <- if (B == 1L) {
      rep.int(tokens, n_cw)
    } else {
      paste(rep(seq_len(B), each = n_cw * K), rep.int(tokens, B * n_cw), sep = "\t")
    }
    cent_df <- list(
      token = keys_b_c,
      wave = cw_wave,
      n_user = cw_nu,
      sum_user = cw_su,
      ss_user = cw_ssu,
      n_nonuser = cw_nn,
      sum_nonuser = cw_sn,
      ss_nonuser = cw_ssn
    )
    attr(cent_df, "class") <- "data.frame"
    attr(cent_df, "row.names") <- .set_row_names(tot_c)
    r_cent <- .centrality_diff_from_stats(cent_df, cent_m)
    lookup_c <- if (B == 1L) tokens else paste(rep(seq_len(B), each = K), rep.int(tokens, B), sep = "\t")
    vals_c <- r_cent$centrality_lift[match(lookup_c, r_cent$token)]
    vals_c[is.na(vals_c)] <- 0
    cent_mat <- matrix(vals_c, nrow = B, ncol = K, byrow = TRUE)
  }

  list(exp = exp_mat, cent = cent_mat)
}
