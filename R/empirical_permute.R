#' Stage 3: Read-Only Permutation Tests for Network Exposure and Centrality Lift
#'
#' Runs degree-preserving network rewiring permutations for exposure lift and
#' degree-stratified within-period permutations for lagged centrality lift on
#' any subset of tokens, reading directly from the compacted DuckDB file created
#' by [compute_stigmergy_base_db()].
#'
#' @param obj An object of class `"empirical_stigmergy"` created by
#'   [score_stigmergy()].
#' @param tokens Optional character vector of vocabulary tokens to test.
#'   Defaults to `obj$detected_tokens` (or the top 30 ranked tokens if none were
#'   detected).
#' @param n_perm Integer number of permutation replicates. Defaults to `500L`.
#' @param perm_strata Integer target number of positive-degree strata used when
#'   permuting lagged centrality deviations within each period.
#' @param perm_seed Integer random seed for reproducibility.
#' @param attach_to_obj Logical; if `TRUE` (default), attaches the permutation
#'   results to `obj` (and joins summary p-values onto `obj$ranking`) and
#'   returns the updated `"empirical_stigmergy"` object. If `FALSE`, returns
#'   only the permutation results list.
#'
#' @return If `attach_to_obj = TRUE`, an updated `"empirical_stigmergy"` object
#'   with `$permutation` populated and permutation columns joined onto
#'   `$ranking`. Otherwise, a list with elements `n_perm`, `perm_strata`,
#'   `exposure_mode`, `rewire_engine`, and `results` (a tibble of observed
#'   values, null intervals, permutation z-scores, raw p-values, and
#'   Benjamini-Hochberg FDR-adjusted p-values).
#'
#' @seealso [compute_stigmergy_base_db()], [score_stigmergy()],
#'   [plot_stigmergy_dashboard()]
#' @export
permute_stigmergy_db <- function(
    obj,
    tokens = NULL,
    n_perm = 500L,
    perm_strata = 10L,
    perm_seed = 42L,
    attach_to_obj = TRUE
) {
  if (!inherits(obj, "empirical_stigmergy")) stop("`obj` must come from score_stigmergy().")
  if (is.null(obj$db_path) || !file.exists(obj$db_path)) {
    stop("Persistent DuckDB file not found. Run compute_stigmergy_base_db(..., keep_db = TRUE).")
  }

  p <- obj$params
  if (is.null(tokens)) {
    tokens <- if (length(obj$detected_tokens) > 0L) obj$detected_tokens else utils::head(obj$ranking$token, 30L)
  }
  tokens <- intersect(unique(tokens), obj$ranking$token)
  K_test <- length(tokens)
  if (K_test == 0L) stop("No valid tokens to permute.")

  set.seed(perm_seed)
  use_igraph <- requireNamespace("igraph", quietly = TRUE)

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = obj$db_path, read_only = TRUE)
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

  if (K_test <= 500L) {
    in_list <- paste(vapply(tokens, function(x) as.character(DBI::dbQuoteString(con, x)), character(1)), collapse = ", ")
    tok_sub <- tibble::as_tibble(DBI::dbGetQuery(con, sprintf(
      "SELECT wave, user_id, token FROM user_tok_wave WHERE token IN (%s);", in_list
    )))
  } else {
    tok_sub <- tibble::as_tibble(DBI::dbGetQuery(con, "SELECT wave, user_id, token FROM user_tok_wave;")) |>
      dplyr::filter(.data$token %in% tokens)
  }

  rewire_stubs_fallback <- function(v_from, v_to) {
    m <- length(v_to)
    if (m < 2L) return(v_to)
    vt <- v_to[sample.int(m)]
    bad <- which(v_from == vt)
    for (idx in bad) {
      cands <- which(v_from != vt[idx] & vt != v_from[idx])
      if (length(cands) > 0L) {
        k <- cands[sample.int(length(cands), 1L)]
        tmp <- vt[idx]
        vt[idx] <- vt[k]
        vt[k] <- tmp
      }
    }
    vt
  }

  # --- A. Exposure Lift Permutations (Matches obj$params$exposure_mode) ---
  exp_null_mat <- matrix(NA_real_, nrow = n_perm, ncol = K_test, dimnames = list(NULL, tokens))
  exp_obs_ref  <- rep(NA_real_, K_test)
  names(exp_obs_ref) <- tokens

  if (isTRUE(p$has_exposure)) {
    ties_all <- tibble::as_tibble(DBI::dbGetQuery(con, "SELECT wave, ego, alter_id FROM ties_1hop;"))
    waves_exp <- sort(unique(ties_all$wave))

    if (length(waves_exp) > 0L) {
      wave_objs <- lapply(waves_exp, function(w) {
        tw <- dplyr::filter(ties_all, .data$wave == w)
        ego_lvls <- sort(unique(tw$ego))
        alt_lvls <- sort(unique(tw$alter_id))
        all_nodes <- union(ego_lvls, alt_lvls)
        n_E <- length(ego_lvls)
        n_R <- length(alt_lvls)
        v_from <- match(tw$ego, all_nodes)
        v_to <- match(tw$alter_id, all_nodes)
        v_to_row <- match(all_nodes, ego_lvls)
        v_to_col <- match(all_nodes, alt_lvls)

        A_obs <- Matrix::sparseMatrix(i = v_to_row[v_from], j = v_to_col[v_to], x = 1, dims = c(n_E, n_R))
        make_mat <- function(sub_df, lvls) {
          ri <- match(sub_df$user_id, lvls)
          ci <- match(sub_df$token, tokens)
          keep <- !is.na(ri) & !is.na(ci)
          mat <- Matrix::drop0(Matrix::sparseMatrix(i = ri[keep], j = ci[keep], x = 1, dims = c(length(lvls), K_test)))
          if (length(mat@x) > 0L) mat@x[] <- 1
          mat
        }

        U_prev <- make_mat(dplyr::filter(tok_sub, .data$wave == w - 1L), alt_lvls)
        Y_curr <- make_mat(dplyr::filter(tok_sub, .data$wave == w), ego_lvls)
        P_curr <- make_mat(dplyr::filter(tok_sub, .data$wave == w - 1L), ego_lvls)
        Y_new <- if (isTRUE(p$new_adopters_only)) {
          ym <- Matrix::drop0(Y_curr - (Y_curr * P_curr))
          if (length(ym@x) > 0L) ym@x[] <- 1
          ym
        } else {
          Y_curr
        }

        n_prior_w <- if (isTRUE(p$new_adopters_only)) as.numeric(Matrix::colSums(P_curr)) else rep(0, K_test)
        n_tot_ad_w <- as.numeric(Matrix::colSums(Y_new))
        M_tok_w <- pmax(0, n_E - n_prior_w)
        p0_w <- ifelse(M_tok_w > 0, n_tot_ad_w / M_tok_w, 0)

        g_init <- NULL
        if (use_igraph && length(v_from) >= 2L) {
          g0 <- igraph::add_edges(
            igraph::make_empty_graph(n = length(all_nodes), directed = TRUE),
            as.vector(rbind(v_from, v_to))
          )
          g_init <- igraph::rewire(
            g0,
            igraph::keeping_degseq(loops = FALSE, niter = max(20L, 10L * igraph::ecount(g0)))
          )
        }

        list(
          n_E = n_E, n_R = n_R, v_from = v_from, v_to = v_to,
          v_to_row = v_to_row, v_to_col = v_to_col,
          A_obs = A_obs, U_prev = U_prev, P_curr = P_curr, Y_new = Y_new,
          M_tok_w = M_tok_w, n_tot_ad_w = n_tot_ad_w, p0_w = p0_w, g_curr = g_init
        )
      })

      M_elig_tok <- Reduce(`+`, lapply(wave_objs, `[[`, "M_tok_w"))
      n_tot_ad   <- Reduce(`+`, lapply(wave_objs, `[[`, "n_tot_ad_w"))
      p0_pool    <- ifelse(M_elig_tok > 0, n_tot_ad / M_elig_tok, 0)
      eb_m       <- p$eb_prior_m

      eval_exposure <- function(A_list) {
        if (p$exposure_mode == "within_wave") {
          num <- numeric(K_test)
          den <- numeric(K_test)
          for (idx in seq_along(wave_objs)) {
            o <- wave_objs[[idx]]
            X <- Matrix::drop0(A_list[[idx]] %*% o$U_prev)
            if (length(X@x) > 0L) X@x[] <- 1
            exp_w <- if (isTRUE(p$new_adopters_only)) {
              as.numeric(Matrix::colSums(X)) - as.numeric(Matrix::colSums(X * o$P_curr))
            } else {
              as.numeric(Matrix::colSums(X))
            }
            ad_w <- as.numeric(Matrix::colSums(X * o$Y_new))
            unexp_w <- pmax(0, o$M_tok_w - exp_w)
            unad_w  <- pmax(0, o$n_tot_ad_w - ad_w)
            p_e <- (ad_w + eb_m * o$p0_w) / (exp_w + eb_m)
            p_u <- (unad_w + eb_m * o$p0_w) / (unexp_w + eb_m)
            ok <- (o$n_tot_ad_w > 0) & (exp_w > 0) & (unexp_w > 0) & (o$p0_w > 0)
            lift_w <- ifelse(ok, log2(p_e / p_u), 0)
            num <- num + ifelse(ok, exp_w * lift_w, 0)
            den <- den + ifelse(ok, exp_w, 0)
          }
          ifelse(den > 0, num / den, 0)
        } else {
          tot_exp <- numeric(K_test)
          tot_ad <- numeric(K_test)
          for (idx in seq_along(wave_objs)) {
            o <- wave_objs[[idx]]
            X <- Matrix::drop0(A_list[[idx]] %*% o$U_prev)
            if (length(X@x) > 0L) X@x[] <- 1
            tot_exp <- tot_exp + if (isTRUE(p$new_adopters_only)) {
              as.numeric(Matrix::colSums(X)) - as.numeric(Matrix::colSums(X * o$P_curr))
            } else {
              as.numeric(Matrix::colSums(X))
            }
            tot_ad <- tot_ad + as.numeric(Matrix::colSums(X * o$Y_new))
          }
          unexp <- pmax(0, M_elig_tok - tot_exp)
          unad  <- pmax(0, n_tot_ad - tot_ad)
          p_e <- (tot_ad + eb_m * p0_pool) / (tot_exp + eb_m)
          p_u <- (unad + eb_m * p0_pool) / (unexp + eb_m)
          ifelse(n_tot_ad <= 0 | tot_exp <= 0 | unexp <= 0 | p0_pool <= 0, 0, log2(p_e / p_u))
        }
      }

      exp_obs_ref <- eval_exposure(lapply(wave_objs, `[[`, "A_obs"))

      for (b in seq_len(n_perm)) {
        A_perm <- vector("list", length(wave_objs))
        for (idx in seq_along(wave_objs)) {
          o <- wave_objs[[idx]]
          if (use_igraph && !is.null(o$g_curr)) {
            if (b > 1L) {
              wave_objs[[idx]]$g_curr <- igraph::rewire(
                o$g_curr,
                igraph::keeping_degseq(loops = FALSE, niter = max(10L, 2L * igraph::ecount(o$g_curr)))
              )
            }
            el <- igraph::as_edgelist(wave_objs[[idx]]$g_curr, names = FALSE)
            A_perm[[idx]] <- Matrix::sparseMatrix(i = o$v_to_row[el[, 1]], j = o$v_to_col[el[, 2]], x = 1, dims = c(o$n_E, o$n_R))
          } else {
            vt_p <- rewire_stubs_fallback(o$v_from, o$v_to)
            A_perm[[idx]] <- Matrix::sparseMatrix(i = o$v_to_row[o$v_from], j = o$v_to_col[vt_p], x = 1, dims = c(o$n_E, o$n_R))
          }
        }
        exp_null_mat[b, ] <- eval_exposure(A_perm)
      }
    }
  }

  # --- B. Centrality Lift Permutations (Degree-Stratified Within Period) ---
  cent_null_mat <- matrix(NA_real_, nrow = n_perm, ncol = K_test, dimnames = list(NULL, tokens))
  cent_obs_ref  <- rep(NA_real_, K_test)
  names(cent_obs_ref) <- tokens

  if (isTRUE(p$has_cent_lift)) {
    cent_panel <- tibble::as_tibble(DBI::dbGetQuery(con, sprintf("
      SELECT c_now.wave AS wave_t, c_now.user_id, c_now.node_w AS deg_t, c_next.cent_dev AS cent_dev_next
      FROM user_cent_panel c_now
      INNER JOIN user_cent_panel c_next ON c_next.user_id = c_now.user_id AND c_next.wave = c_now.wave + 1
      INNER JOIN active_uw_text act ON act.wave = c_now.wave AND act.user_id = c_now.user_id
      WHERE c_now.wave < %d;
    ", as.integer(p$T_waves))))

    waves_cent <- sort(unique(cent_panel$wave_t))
    if (length(waves_cent) > 0L) {
      cent_objs <- lapply(waves_cent, function(w) {
        cw <- dplyr::filter(cent_panel, .data$wave_t == w)
        u_lvls <- cw$user_id
        n_U <- length(u_lvls)
        sub_tok <- dplyr::filter(tok_sub, .data$wave == w)
        ri <- match(sub_tok$user_id, u_lvls)
        ci <- match(sub_tok$token, tokens)
        keep <- !is.na(ri) & !is.na(ci)
        M_t <- Matrix::drop0(Matrix::sparseMatrix(i = ri[keep], j = ci[keep], x = 1, dims = c(n_U, K_test)))
        if (length(M_t@x) > 0L) M_t@x[] <- 1

        deg <- cw$deg_t
        strata <- integer(n_U)
        z_i <- which(deg <= 0)
        p_i <- which(deg > 0)
        if (length(z_i) >= 5L && length(p_i) > 0L) {
          strata[z_i] <- 0L
          strata[p_i] <- dplyr::ntile(deg[p_i], min(as.integer(perm_strata), max(1L, floor(length(p_i) / 15L))))
        } else {
          strata[] <- dplyr::ntile(deg, min(as.integer(perm_strata), max(1L, floor(n_U / 15L))))
        }
        list(M_t = M_t, v_obs = cw$cent_dev_next, stratum_groups = split(seq_len(n_U), strata))
      })

      tok_counts <- Reduce(`+`, lapply(cent_objs, function(o) as.numeric(Matrix::colSums(o$M_t))))
      obs_sum    <- Reduce(`+`, lapply(cent_objs, function(o) as.numeric(Matrix::crossprod(o$M_t, o$v_obs))))
      cent_obs_ref <- ifelse(tok_counts > 0, obs_sum / (tok_counts + p$cent_prior_m), 0)

      perm_sum_mat <- matrix(0, nrow = K_test, ncol = n_perm)
      for (o in cent_objs) {
        n_U <- length(o$v_obs)
        V_perm <- matrix(0, nrow = n_U, ncol = n_perm)
        for (b in seq_len(n_perm)) {
          vp <- o$v_obs
          for (idx_s in o$stratum_groups) {
            if (length(idx_s) > 1L) vp[idx_s] <- o$v_obs[idx_s[sample.int(length(idx_s))]]
          }
          V_perm[, b] <- vp
        }
        perm_sum_mat <- perm_sum_mat + as.matrix(Matrix::crossprod(o$M_t, V_perm))
      }
      for (k in seq_len(K_test)) {
        cent_null_mat[, k] <- if (tok_counts[k] > 0) perm_sum_mat[k, ] / (tok_counts[k] + p$cent_prior_m) else 0
      }
    }
  }

  summarize_null <- function(obs_vec, null_mat) {
    p_raw <- (1 + colSums(sweep(null_mat, 2, obs_vec - 1e-12, ">="))) / (n_perm + 1)
    n_mean <- colMeans(null_mat)
    n_sd <- apply(null_mat, 2, stats::sd)
    list(
      p = as.numeric(p_raw),
      p_fdr = stats::p.adjust(as.numeric(p_raw), method = "BH"),
      null_mean = as.numeric(n_mean),
      null_lo = as.numeric(apply(null_mat, 2, stats::quantile, probs = 0.025, names = FALSE, na.rm = TRUE)),
      null_hi = as.numeric(apply(null_mat, 2, stats::quantile, probs = 0.975, names = FALSE, na.rm = TRUE)),
      z_perm = as.numeric(ifelse(n_sd > 1e-12, (obs_vec - n_mean) / n_sd, 0))
    )
  }

  es <- summarize_null(exp_obs_ref, exp_null_mat)
  cs <- summarize_null(cent_obs_ref, cent_null_mat)

  perm_table <- tibble::tibble(
    token = tokens,
    exp_obs_perm = as.numeric(exp_obs_ref), exp_null_mean = es$null_mean,
    exp_null_lo = es$null_lo, exp_null_hi = es$null_hi, exp_z_perm = es$z_perm,
    p_exp = es$p, p_exp_fdr = es$p_fdr,
    cent_obs_perm = as.numeric(cent_obs_ref), cent_null_mean = cs$null_mean,
    cent_null_lo = cs$null_lo, cent_null_hi = cs$null_hi, cent_z_perm = cs$z_perm,
    p_cent = cs$p, p_cent_fdr = cs$p_fdr
  )

  perm_out <- list(
    n_perm = as.integer(n_perm),
    perm_strata = as.integer(perm_strata),
    exposure_mode = p$exposure_mode,
    rewire_engine = if (use_igraph) "igraph::keeping_degseq" else "base-R stub swap",
    results = perm_table
  )

  if (!isTRUE(attach_to_obj)) return(perm_out)

  obj$permutation <- perm_out
  drop_cols <- intersect(
    names(obj$ranking),
    c("exp_null_mean", "exp_z_perm", "p_exp", "p_exp_fdr",
      "cent_null_mean", "cent_z_perm", "p_cent", "p_cent_fdr")
  )
  if (length(drop_cols) > 0L) {
    obj$ranking <- obj$ranking |> dplyr::select(-dplyr::all_of(drop_cols))
  }
  obj$ranking <- obj$ranking |>
    dplyr::left_join(
      perm_table |>
        dplyr::select(
          "token", "exp_null_mean", "exp_z_perm", "p_exp", "p_exp_fdr",
          "cent_null_mean", "cent_z_perm", "p_cent", "p_cent_fdr"
        ),
      by = "token"
    )
  obj
}
