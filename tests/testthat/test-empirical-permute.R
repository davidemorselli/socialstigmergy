make_perm_test_data <- function(tmp_dir, n_users = 36L, n_waves = 4L) {
  set.seed(2026)
  users <- paste0("u_", seq_len(n_users))
  bg_words <- c(
    "alpha", "bravo", "charlie", "delta", "echo", "foxtrot",
    "golf", "hotel", "india", "juliet", "kilo", "lima"
  )

  text_files <- character(n_waves)
  edge_files <- character(n_waves)
  signal_users <- users[1:5]

  for (w in seq_len(n_waves)) {
    src <- c(users, sample(users, n_users, replace = TRUE))
    tgt <- c(users[c(2:n_users, 1L)], sample(users, n_users, replace = TRUE))
    keep <- src != tgt
    edge_df <- data.frame(
      source = src[keep],
      target = tgt[keep],
      weight = 1.0,
      stringsAsFactors = FALSE
    )

    if (w >= 2L) {
      extra_src <- sample(setdiff(users, signal_users), min(14L, n_users - length(signal_users)))
      extra_tgt <- sample(signal_users, length(extra_src), replace = TRUE)
      edge_df <- rbind(
        edge_df,
        data.frame(source = extra_src, target = extra_tgt, weight = 1.0, stringsAsFactors = FALSE)
      )
    }

    posts <- lapply(users, function(u) {
      toks1 <- sample(bg_words, 5L, replace = FALSE)
      toks2 <- sample(bg_words, 4L, replace = FALSE)
      if (u %in% signal_users) {
        toks1 <- c(toks1, rep("contagioncue", w))
      }
      c(paste(toks1, collapse = " "), paste(toks2, collapse = " "))
    })

    text_df <- data.frame(
      author = rep(users, each = 2L),
      text = unlist(posts, use.names = FALSE),
      stringsAsFactors = FALSE
    )

    text_files[w] <- file.path(tmp_dir, sprintf("perm_text_w%d.csv", w))
    edge_files[w] <- file.path(tmp_dir, sprintf("perm_edge_w%d.csv", w))
    utils::write.csv(text_df, text_files[w], row.names = FALSE)
    utils::write.csv(edge_df, edge_files[w], row.names = FALSE)

    nbrs <- unique(c(
      edge_df$source[edge_df$target %in% signal_users],
      edge_df$target[edge_df$source %in% signal_users]
    ))
    new_adopters <- setdiff(nbrs, signal_users)
    if (length(new_adopters) > 0L) {
      signal_users <- unique(c(signal_users, utils::head(new_adopters, 7L)))
    }
  }

  list(text_files = text_files, edge_files = edge_files)
}

test_that("permute_stigmergy_db preserves activity & degree invariants, matches observed lifts, and respects p-value bounds", {
  tmp_dir <- tempfile("stig_perm_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  dat <- make_perm_test_data(tmp_dir)
  db_path <- file.path(tmp_dir, "perm_base.duckdb")

  base <- compute_stigmergy_base_db(
    text_files = dat$text_files,
    edge_files = dat$edge_files,
    period_labels = c("P1", "P2", "P3", "P4"),
    db_path = db_path,
    temp_dir = file.path(tmp_dir, "spill"),
    threads = 1L,
    keep_db = TRUE,
    min_total_count = 5L,
    min_users = 3L,
    show_progress = FALSE
  )

  res_pooled <- score_stigmergy(base, exposure_mode = "pooled", score_threshold = 0.5)
  res_within <- score_stigmergy(base, exposure_mode = "within_wave", score_threshold = 0.5)

  # Direct check of activity & degree-bin invariants on internal shuffle structures
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = TRUE)
  raw_dat <- .perm_load(con, res_pooled$ranking$token)
  DBI::dbDisconnect(con, shutdown = TRUE)
  prep <- .perm_prepare(
    raw_dat,
    tokens = res_pooled$ranking$token,
    T_waves = res_pooled$params$T_waves,
    degree_strata = TRUE,
    new_adopters_only = TRUE
  )

  set.seed(99)
  for (rep_i in 1:5) {
    perms <- .perm_draw(prep)
    for (u in seq_len(prep$T_waves - 1L)) {
      wv <- prep$waves[[u]]
      pm <- perms[[u]]
      # Every author receives a token set with the exact same wave activity and degree bin
      expect_identical(wv$n_act[pm], wv$n_act)
      expect_identical(wv$deg_bin[pm], wv$deg_bin)
      # Per-token user counts in wave u remain invariant
      tXp <- prep$tYs[[u]][, pm, drop = FALSE]
      expect_identical(Matrix::rowSums(tXp), Matrix::rowSums(prep$tYs[[u]]))
      # Per-author count among tested tokens equals all-vocab activity here (all valid_vocab tested)
      expect_identical(as.integer(Matrix::colSums(tXp)), as.integer(wv$n_act))
    }
  }

  # Silent execution when show_progress = FALSE + RNG restoration
  set.seed(777)
  rng_before <- stats::runif(3)
  set.seed(777)
  discard_1 <- stats::runif(1)
  rng_expected_next <- stats::runif(2)

  set.seed(777)
  discard_1b <- stats::runif(1)
  expect_silent(
    res_perm <- permute_stigmergy_db(
      res_pooled,
      n_perm = 25L,
      tokens = "all",
      seed = 42L,
      show_progress = FALSE,
      threads = 1L
    )
  )
  expect_equal(stats::runif(2), rng_expected_next)

  # Reproducibility with same seed (including multi-thread vs single-thread)
  res_perm_2 <- permute_stigmergy_db(
    res_pooled,
    n_perm = 25L,
    tokens = "all",
    seed = 42L,
    show_progress = FALSE,
    threads = 2L
  )
  expect_equal(res_perm$permutation$results, res_perm_2$permutation$results)

  # Check output structure and exact match between observed perm stats and score_stigmergy()
  pm_tbl <- res_perm$permutation$results
  req_cols <- c(
    "token", "exp_obs_perm", "exp_null_mean", "exp_null_lo", "exp_null_hi",
    "p_exp", "p_exp_fdr", "cent_obs_perm", "cent_null_mean", "cent_null_lo",
    "cent_null_hi", "p_cent", "p_cent_fdr"
  )
  expect_true(all(req_cols %in% names(pm_tbl)))
  expect_equal(nrow(pm_tbl), nrow(res_pooled$ranking))

  rk_matched <- res_pooled$ranking[match(pm_tbl$token, res_pooled$ranking$token), ]
  expect_equal(pm_tbl$exp_obs_perm, rk_matched$exposure_lift, tolerance = 1e-12)
  expect_equal(pm_tbl$cent_obs_perm, rk_matched$centrality_lift, tolerance = 1e-12)

  # All p-values and BH FDR values strictly in (0, 1]
  expect_true(all(pm_tbl$p_exp > 0 & pm_tbl$p_exp <= 1))
  expect_true(all(pm_tbl$p_exp_fdr > 0 & pm_tbl$p_exp_fdr <= 1))
  expect_true(all(pm_tbl$p_cent > 0 & pm_tbl$p_cent <= 1))
  expect_true(all(pm_tbl$p_cent_fdr > 0 & pm_tbl$p_cent_fdr <= 1))
  expect_true(all(pm_tbl$exp_null_lo <= pm_tbl$exp_null_hi))
  expect_true(all(pm_tbl$cent_null_lo <= pm_tbl$cent_null_hi))

  # Within-wave mode and degree_strata = FALSE also match score_stigmergy() exactly
  res_perm_w <- permute_stigmergy_db(
    res_within,
    n_perm = 15L,
    tokens = c("contagioncue", "alpha", "bravo"),
    seed = 11L,
    show_progress = FALSE,
    degree_strata = FALSE,
    threads = 1L
  )
  pm_w <- res_perm_w$permutation$results
  rk_w <- res_within$ranking[match(pm_w$token, res_within$ranking$token), ]
  expect_equal(pm_w$exp_obs_perm, rk_w$exposure_lift, tolerance = 1e-12)
  expect_equal(pm_w$cent_obs_perm, rk_w$centrality_lift, tolerance = 1e-12)

  # Summary scaling check: small raw centrality_lift (~1e-4) prints non-zero after * 1000
  res_small_cent <- res_perm
  res_small_cent$ranking$centrality_lift[1] <- 0.000184
  sum_out <- utils::capture.output(summary(res_small_cent, plot = FALSE, top_n = 3))
  sum_txt <- paste(sum_out, collapse = "\n")
  expect_match(sum_txt, "0\\.184")
  expect_match(sum_txt, "exposure_lift_lo")
  expect_match(sum_txt, "p_exp_fdr")

  # Plot dashboard check (both object return and graphics device rendering)
  plots <- plot(res_perm, print_plots = FALSE)
  expect_s3_class(plots$network, "ggplot")
  expect_match(plots$network$labels$y, "vs\\. Non-Users")
  expect_s3_class(plots$permutation, "ggplot")
  expect_match(plots$permutation$labels$subtitle, "token sets shuffled")

  # Graceful fallback if null_model is NULL (legacy rewire_engine)
  res_legacy <- res_perm
  res_legacy$permutation$null_model <- NULL
  res_legacy$permutation$rewire_engine <- "legacy_engine"
  plots_leg <- plot_stigmergy_dashboard(res_legacy, print_plots = FALSE)
  expect_s3_class(plots_leg$permutation, "ggplot")
  expect_match(plots_leg$permutation$labels$subtitle, "legacy_engine")

  pdf_file <- file.path(tmp_dir, "perm_dashboard.pdf")
  grDevices::pdf(pdf_file)
  on.exit(if (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(res_perm))
  grDevices::dev.off()
  expect_true(file.exists(pdf_file))
})

test_that("permute_stigmergy_db validates inputs and missing DuckDB files/tables", {
  tmp_dir <- tempfile("stig_perm_err_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  dat <- make_perm_test_data(tmp_dir, n_users = 20L, n_waves = 3L)
  base_nodb <- compute_stigmergy_base_db(
    text_files = dat$text_files,
    edge_files = dat$edge_files,
    db_path = file.path(tmp_dir, "nodb.duckdb"),
    temp_dir = file.path(tmp_dir, "spill"),
    threads = 1L,
    keep_db = FALSE,
    min_total_count = 3L,
    min_users = 2L,
    show_progress = FALSE
  )
  res_nodb <- score_stigmergy(base_nodb)

  expect_error(permute_stigmergy_db(list()), "score_stigmergy")
  expect_error(permute_stigmergy_db(res_nodb, show_progress = FALSE), "keep_db = TRUE")

  res_missing_file <- res_nodb
  res_missing_file$db_path <- file.path(tmp_dir, "does_not_exist.duckdb")
  expect_error(permute_stigmergy_db(res_missing_file, show_progress = FALSE), "not found")

  empty_db <- file.path(tmp_dir, "incomplete.duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = empty_db)
  DBI::dbExecute(con, "CREATE TABLE valid_vocab (token VARCHAR);")
  DBI::dbDisconnect(con, shutdown = TRUE)
  res_inc <- res_nodb
  res_inc$db_path <- empty_db
  expect_error(permute_stigmergy_db(res_inc, show_progress = FALSE), "missing table")
})
