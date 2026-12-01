make_synthetic_empirical_data <- function(tmp_dir, n_users = 30L, n_waves = 4L) {
  set.seed(123)
  users <- paste0("user_", seq_len(n_users))
  bg_words <- c(
    "alpha", "bravo", "charlie", "delta", "echo", "foxtrot",
    "golf", "hotel", "india", "juliet", "kilo", "lima"
  )

  text_files <- character(n_waves)
  edge_files <- character(n_waves)

  # Seed signal users in wave 1; expand via edges over waves
  signal_users <- users[1:4]

  for (w in seq_len(n_waves)) {
    # Build edges: ring + random ties
    src <- c(users, sample(users, n_users, replace = TRUE))
    tgt <- c(users[c(2:n_users, 1L)], sample(users, n_users, replace = TRUE))
    keep <- src != tgt
    edge_df <- data.frame(
      source = paste0("@", src[keep]),
      target = paste0("agent_", tgt[keep]),
      weight = 1.0,
      stringsAsFactors = FALSE
    )

    # Extra incoming attention to signal users in later waves
    if (w >= 2L) {
      extra_src <- sample(setdiff(users, signal_users), min(12L, n_users - length(signal_users)))
      extra_tgt <- sample(signal_users, length(extra_src), replace = TRUE)
      edge_df <- rbind(
        edge_df,
        data.frame(source = extra_src, target = extra_tgt, weight = 2.0, stringsAsFactors = FALSE)
      )
    }

    # Build posts
    posts <- lapply(users, function(u) {
      n_posts_u <- 2L
      sapply(seq_len(n_posts_u), function(k) {
        toks <- sample(bg_words, 5L, replace = TRUE)
        if (u %in% signal_users) {
          toks <- c(toks, rep("rallysignal", w))
        }
        # Early spike token that fades out (to exercise decay cloud)
        if (w == 1L && stats::runif(1) < 0.7) {
          toks <- c(toks, "flashfad", "flashfad")
        }
        paste(toks, collapse = " ")
      })
    })
    text_df <- data.frame(
      author = rep(users, each = 2L),
      text = unlist(posts, use.names = FALSE),
      stringsAsFactors = FALSE
    )
    # Add an RT-prefixed row to ensure drop_rt_prefix_posts works
    text_df <- rbind(
      text_df,
      data.frame(author = users[1], text = "RT @user_2 rallysignal flashfad", stringsAsFactors = FALSE)
    )

    if (w == 4L) {
      # Also test RDS input support on wave 4
      text_files[w] <- file.path(tmp_dir, sprintf("text_w%d.rds", w))
      edge_files[w] <- file.path(tmp_dir, sprintf("edge_w%d.rds", w))
      saveRDS(text_df, text_files[w])
      saveRDS(edge_df, edge_files[w])
    } else {
      text_files[w] <- file.path(tmp_dir, sprintf("text_w%d.csv", w))
      edge_files[w] <- file.path(tmp_dir, sprintf("edge_w%d.csv", w))
      utils::write.csv(text_df, text_files[w], row.names = FALSE)
      utils::write.csv(edge_df, edge_files[w], row.names = FALSE)
    }

    # Grow signal users from neighbors of current signal users
    nbrs <- unique(c(
      gsub("^@|^agent_", "", edge_df$source[gsub("^@|^agent_", "", edge_df$target) %in% signal_users]),
      gsub("^@|^agent_", "", edge_df$target[gsub("^@|^agent_", "", edge_df$source) %in% signal_users])
    ))
    new_adopters <- setdiff(nbrs, signal_users)
    if (length(new_adopters) > 0L) {
      signal_users <- unique(c(signal_users, utils::head(new_adopters, 6L)))
    }
  }

  list(text_files = text_files, edge_files = edge_files)
}

test_that("Empirical pipeline runs end-to-end across all 4 stages", {
  tmp_dir <- tempfile("stig_emp_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  dat <- make_synthetic_empirical_data(tmp_dir)
  db_path <- file.path(tmp_dir, "test_base.duckdb")

  # Stage 1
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

  expect_s3_class(base, "stigmergy_base")
  expect_true(file.exists(base$db_path))
  expect_true("rallysignal" %in% base$valid_vocab$token)
  expect_true(base$meta$has_exposure)
  expect_true(base$meta$has_cent_lift)
  expect_output(print(base), "<stigmergy_base>")

  # Stage 2: pooled and within-wave
  res_pooled <- score_stigmergy(base, exposure_mode = "pooled", score_threshold = 0.5)
  res_within <- score_stigmergy(base, exposure_mode = "within_wave", score_threshold = 0.5)

  expect_s3_class(res_pooled, "empirical_stigmergy")
  expect_s3_class(res_within, "empirical_stigmergy")
  expect_true("rallysignal" %in% res_within$ranking$token)
  expect_equal(res_within$ranking$token[1], "rallysignal")
  expect_output(print(res_within), "<empirical_stigmergy>")

  # Stage 3: dashboard, summary, explorers
  plots <- plot_stigmergy_dashboard(res_within, print_plots = FALSE)
  expect_s3_class(plots$detection, "ggplot")
  expect_s3_class(plots$network, "ggplot")
  expect_s3_class(plots$adoption, "ggplot")
  expect_s3_class(plots$entropy, "ggplot")
  expect_null(plots$permutation)

  pdf_file <- file.path(tmp_dir, "plots.pdf")
  grDevices::pdf(pdf_file)
  on.exit(if (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  expect_output(summary(res_within, plot = TRUE, top_n = 5), "Stigmergy Summary")
  decay <- inspect_decay_cloud(res_pooled, max_pooled_lift = 10, top_n = 5L, plot = TRUE)
  expect_true(is.list(decay))
  expect_s3_class(decay$plots$simpson, "ggplot")

  cands <- inspect_high_centrality_candidates(
    res_within,
    min_cent_x1k = -100,
    min_exp = -100,
    min_cent_obs = 1L,
    top_n = 5L,
    plot = TRUE
  )
  expect_true(is.list(cands))
  expect_s3_class(cands$plot, "ggplot")
  grDevices::dev.off()
  expect_true(file.exists(pdf_file))
})

test_that("Empirical pipeline handles directed mode, 2-hop exposure, and input guards", {
  tmp_dir <- tempfile("stig_emp2_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  dat <- make_synthetic_empirical_data(tmp_dir)

  expect_error(
    compute_stigmergy_base_db(dat$text_files[1:2], dat$edge_files[1:2], show_progress = FALSE),
    "Need at least 3 text periods"
  )

  base_dir <- compute_stigmergy_base_db(
    text_files = dat$text_files,
    edge_files = dat$edge_files,
    db_path = file.path(tmp_dir, "directed.duckdb"),
    temp_dir = file.path(tmp_dir, "spill"),
    threads = 1L,
    keep_db = FALSE,
    edge_mode = "directed",
    include_2hop_via_absent = TRUE,
    min_total_count = 5L,
    min_users = 3L,
    show_progress = FALSE
  )

  expect_null(base_dir$db_path)
  expect_false(file.exists(file.path(tmp_dir, "directed.duckdb")))

  res <- score_stigmergy(base_dir, cent_prior_m = 2.0)
  expect_error(score_stigmergy(base_dir, eb_prior_m = 0), "eb_prior_m")
})

test_that(".centrality_diff_from_stats gives users minus non-users, CIs, and cancels wave level", {
  ws <- tibble::tibble(
    token = "a", wave = 1:2,
    n_user = c(4, 4), sum_user = c(4 * 1.5, 4 * 3.5), ss_user = c(4 * 2.3, 4 * 12.4),
    n_nonuser = c(10, 10), sum_nonuser = c(10 * 1, 10 * 3), ss_nonuser = c(10 * 1.2, 10 * 9.2)
  )
  r <- .centrality_diff_from_stats(ws, cent_prior_m = 0)
  expect_named(
    r,
    c("token", "centrality_lift", "cent_se", "n_cent_obs",
      "centrality_lift_raw", "cent_nonuser_mean", "cent_ci_lo", "cent_ci_hi", "cent_sd")
  )
  expect_equal(r$centrality_lift, 0.5)
  expect_equal(r$centrality_lift_raw, 0.5)
  expect_equal(r$n_cent_obs, 8L)
  expect_equal(r$cent_nonuser_mean, 2)
  expect_true(r$cent_se > 0)
  expect_equal(r$cent_ci_lo, r$centrality_lift - 1.96 * r$cent_se)
  expect_equal(r$cent_ci_hi, r$centrality_lift + 1.96 * r$cent_se)
  expect_equal(r$cent_sd, r$cent_se * sqrt(r$n_cent_obs))

  # Adding an arbitrary per-wave shift to both users and non-users leaves centrality_lift unchanged
  shift <- c(10.0, -25.0)
  # If x' = x + c, sum' = sum + n*c, ss' = ss + 2*c*sum + n*c^2
  ws_shifted <- ws |>
    dplyr::mutate(
      ss_user = .data$ss_user + 2 * shift * .data$sum_user + .data$n_user * shift^2,
      sum_user = .data$sum_user + .data$n_user * shift,
      ss_nonuser = .data$ss_nonuser + 2 * shift * .data$sum_nonuser + .data$n_nonuser * shift^2,
      sum_nonuser = .data$sum_nonuser + .data$n_nonuser * shift
    )
  r_shift <- .centrality_diff_from_stats(ws_shifted, cent_prior_m = 0)
  expect_equal(r_shift$centrality_lift, r$centrality_lift, tolerance = 1e-10)
  expect_equal(r_shift$cent_se, r$cent_se, tolerance = 1e-10)

  # Empirical Bayes shrinkage toward 0
  r2 <- .centrality_diff_from_stats(ws, cent_prior_m = 8)
  expect_equal(r2$centrality_lift, 0.25)
  expect_equal(r2$centrality_lift_raw, 0.5)
  expect_equal(r2$cent_ci_lo, 0.25 - 1.96 * r$cent_se)
  expect_equal(r2$cent_ci_hi, 0.25 + 1.96 * r$cent_se)

  # Empty input returns 0-row tibble with expected schema
  expect_equal(nrow(.centrality_diff_from_stats(ws[0, ])), 0L)
})

test_that(".exposure_lift_from_counts caps, gives exact delta-method CI, and handles both modes", {
  cn <- tibble::tibble(
    token = c("a", "a", "b", "b", "neg", "zero"),
    wave = c(1, 2, 1, 2, 1, 1),
    M_elig_tok_w = c(1000, 1000, 1000, 1000, 1000, 1000),
    n_exp_total_w = c(100, 100, 2, 2, 200, 50),
    n_exp_adopt_w = c(20, 20, 2, 2, 0, 0),
    n_tot_adopt_w = c(30, 30, 2, 2, 100, 0),
    n_unexp_total_w = c(900, 900, 998, 998, 800, 950),
    n_unexp_adopt_w = c(10, 10, 0, 0, 100, 0)
  )
  for (md in c("pooled", "within_wave")) {
    r <- .exposure_lift_from_counts(cn, eb_prior_m = 5, exposure_mode = md, exposure_cap = 1.5)
    expect_true(all(abs(r$exposure_lift) <= 1.5))
    expect_true(all(abs(r$exposure_lift_lo) <= 1.5, na.rm = TRUE))
    expect_true(all(abs(r$exposure_lift_hi) <= 1.5, na.rm = TRUE))
    expect_true(r$exposure_lift_raw[r$token == "b"] > 1.5)
    expect_equal(r$exposure_lift[r$token == "b"], 1.5)
    expect_true(r$exposure_lift_raw[r$token == "neg"] < -1.5)
    expect_equal(r$exposure_lift[r$token == "neg"], -1.5)
    expect_equal(r$exposure_lift[r$token == "zero"], 0)
    expect_true(is.na(r$exposure_lift_se[r$token == "zero"]))
    expect_true(all(r$exposure_lift_lo <= r$exposure_lift_hi, na.rm = TRUE))
    expect_gt(r$exposure_lift_se[r$token == "b"], r$exposure_lift_se[r$token == "a"])

    # NULL and Inf disable capping
    r_null <- .exposure_lift_from_counts(cn, eb_prior_m = 5, exposure_mode = md, exposure_cap = NULL)
    r_inf  <- .exposure_lift_from_counts(cn, eb_prior_m = 5, exposure_mode = md, exposure_cap = Inf)
    expect_equal(r_null$exposure_lift, r_null$exposure_lift_raw)
    expect_equal(r_inf$exposure_lift, r_inf$exposure_lift_raw)
    expect_equal(
      r_null$exposure_lift_lo[r_null$token == "a"],
      r_null$exposure_lift_raw[r_null$token == "a"] - 1.96 * r_null$exposure_lift_se[r_null$token == "a"]
    )
  }

  # Verify exact delta-method formula for token "a" in pooled mode (m = 5):
  # Pooled: M = 2000, n_tot = 60 => p0 = 0.03; exp: a=40, n=200 => A1=40.15, N1=205; unexp: a=20, n=1800 => A0=20.15, N0=1805
  r_p <- .exposure_lift_from_counts(cn, eb_prior_m = 5, exposure_mode = "pooled", exposure_cap = NULL)
  ra <- r_p[r_p$token == "a", ]
  A1 <- 40 + 5 * 0.03; N1 <- 205
  A0 <- 20 + 5 * 0.03; N0 <- 1805
  expect_equal(ra$exposure_lift_raw, log2((A1 / N1) / (A0 / N0)))
  expect_equal(ra$exposure_lift_se, sqrt((1 / A1 - 1 / N1) + (1 / A0 - 1 / N0)) / log(2))
})

test_that("Stage 1 SQL centrality subtraction matches manual calculation and Stage 2 exposure_gate works", {
  tmp_dir <- tempfile("stig_gate_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  dat <- make_synthetic_empirical_data(tmp_dir)
  db_path <- file.path(tmp_dir, "gate_base.duckdb")
  base <- compute_stigmergy_base_db(
    text_files = dat$text_files,
    edge_files = dat$edge_files,
    db_path = db_path,
    temp_dir = file.path(tmp_dir, "spill"),
    threads = 1L,
    keep_db = TRUE,
    min_total_count = 5L,
    min_users = 3L,
    show_progress = FALSE
  )

  # Verify kept DuckDB tables and exact match of SQL subtraction vs direct user-level computation
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = TRUE)
  on.exit(suppressWarnings(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE)), add = TRUE)
  kept_tables <- DBI::dbListTables(con)
  expect_true(all(c("active_uw_text", "overlap_users", "ties_1hop", "user_cent_delta",
                    "user_cent_panel", "user_tok_wave", "valid_vocab") %in% kept_tables))
  expect_named(base$centrality_stats, c("token", "n_cent_obs", "centrality_lift_raw", "cent_sd"))
  expect_named(base$centrality_wave_stats,
               c("token", "wave", "n_user", "sum_user", "ss_user", "n_nonuser", "sum_nonuser", "ss_nonuser"))

  utw <- DBI::dbGetQuery(con, "SELECT wave, user_id, token FROM user_tok_wave")
  ucd <- DBI::dbGetQuery(con, "SELECT wave, user_id, d FROM user_cent_delta")
  DBI::dbDisconnect(con, shutdown = TRUE)

  w1_users <- utw$user_id[utw$wave == 1L & utw$token == "rallysignal"]
  d_u <- ucd$d[ucd$wave == 1L & ucd$user_id %in% w1_users]
  d_n <- ucd$d[ucd$wave == 1L & !(ucd$user_id %in% w1_users)]
  row_w1 <- base$centrality_wave_stats |>
    dplyr::filter(.data$token == "rallysignal", .data$wave == 1L)
  expect_equal(row_w1$n_user, length(d_u))
  expect_equal(row_w1$n_nonuser, length(d_n))
  expect_equal(row_w1$sum_user, sum(d_u), tolerance = 1e-12)
  expect_equal(row_w1$sum_nonuser, sum(d_n), tolerance = 1e-12)
  expect_equal(row_w1$ss_user, sum(d_u^2), tolerance = 1e-12)
  expect_equal(row_w1$ss_nonuser, sum(d_n^2), tolerance = 1e-12)

  # Test exposure_gate = "lower_ci" vs "point", exposure_cap, and params recording
  res_ci <- score_stigmergy(base, exposure_mode = "pooled", min_exposure_lift = 0.1,
                            exposure_cap = 2.5, exposure_gate = "lower_ci")
  res_pt <- score_stigmergy(base, exposure_mode = "pooled", min_exposure_lift = 0.1,
                            exposure_cap = 2.5, exposure_gate = "point")

  expect_equal(res_ci$params$exposure_cap, 2.5)
  expect_equal(res_ci$params$exposure_gate, "lower_ci")
  expect_equal(res_pt$params$exposure_gate, "point")
  expect_true(all(c("exposure_lift_raw", "exposure_lift_se", "exposure_lift_lo", "exposure_lift_hi",
                    "cent_nonuser_mean", "cent_ci_lo", "cent_ci_hi") %in% names(res_ci$ranking)))
  expect_true(all(abs(res_ci$ranking$exposure_lift) <= 2.5))

  # Because exposure_lift_lo <= exposure_lift, lower_ci gate is never looser than point gate
  rk_ci <- res_ci$ranking[order(res_ci$ranking$token), ]
  rk_pt <- res_pt$ranking[order(res_pt$ranking$token), ]
  expect_true(all(!rk_ci$pass_exp | rk_pt$pass_exp))
  expect_equal(rk_ci$pass_exp, !is.na(rk_ci$exposure_lift_lo) & rk_ci$exposure_lift_lo >= 0.1)
  expect_equal(rk_pt$pass_exp, rk_pt$exposure_lift >= 0.1)

  expect_error(score_stigmergy(base, exposure_cap = 0), "exposure_cap")
  expect_error(score_stigmergy(base, exposure_cap = -1), "exposure_cap")
  expect_error(score_stigmergy(base, cent_prior_m = -0.5), "cent_prior_m")
})
