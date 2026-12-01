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

  # Stage 3: read-only permutations
  res_perm <- permute_stigmergy_db(
    res_within,
    tokens = c("rallysignal", "alpha", "bravo"),
    n_perm = 25L,
    perm_strata = 3L,
    perm_seed = 42L,
    attach_to_obj = TRUE
  )
  expect_s3_class(res_perm, "empirical_stigmergy")
  expect_false(is.null(res_perm$permutation))
  expect_equal(nrow(res_perm$permutation$results), 3L)
  expect_true(all(c("p_exp", "p_exp_fdr", "p_cent", "p_cent_fdr") %in% names(res_perm$ranking)))

  perm_only <- permute_stigmergy_db(
    res_within,
    tokens = c("rallysignal", "alpha"),
    n_perm = 10L,
    attach_to_obj = FALSE
  )
  expect_type(perm_only, "list")
  expect_equal(nrow(perm_only$results), 2L)

  # Stage 4: dashboard, summary, explorers
  plots <- plot_stigmergy_dashboard(res_perm, print_plots = FALSE)
  expect_s3_class(plots$detection, "ggplot")
  expect_s3_class(plots$network, "ggplot")
  expect_s3_class(plots$adoption, "ggplot")
  expect_s3_class(plots$entropy, "ggplot")
  expect_s3_class(plots$permutation, "ggplot")

  pdf_file <- file.path(tmp_dir, "plots.pdf")
  grDevices::pdf(pdf_file)
  on.exit(if (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  expect_output(summary(res_perm, plot = TRUE, top_n = 5), "Stigmergy Summary")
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
  expect_error(permute_stigmergy_db(res, n_perm = 5L), "Persistent DuckDB file not found")
})
