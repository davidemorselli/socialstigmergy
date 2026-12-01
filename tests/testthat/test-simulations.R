test_that("build_small_world_baseline returns a valid row-stochastic matrix", {
  set.seed(1)
  P <- build_small_world_baseline(N = 12, k = 4, p_rewire = 0.2, self_weight = 0.4)
  expect_true(is.matrix(P))
  expect_equal(dim(P), c(12L, 12L))
  expect_equal(rowSums(P), rep(1, 12L), tolerance = 1e-12)
  expect_equal(diag(P), rep(0.4, 12L), tolerance = 1e-12)
  expect_true(all(P >= 0))
})

test_that("simulate_stigmergic_streams works in hidden, emergent, and seeded modes", {
  sim_h <- simulate_stigmergic_streams(
    N = 12, T_waves = 6, steps_per_wave = 120, vocab_size = 50,
    mode = "hidden", n_hidden = 1L, hidden_rank_range = c(10L, 25L),
    beta = 6.0, rho = 0.25, kappa = 10.0, seed = 101
  )
  expect_s3_class(sim_h, "stigmergy")
  expect_equal(sim_h$params$mode, "hidden")
  expect_length(sim_h$hidden_truth, 1L)
  expect_true(all(c("detection", "adoption", "entropy", "heatmap") %in% names(sim_h$plots)))
  expect_output(print(sim_h), "<stigmergy simulation>")
  expect_output(summary(sim_h, plot = FALSE, show_table = TRUE), "Blind Stigmergic Network Simulation Summary")

  sim_e <- simulate_stigmergic_streams(
    N = 12, T_waves = 6, steps_per_wave = 120, vocab_size = 50,
    mode = "emergent", surprise_thresh = 2.0,
    beta = 6.0, rho = 0.25, kappa = 10.0, seed = 202
  )
  expect_s3_class(sim_e, "stigmergy")
  expect_equal(sim_e$params$mode, "emergent")
  expect_length(sim_e$hidden_truth, 0L)
  expect_output(summary(sim_e, plot = FALSE), "Mode: EMERGENT")

  sim_s <- simulate_stigmergic_streams(
    N = 12, T_waves = 6, steps_per_wave = 120, vocab_size = 50,
    mode = "seeded", seed_nodes = c(1L, 2L), seed_count = 6L,
    beta = 8.0, rho = 0.25, kappa = 12.0, seed = 303
  )
  expect_s3_class(sim_s, "stigmergy")
  expect_equal(sim_s$params$mode, "seeded")
  expect_true(all(c("adoption", "heatmap", "entropy") %in% names(sim_s$plots)))
  expect_output(print(sim_s), "SIG_A")
  expect_output(summary(sim_s, plot = FALSE), "Stigmergic Network Text-Stream Simulation Summary")

  # Verify plot() S3 method renders cleanly for both blind and seeded modes
  pdf_file <- tempfile(fileext = ".pdf")
  on.exit(unlink(pdf_file), add = TRUE)
  grDevices::pdf(pdf_file)
  on.exit(if (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(sim_h))
  expect_invisible(plot(sim_s))
  grDevices::dev.off()
  expect_true(file.exists(pdf_file))
})

test_that("detect_stigmergic_tokens works with and without P_history", {
  sim_s <- simulate_stigmergic_streams(
    N = 12, T_waves = 6, steps_per_wave = 150, vocab_size = 40,
    mode = "seeded", seed_nodes = c(1L, 2L), seed_count = 8L,
    beta = 8.0, rho = 0.2, kappa = 12.0, seed = 77
  )

  det_with_net <- detect_stigmergic_tokens(sim_s$wave_streams, P_history = sim_s$P_history)
  det_text_only <- detect_stigmergic_tokens(sim_s$wave_streams, P_history = NULL)

  expect_true(det_with_net$used_network_metric)
  expect_false(det_text_only$used_network_metric)
  expect_true(is.data.frame(det_with_net$ranking))
  expect_equal(nrow(det_with_net$share_mat), 6L)
})

test_that("simulate_stigmergic_streams validates parameter bounds", {
  expect_error(simulate_stigmergic_streams(rho = 1.5), "rho must be between 0 and 1")
  expect_error(simulate_stigmergic_streams(eta = -0.1), "eta must be between 0 and 1")
  expect_error(simulate_stigmergic_streams(self_weight = 2), "self_weight must be between 0 and 1")
  expect_error(simulate_stigmergic_streams(beta = -1), "non-negative")
})

