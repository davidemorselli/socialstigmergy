#' socialstigmergy: Empirical Detection and Simulation of Social Stigmergy
#'
#' Tools for detecting empirical stigmergic signals in longitudinal social media
#' text and interaction networks, alongside longitudinal agent-based network
#' text-stream simulations.
#'
#' @section Empirical Detection Pipeline:
#' - [compute_stigmergy_base_db()]: Stage 1 out-of-core DuckDB aggregation of
#'   network edges, tokenized text, vocabulary entropy, lagged exposure counts,
#'   and lagged centrality statistics.
#' - [score_stigmergy()]: Stage 2 fast in-memory scoring with pooled or
#'   within-wave empirical-Bayes exposure lift, centrality lift, and composite
#'   detection gates.
#' - [permute_stigmergy_db()]: Stage 3 read-only degree-preserving network
#'   rewiring and degree-stratified centrality permutation tests.
#' - [plot_stigmergy_dashboard()], [inspect_decay_cloud()], and
#'   [inspect_high_centrality_candidates()]: Stage 4 visualization and
#'   diagnostic explorers.
#'
#' @section Simulation Suite:
#' - [build_small_world_baseline()]: Constructs a row-stochastic small-world
#'   baseline affinity matrix.
#' - [simulate_stigmergic_streams()]: Simulates longitudinal stigmergic text
#'   streams under `"hidden"`, `"emergent"`, or `"seeded"` regimes.
#' - [detect_stigmergic_tokens()]: Blind post-hoc detector operating on
#'   simulated wave streams and transition matrices.
#'
#' @keywords internal
#' @importFrom rlang .data
"_PACKAGE"
