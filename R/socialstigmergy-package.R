#' socialstigmergy: Empirical Detection and Simulation of Social Stigmergy
#'
#' Tools for detecting empirical stigmergic signals in longitudinal social media
#' text and interaction networks, alongside longitudinal agent-based network
#' text-stream simulations.
#'
#' @details
#' This package identifies **stigmergic words** -- words, phrases, or slogans
#' that act like shared environmental traces coordinating how a community talks.
#' It detects words that grow in volume, expand across distinct authors, spread
#' through prior-period network connections, and coincide with gains in network
#' connectivity compared with non-users in the same period.
#'
#' ## Empirical Detection Pipeline (Step by Step)
#'
#' - **Stage 1: Heavy Lifting & Data Preparation (`compute_stigmergy_base_db()`)**
#'   Processes raw longitudinal files **once** in an on-disk DuckDB database and
#'   saves a compact summary object:
#'   1. *Load the social network:* Reads period-level interaction ties, cleans
#'      account identifiers, and optionally prunes weak ties (`min_edge_weight`)
#'      or restricts analysis to the connected core (`core_network_only`).
#'   2. *Clean posts & extract words:* Removes links, `@mentions`, symbols, and
#'      stop-words, retaining words that meet minimum count and author thresholds.
#'   3. *Measure language variety & word popularity:* Tracks author-level
#'      vocabulary diversity (Shannon entropy) and computes word share and
#'      active-author reach in every period.
#'   4. *Track social spread across periods:* Records whether non-users exposed
#'      to a word through prior-period neighbors adopt it in the current period
#'      more often than unexposed non-users.
#'   5. *Track connectivity gains vs. non-users:* Compares each author's change
#'      in network connectivity share (`u` to `u + 1`) between authors who used
#'      the word at period `u` and active core non-users in the same period.
#'   6. *Compact the database:* Drops scratch tables while keeping the compact
#'      tables required for downstream read-only permutation tests.
#'
#' - **Stage 2: Fast Scoring & Detection Gates (`score_stigmergy()`)**
#'   Runs in milliseconds on the Stage 1 summary:
#'   1. *Growth & trend:* Compares early vs. late periods for word share growth,
#'      reach gain, and monotonic upward trend.
#'   2. *Capped exposure lift & confidence intervals:* Computes Empirical Bayes
#'      log2 relative risk (`eb_prior_m`) under `"pooled"` or `"within_wave"`
#'      mode, applies a symmetric cap (`exposure_cap`, default `4.0`) to tame
#'      small-sample ratio spikes, and computes delta-method 95% confidence
#'      bounds (`exposure_lift_lo`, `exposure_lift_hi`).
#'   3. *Composite score & five gates:* Combines standardized, winsorized
#'      components (`z_cap`) into `stigmergy_score` and flags a word as
#'      `detected` only when all five gates pass simultaneously -- requiring the
#'      lower 95% exposure bound `exposure_lift_lo >= min_exposure_lift` by
#'      default (`exposure_gate = "lower_ci"`).
#'
#' - **Stage 3: Permutation Null Test (`permute_stigmergy_db()`)**
#'   Tests whether observed exposure and centrality lifts exceed chance under a
#'   null model that holds the network (every tie and author degree) and each
#'   author's period activity (distinct vocabulary words used) fixed, shuffling
#'   token sets across authors within activity-by-degree strata per period.
#'
#' - **Stage 4: Summaries, Dashboard & Diagnostic Explorers**
#'   - `summary()` and `plot_stigmergy_dashboard()`: Prints top-ranked words
#'     (with scaled centrality lift and exposure lower bounds) and renders the
#'     multi-panel diagnostic dashboard (including the permutation null panel
#'     when `permute_stigmergy_db()` has been run).
#'   - `inspect_decay_cloud()`: Diagnoses strongly negative pooled exposure
#'     lifts caused by early-peaking topics (Simpson's Paradox).
#'   - `inspect_high_centrality_candidates()`: Audits non-detected words with
#'     elevated connectivity gains versus non-users and reports which gate(s)
#'     disqualified each candidate.
#'
#' ## Simulation Suite
#'
#' - `build_small_world_baseline()`: Builds a small-world baseline network
#'   where each agent balances original writing against quoting neighbors.
#' - `simulate_stigmergic_streams()`: Simulates how words spread and reshape
#'   network attention over time under `"hidden"`, `"emergent"`, or `"seeded"`
#'   regimes.
#' - `detect_stigmergic_tokens()`: Blindly scores simulated word streams to
#'   test whether the detector recovers true stigmergic signals.
#'
#' @section Empirical Detection Pipeline:
#' - [compute_stigmergy_base_db()]: Stage 1 out-of-core DuckDB aggregation of
#'   network edges, tokenized text, vocabulary entropy, lagged exposure counts,
#'   and per-wave user vs. non-user centrality change statistics.
#' - [score_stigmergy()]: Stage 2 fast in-memory scoring with capped pooled or
#'   within-wave Empirical Bayes exposure lift, 95% confidence intervals,
#'   same-wave non-user centrality comparison, and five detection gates.
#' - [permute_stigmergy_db()]: Stage 3 read-only permutation null test
#'   preserving network degree and per-author period activity.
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
