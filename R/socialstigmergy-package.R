#' socialstigmergy: Empirical Detection and Simulation of Social Stigmergy
#'
#' Tools for detecting empirical stigmergic signals in longitudinal social media
#' text and interaction networks, alongside longitudinal agent-based network
#' text-stream simulations.
#'
#' @details
#' This package looks for **stigmergic words**—words, phrases, or slogans that
#' act like social "breadcrumbs" coordinating how a community talks. In simple
#' terms, it hunts for words that grow quickly, spread to more authors, catch
#' on through social connections, and reward the people who use them with more
#' attention in the next time period.
#'
#' ## Empirical Detection Pipeline (Step by Step)
#'
#' - **Stage 1: Heavy Lifting & Data Preparation (`compute_stigmergy_base_db()`)**
#'   Because social media datasets can be huge, this step uses a fast on-disk
#'   database (DuckDB) to process your raw files **once** and save a compact
#'   summary:
#'   1. *Load the social network:* Reads who interacted with or retweeted whom
#'      in each time period, cleans usernames, and optionally filters out weak
#'      ties (`min_edge_weight`) or focuses on the connected core network
#'      (`core_network_only`).
#'   2. *Clean posts & extract words:* Removes links, `@mentions`, symbols,
#'      and common filler words, keeping only words used often enough to be
#'      meaningful.
#'   3. *Measure language variety & word popularity:* Tracks how varied each
#'      author's vocabulary is (entropy) and calculates each word's share of
#'      the conversation and author reach in every period.
#'   4. *Track social spread across periods:* Checks whether people connected
#'      to someone who used a word in one period are more likely to start using
#'      it themselves in the next period.
#'   5. *Track popularity boosts:* Checks whether using a word in one period is
#'      followed by a boost in an author's network attention in the next period,
#'      compared against that same author's own personal average.
#'   6. *Shrink the database:* Drops temporary scratch tables and returns a
#'      lightweight summary object you can save and reuse anytime.
#'
#' - **Stage 2: Fast Scoring & Flagging Signals (`score_stigmergy()`)**
#'   Runs in under a second on the Stage 1 summary so you can freely adjust
#'   thresholds:
#'   1. *Growth & trend:* Compares early vs. late periods for share growth,
#'      reach gain, and steady upward trend.
#'   2. *Social spread score:* Compares adoption rates between connected
#'      (exposed) and unconnected (unexposed) users, with a small-sample safety
#'      cushion (`eb_prior_m`). You can compare all periods pooled together or
#'      within each period separately (`within_wave`).
#'   3. *Overall score & hurdles:* Combines all five metrics (capped by
#'      `z_cap` so one extreme metric cannot hijack the ranking) into
#'      `stigmergy_score`, flagging a word as detected only if it clears every
#'      hurdle at once (`score_threshold`, `min_lfc`, `min_reach_gain`,
#'      `min_exposure_lift`, `min_centrality_lift`).
#'
#' - **Stage 3: Charts, Summaries & Diagnostic Explorers**
#'   - `plot_stigmergy_dashboard()`: Draws four diagnostic charts (Growth vs.
#'     Reach, Social Spread vs. Popularity Boost, Adoption Over Time, and
#'     Vocabulary Variety Over Time).
#'   - `summary()`: Prints a readable overview table and displays the dashboard.
#'   - `inspect_decay_cloud()`: Audits words with strongly negative pooled
#'     scores to check whether they are short-lived fads (Simpson's Paradox).
#'   - `inspect_high_centrality_candidates()`: Audits non-detected "near-miss"
#'     words that show strong popularity boosts, listing which hurdle(s)
#'     disqualified them.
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
#'   and lagged centrality statistics.
#' - [score_stigmergy()]: Stage 2 fast in-memory scoring with pooled or
#'   within-wave empirical-Bayes exposure lift, centrality lift, and composite
#'   detection gates.
#' - [plot_stigmergy_dashboard()], [inspect_decay_cloud()], and
#'   [inspect_high_centrality_candidates()]: Stage 3 visualization and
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
