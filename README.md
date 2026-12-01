# socialstigmergy

**Empirical Detection and Simulation of Social Stigmergy in Text Networks**

## What Does This Package Do?

In biology, **stigmergy** is how ants or termites coordinate without talking directly to each other: one individual leaves a trace in the environment (like a pheromone trail), and others respond to that trace, reinforcing it.

In online communities and social networks, **social stigmergy** works the same way through language. When a person uses a specific word, hashtag, or phrase, it leaves a visible "trace" in the shared social environment. Other people who see that trace may start using the word too, and using it can coincide with gaining new connections in the network.

`socialstigmergy` helps researchers and analysts study this phenomenon in two ways:

1. **Empirical Detection Pipeline** — Takes real-world text data (posts or messages over time) and network data (who interacts with or follows whom) and identifies which words are genuinely spreading through peer-to-peer social influence rather than random chatter or outside news shocks.
2. **Longitudinal Simulation Suite** — Generates synthetic social networks and text streams to test how stigmergic words emerge, spread, or stay hidden under controlled conditions.

## Installation

```r
# Install from GitHub
# install.packages("remotes")
remotes::install_github("davidemorselli/socialstigmergy")

# Or from a local clone
devtools::install("socialstigmergy")
```

## Quick Start

### Empirical Pipeline

```r
library(socialstigmergy)

# Stage 1: Run once on raw files and keep the compact database
base <- compute_stigmergy_base_db(
  text_files = text_files,
  edge_files = edge_files,
  period_labels = c("P1", "P2", "P3", "P4"),
  db_path = "base_core_unw.duckdb",
  keep_db = TRUE
)

# Stage 2: Fast in-memory scoring with exposure CIs and same-wave centrality comparison
res <- score_stigmergy(base, exposure_mode = "pooled")
summary(res, top_n = 20)

# Stage 3: Read-only permutation null test (holds activity and degree fixed)
res_perm <- permute_stigmergy_db(res, n_perm = 200L, seed = 42L)
plot(res_perm)

# Stage 4: Deep-dive diagnostic explorers
decay_audit <- inspect_decay_cloud(res)
hi_cent <- inspect_high_centrality_candidates(res, min_cent_obs = 5L)
```

### Simulation Suite

```r
library(socialstigmergy)

# Hidden mode (blind recovery of secret reactive words)
sim_hidden <- simulate_stigmergic_streams(
  mode = "hidden", n_hidden = 2, beta = 6.0, rho = 0.25, kappa = 12.0, seed = 101
)
summary(sim_hidden)

# Emergent mode (spontaneous symmetry breaking)
sim_emergent <- simulate_stigmergic_streams(
  mode = "emergent", surprise_thresh = 2.2, beta = 8.0, rho = 0.30, kappa = 12.0, seed = 202
)
summary(sim_emergent)

# Seeded mode (Wave-1 SIG_A vs. inert CTRL_B comparison)
sim_seeded <- simulate_stigmergic_streams(
  mode = "seeded", beta = 8.0, rho = 0.25, kappa = 15.0, seed = 101
)
summary(sim_seeded)
```

---

## How to Use the `socialstigmergy` Package

### 1. Empirical Detection Pipeline

The empirical pipeline is split into four stages. Splitting the work this way means large raw datasets only need to be processed once, and different scoring rules or null tests can then be run on the saved database without re-reading raw files.

#### Stage 1: Preparing the Data (`compute_stigmergy_base_db()`)
Stage 1 builds a clean, organized summary object and compact database from raw files.
- **Inputs:**
  - **Text files:** Posts or messages ordered by time period ("wave") with author IDs.
  - **Network files:** Edge lists showing who follows, replies to, or interacts with whom in each wave.
- **Process:**
  1. **Cleans and counts words:** Breaks posts into individual words (tokens) and filters out noise—such as overly rare words or stop-words—to produce a clean vocabulary.
  2. **Tracks word popularity over time:** For each word and each wave, counts how often the word appears (`share` of all words) and how many distinct authors use it (`reach` among active authors).
  3. **Checks network exposure:** For authors who have not used a word yet, checks whether their network connections used it in the previous wave, and whether those exposed authors then adopt the word in the current wave. This separates exposed adoption from unexposed (background) adoption.
  4. **Checks connectivity gains vs. non-users (centrality):** Measures how each author's share of network connections changes from one wave to the next, and compares authors who used the word in that wave against active core authors who did not use it in the same wave. Comparing against same-wave non-users cancels out wave-wide shifts in overall network activity.
- **Output:** A `"stigmergy_base"` object (backed by a fast local `DuckDB` database when `keep_db = TRUE`) storing pre-computed counts for instant scoring and read-only permutation testing.

```r
library(socialstigmergy)

base <- compute_stigmergy_base_db(
  text_files = text_files,
  edge_files = edge_files,
  period_labels = c("P1", "P2", "P3", "P4"),
  db_path = "base_core_unw.duckdb",
  keep_db = TRUE
)
```

#### Stage 2: Scoring and Flagging Words (`score_stigmergy()`)
Stage 2 takes the summary from Stage 1 and identifies which words match the signature of social stigmergy.
- **Inputs:** The `"stigmergy_base"` object from Stage 1, plus optional settings (such as which waves count as "early" vs. "late", exposure estimation mode, capping, and gate rules).
- **Process:**
  1. **Compares early vs. late usage:** Measures how much each word grew in volume (`log_fold_change`), in the share of active authors (`reach_gain`), and in steady wave-over-wave growth (`trend_cor`).
  2. **Measures peer-to-peer spread with capping and confidence intervals:** Compares adoption rates between non-users exposed to the word by their connections and unexposed non-users. Two modes are available:
     - **`"pooled"`** *(default)*: Combines exposure and adoption counts across every wave into a single overall ratio. This maximizes sample size, though early-peaking topics that fade later can show diluted or negative pooled ratios.
     - **`"within_wave"`**: Calculates exposure lift separately inside each wave and takes an inverse-variance weighted average across waves, preventing inactive or fading waves from distorting active peer-to-peer spread.
     To keep rare words with tiny base rates from producing extreme ratios, `score_stigmergy()` applies a symmetric cap (`exposure_cap`, default `4.0` on a log2 scale, while preserving the uncapped value in `exposure_lift_raw`) and computes a 95% confidence interval (`exposure_lift_lo`, `exposure_lift_hi`). By default (`exposure_gate = "lower_ci"`), a word only passes the exposure gate when the lower bound `exposure_lift_lo` clears `min_exposure_lift`.
  3. **Measures connectivity gains vs. same-wave non-users:** Computes `centrality_lift` (along with standard errors and 95% confidence bounds `cent_ci_lo`, `cent_ci_hi`) as the average gain in network connections from wave `u` to `u + 1` for word users minus non-users in wave `u`.
  4. **Builds the composite score:** Combines all five signals into a single `stigmergy_score` and applies five quality gates to filter out spam, tiny-group jargon, or outside news shocks.
- **Output:** An `"empirical_stigmergy"` object containing the full ranked vocabulary (`ranking`) and the shortlist of flagged words (`detected_tokens`).

```r
res <- score_stigmergy(base, exposure_mode = "pooled")
res_within <- score_stigmergy(base, exposure_mode = "within_wave")
```

#### Stage 3: Permutation Null Testing, Summarizing, and Visualizing (`permute_stigmergy_db()`, `summary()`, `plot_stigmergy_dashboard()`)
Stage 3 tests whether observed network lifts exceed random chance and displays the results in tables and charts.
- **`permute_stigmergy_db(res, n_perm = 200L)`:** Opens the Stage 1 `DuckDB` file in read-only mode and runs a permutation null test with a live progress bar and time-remaining estimate (`show_progress = TRUE`). Inside each wave, the test keeps the entire network (every tie and every author's degree) and every author's writing activity (number of distinct words used) fixed, while shuffling whole word sets among authors with matching activity and similar connection counts. This breaks the link between *which words* an author uses and *whom they are connected to*, producing null intervals (`exp_null_lo`, `exp_null_hi`, `cent_null_lo`, `cent_null_hi`), one-sided p-values (`p_exp`, `p_cent`), and false-discovery-rate adjusted p-values (`p_exp_fdr`, `p_cent_fdr`).
- **`summary(res, top_n = 20)`:** Prints a compact overview table of the top-scoring words with their key metrics (`stigmergy_score`, `log_fold_change`, `reach_gain`, `exposure_lift`, `exposure_lift_lo`, scaled `centrality_lift` multiplied by `1,000`, and permutation FDR columns when available).
- **`plot(res)` / `plot_stigmergy_dashboard(res)`:** Draws a multi-panel diagnostic dashboard showing:
  - **Word growth vs. author reach gain** (separating broad vocabulary expansion from single-account repetition).
  - **Peer-to-peer spread vs. gain in connections compared with non-users** (highlighting words that both spread through ties and coincide with higher connectivity).
  - **Period-by-period adoption trajectories** and **author vocabulary diversity (entropy)**.
  - **Observed lifts vs. 95% permutation null intervals** (automatically included when `permute_stigmergy_db()` has been run).

```r
res_perm <- permute_stigmergy_db(res, n_perm = 200L, seed = 42L)
summary(res_perm, top_n = 20)
plot(res_perm)
```

#### Stage 4: Deep-Dive Diagnostics (`inspect_decay_cloud()`, `inspect_high_centrality_candidates()`)
Stage 4 zooms in on ambiguous ("gray-pattern") words that warrant closer inspection.
- **`inspect_decay_cloud()`:** Examines words with strongly negative pooled exposure lifts caused by topics that spiked early and then disappeared (Simpson's Paradox). Comparing `"pooled"` and `"within_wave"` lifts separates wave-timing decay artifacts from genuine social avoidance.
- **`inspect_high_centrality_candidates()`:** Highlights non-detected words whose users gained noticeable network connections compared with non-users in the same wave (filtered by `min_cent_obs` and plotted with 95% confidence bars). It reports which gate(s) disqualified each word (`failed_gates`), helping spot localized sub-community cues.

```r
decay_audit <- inspect_decay_cloud(res)
hi_cent <- inspect_high_centrality_candidates(res, min_cent_obs = 5L)
```

### 2. Simulation Suite

To test theories or benchmark detection methods without real-world data, the simulation suite creates artificial social networks:

- **`build_small_world_baseline()`**
  Builds a baseline "small-world" social network (where most agents connect to nearby neighbors, with a few long-range bridges) represented as a transition/affinity matrix.

- **`simulate_stigmergic_streams()`**
  Simulates agents posting text and updating their network ties over time under one of three regimes:
  - `"hidden"`: Plants secret reactive words to test whether a blind detector can recover them.
  - `"emergent"`: Lets words spontaneously catch on and break symmetry without pre-labeled seeds.
  - `"seeded"`: Compares a seeded stigmergic signal (`SIG_A`) against an inert control word (`CTRL_B`).

- **`detect_stigmergic_tokens()`**
  Runs a blind post-hoc detector on simulated text streams and network matrices to see which tokens can be identified as stigmergic from observable behavior alone.

---

## How the Stigmergy Score Is Constructed

A word spreading through **social stigmergy** should do more than spike in volume: it should expand to new people, grow steadily, pass across existing network ties with statistical confidence, and not erode the social standing of those who use it.

To capture all five aspects, `score_stigmergy()` computes **five components** for each word:

1. **Text Amplification (`log_fold_change`, `z_lfc`)**
   Measures how much the word's share of total vocabulary grew from the early baseline waves to the late waves (on a log2 scale).
2. **Reach Gain (`reach_gain`, `z_reach`)**
   Measures the increase in the proportion of active authors using the word between early and late waves. This filters out spam where a handful of accounts repeat a word many times.
3. **Temporal Trend (`trend_cor`, `z_trend`)**
   Measures how steadily the word's usage rises across waves (correlation between word share and wave number).
4. **Network Exposure Lift (`exposure_lift`, `z_exp`)**
   Compares how likely non-users are to adopt the word in the next wave when **exposed** to it by a network connection versus when **unexposed** (log2 relative risk). It combines Empirical Bayes shrinkage (`eb_prior_m`), a symmetric log2 cap (`exposure_cap`, default `4.0`, with the uncapped estimate stored in `exposure_lift_raw`), and a 95% confidence interval (`exposure_lift_lo`, `exposure_lift_hi`) so tiny-sample words with low base rates cannot produce misleadingly huge ratios.
5. **Centrality Lift (`centrality_lift`, `z_cent`)**
   Measures the average gain in network connection share from wave `u` to `u + 1` for authors who used the word in wave `u`, minus the average change for active core non-users in the same wave `u`. Comparing against same-wave non-users removes wave-level baseline swings caused by overall changes in network density.

### Combining the Components
1. **Standardization & Capping (Winsorization):** Each of the five components is standardized into a z-score (standard deviations above or below the vocabulary average) and capped at `[-z_cap, +z_cap]` (default `±4.0`). Capping prevents a single extreme metric from dominating the overall score.
2. **Averaging:** The `stigmergy_score` is the average of the available capped z-scores (all 5 when both exposure and centrality data are present).

### The Five Detection Gates
A high `stigmergy_score` alone is not enough—a word is only flagged as **`detected`** if it passes **all five** independent quality gates:
- `pass_score`: `stigmergy_score >= score_threshold` (default `1.5`, i.e., +1.5 SD above average)
- `pass_lfc`: `log_fold_change >= min_lfc` (default `0.75`)
- `pass_reach`: `reach_gain >= min_reach_gain` (default `0.01`, or +1 percentage point of active authors)
- `pass_exp`: `exposure_lift_lo >= min_exposure_lift` when `exposure_gate = "lower_ci"` (default `0.25`, requiring 95% confidence that exposed non-users are at least ~19% more likely to adopt the word; setting `exposure_gate = "point"` checks the point estimate `exposure_lift` instead)
- `pass_cent`: `centrality_lift >= min_centrality_lift` (default `0.0`, ensuring word users do not lose network connections relative to non-users in the same wave)

---

## How to Interpret the Output

Running `res <- score_stigmergy(base)` (and optionally `res <- permute_stigmergy_db(res)`) returns an `"empirical_stigmergy"` object with clear diagnostic fields:

- **`res$detected_tokens`**: A character vector of words that passed all five gates simultaneously. These are the primary candidates for social stigmergy.
- **`res$ranking`**: A table of *all* valid vocabulary words sorted from highest to lowest `stigmergy_score`:
  - **`stigmergy_score > 1.5`**: Strong overall candidate across multiple dimensions.
  - **`stigmergy_score` around `0`**: Typical vocabulary behavior with no unusual coordination.
  - **`stigmergy_score < 0`**: Declining or below-average words.
  - **`exposure_lift`, `exposure_lift_raw`, `exposure_lift_lo`, `exposure_lift_hi`**: Capped and uncapped log2 exposure lifts along with the 95% confidence interval. When a rare word has a high raw lift but `exposure_lift_lo < min_exposure_lift`, sample size is too small to rule out noise.
  - **`centrality_lift`, `cent_ci_lo`, `cent_ci_hi`**: Excess change in network connection share for word users compared with non-users in the same wave (stored in raw share units in `ranking`, and multiplied by `1,000` in `summary()` and plots for readability).
  - **`pass_score`, `pass_lfc`, `pass_reach`, `pass_exp`, `pass_cent`**: Logical (`TRUE`/`FALSE`) columns showing *why* a word was or was not detected. For instance, a word with `pass_lfc = TRUE` and `pass_reach = TRUE` but `pass_exp = FALSE` typically reflects an outside news shock or uncertain small-sample spread rather than verified peer-to-peer contagion.
- **`res$permutation`**: Populated after running `permute_stigmergy_db(res)`. Contains `results` with null means, 95% null intervals, raw p-values (`p_exp`, `p_cent`), and Benjamini-Hochberg adjusted p-values (`p_exp_fdr`, `p_cent_fdr`). Words with `p_exp_fdr < 0.05` or `p_cent_fdr < 0.05` show peer spread or connectivity gains exceeding what would happen simply from active or well-connected authors talking more.
- **`summary(res, top_n = 20)`**: Prints a readable table of the top-ranked words with scaled `centrality_lift` (`x 1,000`), `exposure_lift_lo`, and permutation FDR values when present.
- **`plot(res)` / `plot_stigmergy_dashboard(res)`**: Visualizes word growth, peer spread, connectivity gains versus non-users, diffusion trajectories, entropy, and (when permuted) observed network lifts against their 95% permutation null intervals.
