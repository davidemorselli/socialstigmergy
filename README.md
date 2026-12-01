# socialstigmergy

**Empirical Detection and Simulation of Social Stigmergy in Text Networks**

## What Does This Package Do?

In biology, **stigmergy** is how ants or termites coordinate without talking directly to each other: one individual leaves a trace in the environment (like a pheromone trail), and others respond to that trace, reinforcing it.

In online communities and social networks, **social stigmergy** works the same way through language. When a person uses a specific word, hashtag, or phrase, it leaves a visible "trace" in the shared social environment. Other people who see that trace may start using the word too, and using it can even change who connects with whom in the network.

`socialstigmergy` helps researchers and analysts study this phenomenon in two ways:

1. **Empirical Detection Pipeline** — Takes real-world text data (posts/messages over time) and network data (who interacts with or follows whom) and identifies which words are genuinely spreading through peer-to-peer social influence rather than just random chatter or outside news shocks.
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

# Stage 1: Run once and save
base <- compute_stigmergy_base_db(
  text_files = text_files,
  edge_files = edge_files,
  period_labels = c("P1", "P2", "P3", "P4"),
  db_path = "base_core_unw.duckdb",
  keep_db = TRUE
)

# Stage 2: Instant in-memory scoring (within-wave avoids pooling decay)
res <- score_stigmergy(base, exposure_mode = "within_wave")
summary(res, top_n = 20)

# Stage 3: Read-only permutation tests
res_perm <- permute_stigmergy_db(res, n_perm = 500L)
plot(res_perm)

# Stage 4: Diagnostic explorers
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

## How to Use the Functions

### 1. Empirical Detection Pipeline

The empirical pipeline is split into four stages. Splitting the work this way means large raw datasets only need to be processed once, and different scoring rules can then be tested almost instantaneously.

#### Stage 1: Preparing the Data (`compute_stigmergy_base_db()`)
Stage 1 builds a clean, organized summary table from raw files.
- **Inputs:**
  - **Text files:** Posts or messages with timestamps/waves and author IDs.
  - **Network files:** Edge lists showing who follows, replies to, or interacts with whom in each wave.
- **Process:**
  1. **Cleans and counts words:** Breaks posts into individual words (tokens) and filters out noise—such as overly rare words or stop-words—to produce a clean, valid vocabulary.
  2. **Tracks word popularity over time:** For each word and each time period ("wave"), counts how often the word appears (`share` of all words) and how many different people use it (`reach` among active authors).
  3. **Checks network exposure:** For people who *haven't* used a word yet, checks whether their network neighbors used it in the previous wave, and whether those exposed people then adopt the word in the current wave. This separates exposed adoption from unexposed (background) adoption.
  4. **Checks social standing (centrality):** Measures whether people who use a word in one wave become more connected in the network in the next wave, compared to their own baseline connectivity.
- **Output:** A `"stigmergy_base"` object (backed by a fast local `DuckDB` database) that stores all these pre-computed counts so Stage 2 can run almost instantaneously.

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
Stage 2 takes the summary from Stage 1 and determines which words look like genuine social stigmergy.
- **Inputs:** The `"stigmergy_base"` object from Stage 1, plus optional rules (such as which waves count as "early" vs. "late", or how strict the detection thresholds should be).
- **Process:**
  1. **Compares early vs. late usage:** Measures how much each word grew in volume and in the number of unique authors.
  2. **Measures peer-to-peer spread:** Compares adoption rates between people exposed to the word by their connections and people who were not exposed. Two modes are available:
     - **`"pooled"`** *(default)*: Combines all exposure and adoption counts across every wave into a single overall ratio. This maximizes sample size, but if a word is only contagious during specific waves or fades later on, combining all waves can dilute the signal.
     - **`"within_wave"`**: Calculates the exposure lift separately inside each wave and then takes a weighted average. Because exposed and unexposed people are compared within the same time period, inactive or fading waves do not dilute active peer-to-peer spread.
  3. **Builds the composite score:** Combines all five signals into a single `stigmergy_score` and applies five quality gates to filter out spam, niche jargon, or outside news shocks.
- **Output:** An `"empirical_stigmergy"` object containing the full ranked vocabulary (`ranking`) and the shortlist of flagged words (`detected_tokens`).

```r
res <- score_stigmergy(base, exposure_mode = "within_wave")
```

#### Stage 3: Summarizing and Visualizing (`summary()`, `plot()`, `plot_stigmergy_dashboard()`)
Stage 3 provides a high-level overview of the results so the main findings can be inspected at a glance.
- **`summary(res, top_n = 20)`:** Prints a clean table of the top-scoring words along with their individual metrics (`stigmergy_score`, `log_fold_change`, `reach_gain`, `exposure_lift`, `centrality_lift`, and detection status) for quick comparison.
- **`plot(res)` / `plot_stigmergy_dashboard(res)`:** Draws a multi-panel diagnostic dashboard showing:
  - How words compare on **text growth vs. network exposure lift** (separating genuine peer-to-peer spread from outside news shocks).
  - How words compare on **exposure lift vs. centrality lift** (showing whether a word boosts its users' social standing).
  - Which words pass all five detection gates versus borderline ("gray-pattern") candidates.

```r
summary(res, top_n = 20)
plot(res)
```

#### Stage 4: Deep-Dive Diagnostics (`inspect_decay_cloud()`, `inspect_high_centrality_candidates()`)
Stage 4 zooms in on interesting or ambiguous ("gray-pattern") words that may need closer inspection.
- **`inspect_decay_cloud()`:** Examines words that spiked and then faded, or behaved inconsistently across waves. Comparing `"pooled"` and `"within_wave"` exposure lifts helps distinguish temporary fads or wave-specific bursts from lasting peer-to-peer coordination.
- **`inspect_high_centrality_candidates()`:** Highlights words whose users gained noticeable network centrality in the following wave (filtered by `min_cent_obs` to ensure enough observations). This helps identify emerging influencers or coordination hubs even if a word did not pass every single detection gate.

```r
decay_audit <- inspect_decay_cloud(res)
hi_cent <- inspect_high_centrality_candidates(res, min_cent_obs = 5L)
```

### 2. Simulation Suite

To test theories or benchmark detection methods without real-world data, the simulation suite creates artificial social networks:

- **`build_small_world_baseline()`**
  Builds a baseline "small-world" social network (where most people are connected to nearby neighbors, with a few long-range bridges) represented as a transition/affinity matrix.

- **`simulate_stigmergic_streams()`**
  Simulates agents posting text and updating their network ties over time under one of three regimes:
  - `"hidden"`: Plants secret reactive words to test whether a blind detector can recover them.
  - `"emergent"`: Lets words spontaneously catch on and break symmetry without pre-labeled seeds.
  - `"seeded"`: Compares a seeded stigmergic signal (`SIG_A`) against an inert control word (`CTRL_B`).

- **`detect_stigmergic_tokens()`**
  Runs a blind post-hoc detector on simulated text streams and network matrices to see which tokens can be identified as stigmergic from observable behavior alone.

---

## How the Stigmergy Score Is Constructed

A word that is truly spreading through **social stigmergy** shouldn't just spike in volume—it should also spread to new people, grow consistently, pass from connected peers, and optionally boost the social standing of those who use it.

To capture all of this, `score_stigmergy()` combines **five components** for each word:

1. **Text Amplification (`log_fold_change`, `z_lfc`)**
   Measures how much the word's share of total vocabulary grew from the early baseline waves to the late waves (on a log2 scale).
2. **Reach Gain (`reach_gain`, `z_reach`)**
   Measures the increase in the proportion of active authors using the word between early and late waves. This filters out spam where one account repeats a word many times.
3. **Temporal Trend (`trend_cor`, `z_trend`)**
   Measures how steadily the word's usage rises across waves (correlation between word share and wave number).
4. **Network Exposure Lift (`exposure_lift`, `z_exp`)**
   Compares how likely non-users are to adopt the word in the next wave if they were **exposed** to it by a network connection versus if they were **unexposed**. It uses Empirical Bayes shrinkage (`eb_prior_m`) so rare words with tiny sample sizes don't produce misleadingly huge ratios.
5. **Centrality Lift (`centrality_lift`, `z_cent`)**
   Measures whether authors who use the word in one wave tend to gain network centrality (connectedness) in the following wave.

### Combining the Components
1. **Standardization & Capping (Winsorization):** Each of the five components is standardized into a z-score (how many standard deviations a word is above or below the vocabulary average) and capped at `[-z_cap, +z_cap]` (default `±4.0`). Capping prevents a single extreme metric from hijacking the overall score.
2. **Averaging:** The `stigmergy_score` is the simple average of the available capped z-scores (usually 5, or fewer if network exposure/centrality data are not present).

### The Five Detection Gates
A high `stigmergy_score` alone is not enough—a word is only flagged as **`detected`** if it passes **all five** independent quality gates:
- `pass_score`: `stigmergy_score >= score_threshold` (default `1.5`, i.e., +1.5 SD above average)
- `pass_lfc`: `log_fold_change >= min_lfc` (default `0.75`)
- `pass_reach`: `reach_gain >= min_reach_gain` (default `0.01`, or +1 percentage point of active authors)
- `pass_exp`: `exposure_lift >= min_exposure_lift` (default `0.25`, meaning exposed non-users are at least ~19% more likely to adopt the word)
- `pass_cent`: `centrality_lift >= min_centrality_lift` (default `0.0`, ensuring the word is not linked to a loss of connectivity)

---

## How to Interpret the Output

Running `res <- score_stigmergy(base)` returns an `"empirical_stigmergy"` object with several ways to inspect the results:

- **`res$detected_tokens`**: A character vector of the words that passed all five gates. These are the strongest candidates for genuine social stigmergy.
- **`res$ranking`**: A table of *all* valid words sorted from highest to lowest `stigmergy_score`.
  - **`stigmergy_score > 1.5`**: Strong overall candidate across multiple dimensions.
  - **`stigmergy_score` around `0`**: Average vocabulary behavior (no unusual coordination).
  - **`stigmergy_score < 0`**: Declining or below-average words.
  - **`pass_score`, `pass_lfc`, `pass_reach`, `pass_exp`, `pass_cent`**: Boolean (`TRUE`/`FALSE`) columns showing *why* a word was or wasn't detected. For example, a word with `pass_lfc = TRUE` and `pass_reach = TRUE` but `pass_exp = FALSE` likely spiked due to an outside news event or broadcast rather than peer-to-peer network contagion.
- **`summary(res, top_n = 20)`**: Gives a quick, human-readable snapshot of the top-ranked words and their key metrics.
- **`plot(res)` / `plot_stigmergy_dashboard(res)`**: Visualizes where words sit in the trade-off between raw text growth, network exposure lift, and centrality lift, making it easy to spot outliers and borderline ("gray-pattern") candidates.
