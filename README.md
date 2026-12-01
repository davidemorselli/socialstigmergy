# socialstigmergy

**Empirical Detection and Simulation of Social Stigmergy in Text Networks**

`socialstigmergy` provides two integrated toolkits for studying stigmergic linguistic coordination in longitudinal social networks:

1. **Empirical Detection Pipeline** (backed by out-of-core `DuckDB` processing):
   - `compute_stigmergy_base_db()`: Stage 1 heavy out-of-core aggregation of network edges, tokenized posts, author-level vocabulary entropy, wave-by-wave lagged network exposure, and lagged author centrality lift.
   - `score_stigmergy()`: Stage 2 instant in-memory scoring with pooled or within-wave empirical-Bayes exposure lift, centrality lift, winsorized composite scoring, and multi-gate signal flags.
   - `permute_stigmergy_db()`: Stage 3 read-only degree-preserving network rewiring and degree-stratified centrality permutation tests with Benjamini-Hochberg FDR correction.
   - `plot_stigmergy_dashboard()`, `inspect_decay_cloud()`, and `inspect_high_centrality_candidates()`: Stage 4 diagnostic dashboards and gray-pattern explorers.

2. **Longitudinal Simulation Suite**:
   - `build_small_world_baseline()`: Constructs row-stochastic small-world baseline affinity matrices.
   - `simulate_stigmergic_streams()`: Simulates agent-based stigmergic text-stream and network dynamics under `"hidden"`, `"emergent"`, or `"seeded"` regimes.
   - `detect_stigmergic_tokens()`: Blind post-hoc stigmergy detector on observable streams and transition matrices.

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
