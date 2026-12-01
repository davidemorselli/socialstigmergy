#' Stage 1: Out-of-Core DuckDB Computation for Empirical Stigmergy
#'
#' Processes longitudinal text files and network edge files across multiple
#' periods ("waves") using an out-of-core DuckDB database. Computes filtered
#' vocabulary statistics, author-level vocabulary entropy, wave-by-wave lagged
#' network exposure counts, and lagged author centrality lift statistics.
#' Designed to be run once and saved (e.g. via [saveRDS()]) for instant
#' downstream re-scoring with [score_stigmergy()] and read-only permutation
#' testing with [permute_stigmergy_db()].
#'
#' @param text_files Character vector of paths to period-level text files
#'   (`.csv` or `.rds`), ordered chronologically. Must contain at least 3
#'   periods.
#' @param edge_files Character vector of paths to period-level network edge
#'   files (`.csv`, `.parquet`, or `.rds`), aligned with `text_files`. Missing
#'   periods may be specified as `NA` or `""`.
#' @param period_labels Optional character vector of human-readable labels for
#'   each period. Defaults to `"P1"`, `"P2"`, etc.
#' @param author_col Name of the author ID column in `text_files`.
#' @param text_col Name of the post text column in `text_files`.
#' @param from_col Name of the source node column in `edge_files`.
#' @param to_col Name of the target node column in `edge_files`.
#' @param weight_col Optional name of the edge weight column in `edge_files`.
#'   Set to `NULL` if no weight column is present.
#' @param edge_direction Direction convention of `from_col -> to_col` in
#'   `edge_files`: `"retweeter_to_author"` (default) or
#'   `"author_to_retweeter"`.
#' @param db_path File path for the DuckDB database created on disk.
#' @param temp_dir Directory used by DuckDB for temporary disk spilling.
#' @param memory_limit Memory limit string passed to DuckDB (e.g., `"6GB"`).
#' @param threads Integer number of CPU threads allocated to DuckDB.
#' @param keep_db Logical; if `TRUE` (default), retains the compacted DuckDB
#'   file on disk so [permute_stigmergy_db()] can run read-only permutations
#'   later.
#' @param edge_mode Whether network ties are treated as `"undirected"`
#'   (default) or `"directed"`.
#' @param unweighted Logical; if `TRUE` (default), sets every surviving edge's
#'   weight to `1.0` and deduplicates parallel edges per period so each
#'   connected pair counts once. Because `exposure_lift` only checks whether a
#'   tie exists, this mainly changes `centrality_lift`: `TRUE` measures
#'   **breadth** (whether using a word connects an author to more distinct peers
#'   next period compared with non-users in the same wave), while `FALSE`
#'   measures **intensity** (whether using a word deepens existing ties).
#' @param core_network_only Logical; if `TRUE` (default), restricts text
#'   processing, vocabulary filtering, share growth, reach, and entropy strictly
#'   to authors who appear in the network files, skipping peripheral authors
#'   before tokenization. Setting this to `TRUE` aligns all metrics and plots
#'   onto the exact same connected population so outside mass-media chatter does
#'   not mask core-network convergence or flatten entropy.
#' @param include_2hop_via_absent Logical; if `TRUE`, adds indirect 2-hop
#'   exposure mediated by network nodes absent from the text corpus. Defaults
#'   to `FALSE`.
#' @param min_edge_weight Numeric minimum raw edge weight filter (strictly
#'   greater than `min_edge_weight`) applied while streaming edge files into
#'   DuckDB, **before** `unweighted = TRUE` converts weights to `1.0`. At `0`
#'   (default), every positive edge is kept. Raising it (e.g., to `1.5` or the
#'   median edge weight) prunes weak or incidental ties before binarizing,
#'   reducing noise, database size, and runtime.
#' @param max_mediator_deg Integer upper bound on mediator degree when
#'   `include_2hop_via_absent = TRUE`.
#' @param new_adopters_only Logical; if `TRUE` (default), excludes users who
#'   already emitted a token in the immediately preceding wave from being
#'   counted as exposed or adopting in the current wave.
#' @param custom_stopwords Character vector of additional stopwords to exclude
#'   during tokenization.
#' @param keep_hashtags Logical; if `TRUE`, retains `#` prefixes on hashtags.
#'   Defaults to `FALSE`.
#' @param drop_rt_prefix_posts Logical; if `TRUE` (default), removes posts
#'   beginning with `RT @` before tokenization.
#' @param min_total_count Integer minimum total occurrences across all periods
#'   for a token to enter the valid vocabulary.
#' @param min_users Integer minimum number of distinct authors emitting a token
#'   for it to enter the valid vocabulary.
#' @param normalize_entropy Logical; if `TRUE` (default), normalizes Shannon
#'   entropy by `log2(K_vocab)` onto `[0, 1]`.
#' @param show_progress Logical; if `TRUE` (default), displays a 7-step
#'   progress bar.
#'
#' @return An S3 object of class `"stigmergy_base"` containing:
#' \describe{
#'   \item{db_path}{Normalized path to the compacted DuckDB file (or `NULL` if
#'     `keep_db = FALSE`).}
#'   \item{meta}{List of dataset metadata, counts, and structural settings.}
#'   \item{valid_vocab}{Tibble of filtered vocabulary tokens and totals.}
#'   \item{wave_activity}{Tibble of total tokens and active authors per wave.}
#'   \item{token_wave_stats}{Complete wave-by-token tibble of counts, users,
#'     shares, and author reach.}
#'   \item{entropy_summary}{Tibble of mean and SD author-level entropy by wave.}
#'   \item{M_elig_wave}{Tibble of eligible user-wave counts for exposure.}
#'   \item{exposure_wave_stats}{Compact wave-by-token exposure and adoption
#'     counts used by [score_stigmergy()].}
#'   \item{centrality_stats}{Token-level lagged centrality difference:
#'     `centrality_lift_raw` is the difference, pooled across waves with
#'     weights `n_user`, between the mean change in centrality share
#'     (`u` to `u + 1`) of users of the token at wave `u` and that of non-users
#'     (overlap users active in text at `u` who did not use it). `n_cent_obs`
#'     is the number of user observations; `cent_sd` satisfies
#'     `cent_se = cent_sd / sqrt(n_cent_obs)`.}
#'   \item{centrality_wave_stats}{Per token-wave sufficient statistics
#'     (`n_user`, `sum_user`, `ss_user`, `n_nonuser`, `sum_nonuser`,
#'     `ss_nonuser`) of that change, used for Welch-style standard errors.}
#' }
#'
#' @seealso [score_stigmergy()], [permute_stigmergy_db()]
#' @export
compute_stigmergy_base_db <- function(
    text_files,
    edge_files,
    period_labels = NULL,
    author_col = "author",
    text_col = "text",
    from_col = "source",
    to_col = "target",
    weight_col = "weight",
    edge_direction = c("retweeter_to_author", "author_to_retweeter"),
    db_path = "stigmergy_base.duckdb",
    temp_dir = tempdir(),
    memory_limit = "6GB",
    threads = max(1L, parallel::detectCores() - 1L),
    keep_db = TRUE,
    edge_mode = c("undirected", "directed"),
    unweighted = TRUE,
    core_network_only = TRUE,
    include_2hop_via_absent = FALSE,
    min_edge_weight = 0,
    max_mediator_deg = 250L,
    new_adopters_only = TRUE,
    custom_stopwords = character(0),
    keep_hashtags = FALSE,
    drop_rt_prefix_posts = TRUE,
    min_total_count = 15L,
    min_users = 5L,
    normalize_entropy = TRUE,
    show_progress = TRUE
) {
  edge_direction <- match.arg(edge_direction)
  edge_mode <- match.arg(edge_mode)

  T_waves <- length(text_files)
  if (T_waves < 3L) stop("Need at least 3 text periods.")
  if (is.null(period_labels)) period_labels <- paste0("P", seq_len(T_waves))

  n_steps <- 7L
  use_cli <- isTRUE(show_progress) && requireNamespace("cli", quietly = TRUE)
  pb_id <- NULL
  pb_base <- NULL

  if (isTRUE(show_progress)) {
    if (use_cli) {
      pb_id <- cli::cli_progress_bar(
        total = n_steps,
        format = "{cli::pb_spin} {cli::pb_bar} {cli::pb_percent} | {cli::pb_status} [{cli::pb_elapsed}]",
        status = "1/7 Initializing DuckDB...",
        clear = FALSE
      )
      on.exit(try(cli::cli_progress_done(id = pb_id), silent = TRUE), add = TRUE)
    } else {
      pb_base <- utils::txtProgressBar(min = 0, max = n_steps, style = 3)
      on.exit(try(close(pb_base), silent = TRUE), add = TRUE)
    }
  }

  pb_step <- function(step, msg) {
    if (!isTRUE(show_progress)) return(invisible(NULL))
    if (use_cli) {
      cli::cli_progress_update(id = pb_id, set = step, status = msg, force = TRUE)
    } else {
      utils::setTxtProgressBar(pb_base, step)
    }
  }

  if (!dir.exists(temp_dir)) dir.create(temp_dir, recursive = TRUE)
  if (file.exists(db_path)) unlink(db_path)
  if (file.exists(paste0(db_path, ".wal"))) unlink(paste0(db_path, ".wal"))

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
  on.exit({
    try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE)
    if (!isTRUE(keep_db)) {
      unlink(db_path)
      unlink(paste0(db_path, ".wal"))
    }
  }, add = TRUE)

  esc_str <- function(x) gsub("'", "''", x, fixed = TRUE)
  DBI::dbExecute(con, sprintf("SET memory_limit = '%s';", esc_str(memory_limit)))
  DBI::dbExecute(con, sprintf("SET temp_directory = '%s';", esc_str(normalizePath(temp_dir, mustWork = FALSE))))
  DBI::dbExecute(con, sprintf("SET threads = %d;", as.integer(threads)))
  DBI::dbExecute(con, "SET preserve_insertion_order = false;")

  # --- Step 1: Stream edges ---
  pb_step(1L, "2/7 Streaming edge files into DuckDB...")

  DBI::dbExecute(con, "CREATE TABLE rt_edges (wave INTEGER, user_id VARCHAR, target_user_id VARCHAR, weight DOUBLE);")
  q_from <- as.character(DBI::dbQuoteIdentifier(con, from_col))
  q_to   <- as.character(DBI::dbQuoteIdentifier(con, to_col))
  has_wt_col <- !is.null(weight_col)
  q_wt_raw <- if (has_wt_col) sprintf("TRY_CAST(%s AS DOUBLE)", DBI::dbQuoteIdentifier(con, weight_col)) else "1.0"
  wt_out_sql <- if (isTRUE(unweighted) || !has_wt_col) "1.0" else "wt_raw"
  wt_filter_sql <- if (has_wt_col) sprintf("AND wt_raw IS NOT NULL AND wt_raw > %g", as.numeric(min_edge_weight)) else ""

  norm_sql <- function(col_expr) {
    sprintf("lower(regexp_replace(regexp_replace(trim(CAST(%s AS VARCHAR)), '^@', ''), '^agent_', ''))", col_expr)
  }
  u_col <- if (edge_direction == "retweeter_to_author") norm_sql(q_from) else norm_sql(q_to)
  t_col <- if (edge_direction == "retweeter_to_author") norm_sql(q_to) else norm_sql(q_from)

  for (w in seq_along(edge_files)) {
    fpath <- edge_files[w]
    if (is.na(fpath) || fpath == "") next
    if (!file.exists(fpath)) stop("Edge file not found: ", fpath)

    if (grepl("\\.rds$", fpath, ignore.case = TRUE)) {
      df_e <- readRDS(fpath)
      wt_raw <- if (has_wt_col) as.numeric(df_e[[weight_col]]) else rep(1.0, nrow(df_e))
      tmp_e <- tibble::tibble(
        wave = as.integer(w),
        user_id = tolower(stringr::str_remove(stringr::str_remove(trimws(as.character(
          df_e[[if (edge_direction == "retweeter_to_author") from_col else to_col]]
        )), "^@"), "^agent_")),
        target_user_id = tolower(stringr::str_remove(stringr::str_remove(trimws(as.character(
          df_e[[if (edge_direction == "retweeter_to_author") to_col else from_col]]
        )), "^@"), "^agent_")),
        wt_raw = wt_raw
      ) |>
        dplyr::filter(
          !is.na(.data$user_id), .data$user_id != "",
          !is.na(.data$target_user_id), .data$target_user_id != "",
          .data$user_id != .data$target_user_id
        )
      if (has_wt_col) {
        tmp_e <- dplyr::filter(tmp_e, !is.na(.data$wt_raw), .data$wt_raw > min_edge_weight)
      }
      tmp_e <- tmp_e |>
        dplyr::mutate(weight = if (isTRUE(unweighted) || !has_wt_col) 1.0 else .data$wt_raw) |>
        dplyr::select("wave", "user_id", "target_user_id", "weight")
      DBI::dbWriteTable(con, "rt_edges", tmp_e, append = TRUE)
      rm(df_e, tmp_e)
      gc(FALSE)
    } else {
      src_fn <- if (grepl("\\.parquet$", fpath, ignore.case = TRUE)) {
        sprintf("read_parquet('%s')", esc_str(fpath))
      } else {
        sprintf("read_csv_auto('%s', header = true)", esc_str(fpath))
      }
      DBI::dbExecute(con, sprintf("
        INSERT INTO rt_edges
        SELECT %d AS wave, u_id, t_id, %s AS weight
        FROM (SELECT %s AS u_id, %s AS t_id, %s AS wt_raw FROM %s)
        WHERE u_id IS NOT NULL AND u_id <> ''
          AND t_id IS NOT NULL AND t_id <> ''
          AND u_id <> t_id %s;
      ", as.integer(w), wt_out_sql, u_col, t_col, q_wt_raw, src_fn, wt_filter_sql))
    }
  }

  if (isTRUE(unweighted)) {
    DBI::dbExecute(con, "
      CREATE TABLE rt_edges_dedup AS SELECT DISTINCT wave, user_id, target_user_id, 1.0 AS weight FROM rt_edges;
      DROP TABLE rt_edges;
      ALTER TABLE rt_edges_dedup RENAME TO rt_edges;
    ")
  }

  DBI::dbExecute(con, "CREATE TABLE net_nodes AS SELECT user_id FROM rt_edges UNION SELECT target_user_id AS user_id FROM rt_edges;")
  n_rts       <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM rt_edges;")$n
  n_net_nodes <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM net_nodes;")$n

  if (isTRUE(core_network_only) && n_net_nodes == 0L) stop("No edges found for `core_network_only = TRUE`.")
  core_node_vec <- if (isTRUE(core_network_only)) DBI::dbGetQuery(con, "SELECT user_id FROM net_nodes;")$user_id else NULL

  # --- Step 2: Tokenize text wave-by-wave ---
  pb_step(2L, "3/7 Tokenizing text files into DuckDB...")

  contractions_no_apos <- c(
    "weve", "dont", "cant", "wont", "didnt", "doesnt", "isnt", "arent",
    "wasnt", "werent", "havent", "hasnt", "hadnt", "wouldnt", "couldnt",
    "shouldnt", "ive", "youve", "theyve", "youre", "theyre", "thats",
    "theres", "heres", "whats", "whos", "lets", "youll", "theyll", "im"
  )
  sw_vec <- unique(tolower(c(
    tidytext::stop_words$word, contractions_no_apos,
    c("rt", "via", "amp", "https", "http", "t.co"), custom_stopwords
  )))
  tok_pattern <- if (isTRUE(keep_hashtags)) "[^#[:alnum:]_']+" else "[^[:alnum:]_']+"

  DBI::dbExecute(con, "CREATE TABLE tokens_raw (wave INTEGER, user_id VARCHAR, token VARCHAR);")
  n_posts_total <- 0L

  for (w in seq_len(T_waves)) {
    fpath <- text_files[w]
    if (!file.exists(fpath)) stop("Text file not found: ", fpath)
    df_t <- if (grepl("\\.rds$", fpath, ignore.case = TRUE)) {
      readRDS(fpath)
    } else {
      readr::read_csv(fpath, show_col_types = FALSE)
    }
    if (!all(c(author_col, text_col) %in% names(df_t))) {
      stop(sprintf("Text file %d missing '%s' or '%s'.", w, author_col, text_col))
    }

    df_clean <- tibble::tibble(
      user_id = tolower(stringr::str_remove(stringr::str_remove(trimws(as.character(df_t[[author_col]])), "^@"), "^agent_")),
      text = tidyr::replace_na(as.character(df_t[[text_col]]), "")
    ) |>
      dplyr::filter(!is.na(.data$user_id), .data$user_id != "")

    if (isTRUE(core_network_only)) {
      df_clean <- dplyr::filter(df_clean, .data$user_id %in% core_node_vec)
    }
    if (isTRUE(drop_rt_prefix_posts)) {
      df_clean <- dplyr::filter(df_clean, !stringr::str_detect(.data$text, stringr::regex("^rt\\s+@", ignore_case = TRUE)))
    }
    n_posts_total <- n_posts_total + nrow(df_clean)
    if (nrow(df_clean) == 0L) {
      rm(df_t, df_clean)
      gc(FALSE)
      next
    }

    clean_text <- df_clean$text |>
      stringr::str_replace_all("https?://\\S+|www\\.\\S+", " ") |>
      stringr::str_replace_all("@[A-Za-z0-9_]+", " ") |>
      stringr::str_replace_all("&|<|>", " ") |>
      stringr::str_replace_all(stringr::regex("\\brt\\b", ignore_case = TRUE), " ")
    if (!isTRUE(keep_hashtags)) clean_text <- stringr::str_replace_all(clean_text, "#", "")
    df_clean$text <- clean_text

    tok_w <- df_clean |>
      tidytext::unnest_tokens(
        output = "token",
        input = "text",
        token = "regex",
        pattern = tok_pattern,
        to_lower = TRUE
      ) |>
      dplyr::mutate(
        wave = as.integer(w),
        token = stringr::str_replace_all(.data$token, "^'+|'+$", "")
      ) |>
      dplyr::filter(
        nchar(.data$token) >= 3L,
        !stringr::str_detect(.data$token, "^[0-9]+$"),
        !(.data$token %in% sw_vec),
        !(stringr::str_remove(.data$token, "^#") %in% sw_vec)
      ) |>
      dplyr::select("wave", "user_id", "token")

    DBI::dbWriteTable(con, "tokens_raw", tok_w, append = TRUE)
    rm(df_t, df_clean, clean_text, tok_w)
    gc(FALSE)
  }

  DBI::dbExecute(con, sprintf("
    CREATE TABLE valid_vocab AS
    SELECT token, COUNT(*) AS total_count, COUNT(DISTINCT user_id) AS total_users
    FROM tokens_raw
    GROUP BY token
    HAVING COUNT(*) >= %d AND COUNT(DISTINCT user_id) >= %d;
  ", as.integer(min_total_count), as.integer(min_users)))

  valid_vocab <- tibble::as_tibble(DBI::dbGetQuery(con, "SELECT * FROM valid_vocab;"))
  K_vocab <- nrow(valid_vocab)
  if (K_vocab < 5L) stop("Fewer than 5 tokens passed frequency filters.")

  DBI::dbExecute(con, "
    CREATE TABLE tokens_filt AS
    SELECT t.wave, t.user_id, t.token FROM tokens_raw t INNER JOIN valid_vocab v ON t.token = v.token;
    DROP TABLE tokens_raw;
    CREATE TABLE user_tok_wave AS SELECT DISTINCT wave, user_id, token FROM tokens_filt;
    CREATE TABLE active_uw_text AS SELECT DISTINCT wave, user_id FROM tokens_filt;
    CREATE TABLE text_authors AS SELECT DISTINCT user_id FROM tokens_filt;
    CREATE TABLE overlap_users AS SELECT user_id FROM text_authors INTERSECT SELECT user_id FROM net_nodes;
  ")

  n_text_authors <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM text_authors;")$n
  n_overlap      <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM overlap_users;")$n

  # --- Step 3: Entropy & Token-Wave Stats ---
  pb_step(3L, "4/7 Computing entropy & token-wave tables in DuckDB...")

  ent_denom <- if (isTRUE(normalize_entropy)) log2(K_vocab) else 1.0
  entropy_summary <- tibble::as_tibble(DBI::dbGetQuery(con, sprintf("
    WITH counts AS (SELECT wave, user_id, token, COUNT(*) AS n FROM tokens_filt GROUP BY wave, user_id, token),
         probs AS (SELECT wave, user_id, CAST(n AS DOUBLE) / SUM(n) OVER (PARTITION BY wave, user_id) AS p FROM counts),
         user_ent AS (SELECT wave, user_id, (-SUM(p * log2(p))) / %.12f AS entropy FROM probs GROUP BY wave, user_id)
    SELECT wave, AVG(entropy) AS mean_entropy, COALESCE(STDDEV_SAMP(entropy), 0.0) AS sd_entropy
    FROM user_ent GROUP BY wave ORDER BY wave;
  ", ent_denom))) |>
    dplyr::mutate(label = period_labels[.data$wave])

  corpus_probs <- valid_vocab$total_count / sum(valid_vocab$total_count)
  H_W <- (-sum(corpus_probs * log2(corpus_probs))) / ent_denom

  wave_activity <- tibble::as_tibble(DBI::dbGetQuery(con, "
    SELECT wave, COUNT(*) AS wave_tokens, COUNT(DISTINCT user_id) AS active_users
    FROM tokens_filt GROUP BY wave ORDER BY wave;
  "))

  tok_wave_raw <- tibble::as_tibble(DBI::dbGetQuery(con, "
    SELECT wave, token, COUNT(*) AS tok_count, COUNT(DISTINCT user_id) AS tok_users
    FROM tokens_filt GROUP BY wave, token;
  "))
  DBI::dbExecute(con, "DROP TABLE tokens_filt;")

  token_wave_stats <- tok_wave_raw |>
    tidyr::complete(
      wave = seq_len(T_waves),
      token = valid_vocab$token,
      fill = list(tok_count = 0L, tok_users = 0L)
    ) |>
    dplyr::left_join(wave_activity, by = "wave") |>
    dplyr::mutate(
      wave_tokens = tidyr::replace_na(.data$wave_tokens, 1L),
      active_users = tidyr::replace_na(.data$active_users, 1L),
      share = .data$tok_count / .data$wave_tokens,
      reach = .data$tok_users / .data$active_users
    )

  # --- Step 4: Wave-by-Wave Exposure Counts (Supports BOTH Pooled & Within-Wave Lift) ---
  pb_step(4L, "5/7 Computing wave-by-wave lagged network exposure counts...")

  if (edge_mode == "undirected") {
    DBI::dbExecute(con, "
      CREATE TABLE adj_edges AS
      SELECT wave AS wave_prev, user_id AS ego, target_user_id AS alter_id FROM rt_edges
      UNION
      SELECT wave AS wave_prev, target_user_id AS ego, user_id AS alter_id FROM rt_edges;
    ")
  } else {
    DBI::dbExecute(con, "CREATE TABLE adj_edges AS SELECT DISTINCT wave AS wave_prev, user_id AS ego, target_user_id AS alter_id FROM rt_edges;")
  }

  DBI::dbExecute(con, sprintf("
    CREATE TABLE ties_1hop AS
    SELECT a.wave_prev, a.wave_prev + 1 AS wave, a.ego, a.alter_id
    FROM adj_edges a
    INNER JOIN active_uw_text e  ON e.wave = a.wave_prev + 1 AND e.user_id = a.ego
    INNER JOIN active_uw_text al ON al.wave = a.wave_prev    AND al.user_id = a.alter_id
    WHERE a.wave_prev + 1 <= %d;
    CREATE TABLE elig_1hop AS SELECT DISTINCT wave, ego AS user_id FROM ties_1hop;
    CREATE TABLE exposed_1hop AS
    SELECT DISTINCT t.wave, t.ego AS user_id, u.token
    FROM ties_1hop t
    INNER JOIN user_tok_wave u ON u.wave = t.wave_prev AND u.user_id = t.alter_id;
  ", as.integer(T_waves)))

  n_elig_1hop <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM elig_1hop;")$n
  n_elig_2hop <- 0L
  n_mediators_used <- 0L
  DBI::dbExecute(con, "CREATE TABLE elig_2hop (wave INTEGER, user_id VARCHAR);")
  DBI::dbExecute(con, "CREATE TABLE exposed_2hop (wave INTEGER, user_id VARCHAR, token VARCHAR);")

  if (isTRUE(include_2hop_via_absent) && n_rts > 0L) {
    DBI::dbExecute(con, sprintf("
      CREATE TABLE edges_to_absent AS
      SELECT a.wave_prev, a.ego, a.alter_id AS mediator
      FROM adj_edges a
      LEFT JOIN active_uw_text al ON al.wave = a.wave_prev AND al.user_id = a.alter_id
      WHERE al.user_id IS NULL;
      CREATE TABLE valid_mediators AS
      SELECT wave_prev, mediator FROM edges_to_absent GROUP BY wave_prev, mediator
      HAVING COUNT(DISTINCT ego) >= 2 AND COUNT(DISTINCT ego) <= %d;
      CREATE TABLE peer_to_med AS
      SELECT e.wave_prev, e.ego AS peer, e.mediator FROM edges_to_absent e
      INNER JOIN valid_mediators vm USING (wave_prev, mediator)
      INNER JOIN active_uw_text p ON p.wave = e.wave_prev AND p.user_id = e.ego;
      CREATE TABLE ego_to_med AS
      SELECT e.wave_prev, e.wave_prev + 1 AS wave, e.ego, e.mediator FROM edges_to_absent e
      INNER JOIN valid_mediators vm USING (wave_prev, mediator)
      INNER JOIN active_uw_text g ON g.wave = e.wave_prev + 1 AND g.user_id = e.ego
      WHERE e.wave_prev + 1 <= %d;
      CREATE TABLE med_peer_counts AS SELECT wave_prev, mediator, COUNT(DISTINCT peer) AS n_peers FROM peer_to_med GROUP BY wave_prev, mediator;
      CREATE TABLE ego_med_elig AS
      SELECT g.wave_prev, g.wave, g.ego, g.mediator FROM ego_to_med g
      INNER JOIN med_peer_counts m USING (wave_prev, mediator)
      LEFT JOIN (SELECT DISTINCT wave_prev, mediator, peer AS ego FROM peer_to_med) pf
        ON pf.wave_prev = g.wave_prev AND pf.mediator = g.mediator AND pf.ego = g.ego
      WHERE m.n_peers - (CASE WHEN pf.ego IS NOT NULL THEN 1 ELSE 0 END) >= 1;
      INSERT INTO elig_2hop SELECT DISTINCT wave, ego AS user_id FROM ego_med_elig;
      CREATE TABLE med_tok_counts AS
      SELECT p.wave_prev, p.mediator, u.token, COUNT(DISTINCT p.peer) AS n_tok_peers
      FROM peer_to_med p INNER JOIN user_tok_wave u ON u.wave = p.wave_prev AND u.user_id = p.peer
      GROUP BY p.wave_prev, p.mediator, u.token;
      INSERT INTO exposed_2hop
      SELECT DISTINCT g.wave, g.ego AS user_id, mt.token FROM ego_med_elig g
      INNER JOIN med_tok_counts mt ON mt.wave_prev = g.wave_prev AND mt.mediator = g.mediator
      LEFT JOIN user_tok_wave eu ON eu.wave = g.wave_prev AND eu.user_id = g.ego AND eu.token = mt.token
      WHERE mt.n_tok_peers - (CASE WHEN eu.token IS NOT NULL THEN 1 ELSE 0 END) >= 1;
    ", as.integer(max_mediator_deg), as.integer(T_waves)))
    n_elig_2hop <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM elig_2hop;")$n
    n_mediators_used <- DBI::dbGetQuery(con, "SELECT COUNT(DISTINCT mediator) AS n FROM ego_med_elig;")$n
  }

  DBI::dbExecute(con, "CREATE TABLE eligible_uw AS SELECT * FROM elig_1hop UNION SELECT * FROM elig_2hop;")
  DBI::dbExecute(con, "CREATE TABLE exposed_uwt AS SELECT * FROM exposed_1hop UNION SELECT * FROM exposed_2hop;")

  M_elig_wave <- tibble::as_tibble(DBI::dbGetQuery(con, "SELECT wave, COUNT(*) AS M_elig_w FROM eligible_uw GROUP BY wave ORDER BY wave;"))
  M_elig <- sum(M_elig_wave$M_elig_w)
  has_exposure <- M_elig > 0L

  if (has_exposure) {
    if (isTRUE(new_adopters_only)) {
      DBI::dbExecute(con, sprintf("
        CREATE TABLE prior_use AS SELECT wave + 1 AS wave, user_id, token FROM user_tok_wave WHERE wave + 1 <= %d;
        CREATE TABLE exposed_final AS
        SELECT ex.wave, ex.user_id, ex.token FROM exposed_uwt ex
        LEFT JOIN prior_use p ON p.wave = ex.wave AND p.user_id = ex.user_id AND p.token = ex.token
        WHERE p.token IS NULL;
        CREATE TABLE adoptions_final AS
        SELECT u.wave, u.user_id, u.token FROM user_tok_wave u
        INNER JOIN eligible_uw e ON e.wave = u.wave AND e.user_id = u.user_id
        LEFT JOIN prior_use p ON p.wave = u.wave AND p.user_id = u.user_id AND p.token = u.token
        WHERE p.token IS NULL;
      ", as.integer(T_waves)))

      prior_wave <- tibble::as_tibble(DBI::dbGetQuery(con, "
        SELECT p.wave, p.token, COUNT(*) AS n_prior_w
        FROM prior_use p INNER JOIN eligible_uw e ON e.wave = p.wave AND e.user_id = p.user_id
        GROUP BY p.wave, p.token;
      "))
    } else {
      DBI::dbExecute(con, "
        CREATE TABLE exposed_final AS SELECT * FROM exposed_uwt;
        CREATE TABLE adoptions_final AS
        SELECT u.wave, u.user_id, u.token FROM user_tok_wave u
        INNER JOIN eligible_uw e ON e.wave = u.wave AND e.user_id = u.user_id;
      ")
      prior_wave <- tibble::tibble(wave = integer(0), token = character(0), n_prior_w = numeric(0))
    }

    exp_wave <- tibble::as_tibble(DBI::dbGetQuery(con, "
      SELECT ex.wave, ex.token,
             COUNT(*) AS n_exp_total_w,
             SUM(CASE WHEN ad.token IS NOT NULL THEN 1 ELSE 0 END) AS n_exp_adopt_w
      FROM exposed_final ex
      LEFT JOIN adoptions_final ad ON ad.wave = ex.wave AND ad.user_id = ex.user_id AND ad.token = ex.token
      GROUP BY ex.wave, ex.token;
    "))

    adopt_wave <- tibble::as_tibble(DBI::dbGetQuery(con, "
      SELECT wave, token, COUNT(*) AS n_tot_adopt_w FROM adoptions_final GROUP BY wave, token;
    "))

    exposure_wave_stats <- tidyr::expand_grid(wave = M_elig_wave$wave, token = valid_vocab$token) |>
      dplyr::left_join(M_elig_wave, by = "wave") |>
      dplyr::left_join(prior_wave, by = c("wave", "token")) |>
      dplyr::left_join(exp_wave, by = c("wave", "token")) |>
      dplyr::left_join(adopt_wave, by = c("wave", "token")) |>
      dplyr::mutate(
        M_elig_w        = as.numeric(.data$M_elig_w),
        n_prior_w       = tidyr::replace_na(as.numeric(.data$n_prior_w), 0),
        n_exp_total_w   = tidyr::replace_na(as.numeric(.data$n_exp_total_w), 0),
        n_exp_adopt_w   = tidyr::replace_na(as.numeric(.data$n_exp_adopt_w), 0),
        n_tot_adopt_w   = tidyr::replace_na(as.numeric(.data$n_tot_adopt_w), 0),
        M_elig_tok_w    = pmax(0, .data$M_elig_w - .data$n_prior_w),
        n_unexp_total_w = pmax(0, .data$M_elig_tok_w - .data$n_exp_total_w),
        n_unexp_adopt_w = pmax(0, .data$n_tot_adopt_w - .data$n_exp_adopt_w)
      )
  } else {
    exposure_wave_stats <- tibble::tibble(
      wave = integer(0), token = character(0), M_elig_w = numeric(0),
      n_prior_w = numeric(0), n_exp_total_w = numeric(0), n_exp_adopt_w = numeric(0),
      n_tot_adopt_w = numeric(0), M_elig_tok_w = numeric(0),
      n_unexp_total_w = numeric(0), n_unexp_adopt_w = numeric(0)
    )
  }

  # --- Step 5: Lagged Centrality Lift + Sample Size & SD ---
  pb_step(5L, "6/7 Computing lagged centrality lift, sample sizes & SDs...")

  has_cent_lift <- (n_overlap > 0L) && (n_rts > 0L)
  if (has_cent_lift) {
    DBI::dbWriteTable(con, "wave_list", tibble::tibble(wave = seq_len(T_waves)), overwrite = TRUE)
    if (edge_mode == "undirected") {
      DBI::dbExecute(con, "CREATE TABLE node_strength_raw AS SELECT wave, user_id, weight FROM rt_edges UNION ALL SELECT wave, target_user_id AS user_id, weight FROM rt_edges;")
    } else {
      DBI::dbExecute(con, "CREATE TABLE node_strength_raw AS SELECT wave, target_user_id AS user_id, weight FROM rt_edges;")
    }

    DBI::dbExecute(con, "
      CREATE TABLE user_cent_panel AS
      WITH wave_totals AS (SELECT wave, SUM(weight) AS wave_w FROM node_strength_raw GROUP BY wave),
           node_w_wave AS (
             SELECT n.wave, n.user_id, SUM(n.weight) AS node_w
             FROM node_strength_raw n INNER JOIN overlap_users o ON o.user_id = n.user_id
             GROUP BY n.wave, n.user_id
           ),
           grid AS (
             SELECT w.wave, o.user_id,
                    COALESCE(nw.node_w, 0.0) AS node_w,
                    COALESCE(nw.node_w, 0.0) / GREATEST(COALESCE(wt.wave_w, 1.0), 1.0) AS cent_share
             FROM wave_list w CROSS JOIN overlap_users o
             LEFT JOIN node_w_wave nw ON nw.wave = w.wave AND nw.user_id = o.user_id
             LEFT JOIN wave_totals wt ON wt.wave = w.wave
           )
      SELECT wave, user_id, node_w, cent_share,
             cent_share - AVG(cent_share) OVER (PARTITION BY user_id) AS cent_dev
      FROM grid;
    ")

    # Own-baseline outcome: d = cent_share(u+1) - cent_share(u) for overlap users
    # active in text at wave u. Differencing against the user's own wave-u share
    # cancels the wave level (which flips sign when the all-wave mean is used,
    # because many users have zero edges in a given wave) and the user's
    # stable popularity. Users of token t at u are compared with NON-users of t
    # at u from the same population (active_uw_text x overlap_users) and the
    # same wave. Non-user sums come from wave totals minus user sums (no
    # token x user cross join).
    DBI::dbExecute(con, sprintf("
      CREATE TABLE user_cent_delta AS
      SELECT a.wave, a.user_id, c2.cent_share - c1.cent_share AS d
      FROM active_uw_text a
      INNER JOIN overlap_users o ON o.user_id = a.user_id
      INNER JOIN user_cent_panel c1 ON c1.wave = a.wave AND c1.user_id = a.user_id
      INNER JOIN user_cent_panel c2 ON c2.wave = a.wave + 1 AND c2.user_id = a.user_id
      WHERE a.wave + 1 <= %d;
    ", as.integer(T_waves)))

    centrality_wave_stats <- tibble::as_tibble(DBI::dbGetQuery(con, "
      WITH tot AS (
        SELECT wave, COUNT(*) AS n_all, SUM(d) AS s_all, SUM(d * d) AS ss_all
        FROM user_cent_delta GROUP BY wave
      ),
      usr AS (
        SELECT u.token, u.wave, COUNT(*) AS n_user, SUM(c.d) AS sum_user, SUM(c.d * c.d) AS ss_user
        FROM user_tok_wave u
        INNER JOIN user_cent_delta c ON c.wave = u.wave AND c.user_id = u.user_id
        GROUP BY u.token, u.wave
      )
      SELECT usr.token, usr.wave,
             CAST(usr.n_user AS DOUBLE) AS n_user, usr.sum_user, usr.ss_user,
             CAST(tot.n_all - usr.n_user AS DOUBLE) AS n_nonuser,
             tot.s_all - usr.sum_user AS sum_nonuser,
             tot.ss_all - usr.ss_user AS ss_nonuser
      FROM usr INNER JOIN tot ON tot.wave = usr.wave
      ORDER BY usr.token, usr.wave;
    "))

    # Pooled difference (users minus non-users), weighted across waves by n_user.
    centrality_stats <- .centrality_diff_from_stats(centrality_wave_stats, cent_prior_m = 0) |>
      dplyr::select("token", "n_cent_obs", "centrality_lift_raw", "cent_sd")

    if (nrow(centrality_stats) == 0L) has_cent_lift <- FALSE
  } else {
    centrality_stats <- tibble::tibble(
      token = valid_vocab$token,
      n_cent_obs = 0L,
      centrality_lift_raw = 0,
      cent_sd = 0
    )
    centrality_wave_stats <- tibble::tibble(
      token = character(0), wave = integer(0), n_user = numeric(0), sum_user = numeric(0),
      ss_user = numeric(0), n_nonuser = numeric(0), sum_nonuser = numeric(0), ss_nonuser = numeric(0)
    )
  }

  # --- Step 6: Slim Persistent DB to Minimal Permutation Tables Only ---
  pb_step(6L, "7/7 Compacting persistent DuckDB for future read-only permutations...")

  drop_list <- c(
    "rt_edges", "adj_edges", "exposed_1hop", "exposed_2hop", "exposed_uwt",
    "exposed_final", "adoptions_final", "elig_1hop", "elig_2hop", "eligible_uw",
    "prior_use", "node_strength_raw", "wave_list", "text_authors", "net_nodes",
    "edges_to_absent", "valid_mediators", "peer_to_med", "ego_to_med",
    "med_peer_counts", "ego_med_elig", "med_tok_counts"
  )
  for (tb in drop_list) DBI::dbExecute(con, sprintf("DROP TABLE IF EXISTS %s;", tb))
  DBI::dbExecute(con, "CHECKPOINT;")

  pb_step(7L, "Base computation complete")

  overlap_pct <- 100 * n_overlap / max(1, n_text_authors)
  base_obj <- list(
    db_path = if (isTRUE(keep_db)) normalizePath(db_path, mustWork = FALSE) else NULL,
    meta = list(
      T_waves = T_waves, period_labels = period_labels,
      edge_mode = edge_mode, unweighted = isTRUE(unweighted) || !has_wt_col,
      core_network_only = core_network_only,
      include_2hop_via_absent = include_2hop_via_absent,
      min_edge_weight = min_edge_weight, new_adopters_only = new_adopters_only,
      normalize_entropy = normalize_entropy, H_W = H_W, K_vocab = K_vocab,
      n_posts = as.integer(n_posts_total), n_rts = as.integer(n_rts),
      n_text_authors = as.integer(n_text_authors), n_net_nodes = as.integer(n_net_nodes),
      n_overlap_users = as.integer(n_overlap), overlap_pct_text = overlap_pct,
      n_eligible_uw = as.integer(M_elig), n_elig_1hop = as.integer(n_elig_1hop),
      n_elig_2hop = as.integer(n_elig_2hop), n_mediators_used = as.integer(n_mediators_used),
      has_exposure = has_exposure, has_cent_lift = has_cent_lift
    ),
    valid_vocab = valid_vocab,
    wave_activity = wave_activity,
    token_wave_stats = token_wave_stats,
    entropy_summary = entropy_summary,
    M_elig_wave = M_elig_wave,
    exposure_wave_stats = exposure_wave_stats,
    centrality_stats = centrality_stats,
    centrality_wave_stats = centrality_wave_stats
  )

  class(base_obj) <- "stigmergy_base"
  base_obj
}

#' Print Method for `stigmergy_base` Objects
#'
#' @param x An object of class `"stigmergy_base"`.
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#' @export
print.stigmergy_base <- function(x, ...) {
  m <- x$meta
  cat("<stigmergy_base>\n")
  cat(sprintf(
    "  Periods: %d (%s) | Mode: %s (%s)\n",
    m$T_waves,
    paste(m$period_labels, collapse = ", "),
    m$edge_mode,
    if (isTRUE(m$unweighted)) "unweighted" else "weighted"
  ))
  cat(sprintf(
    "  Posts: %d | Edges: %d | Authors: %d | Overlap: %d (%.1f%%) | Vocab: %d\n",
    m$n_posts, m$n_rts, m$n_text_authors, m$n_overlap_users, m$overlap_pct_text, m$K_vocab
  ))
  cat(sprintf(
    "  Eligible user-waves: %d | Persistent DB: %s\n",
    m$n_eligible_uw,
    if (is.null(x$db_path)) "none" else x$db_path
  ))
  invisible(x)
}
