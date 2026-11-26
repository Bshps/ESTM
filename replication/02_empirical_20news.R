# ==============================================================================
# Section 6: Empirical Illustration on Public 20 Newsgroups (sci.* Scientific Forums)
# 100% public, reproducible benchmark corpus (Lang 1995; Rennie 20news-bydate)
# ==============================================================================
library(Matrix)
library(ESTM)

out_res <- "replication/results"
out_fig <- "replication/figures"
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

cat("=== 1. Parsing Public 20 Newsgroups (sci.*) Corpus ===\n")
# Use both train and test chronological splits of 20news-bydate for full sci.* corpus
roots <- c(
  train = file.path(Sys.getenv("NEWS20_DIR", "data/20news-bydate"), "20news-bydate-train"),
  test  = file.path(Sys.getenv("NEWS20_DIR", "data/20news-bydate"), "20news-bydate-test")
)
forums <- c("sci.crypt", "sci.electronics", "sci.med", "sci.space")

# Standard English stopword list (domain-neutral, self-contained in base R)
stopwords_en <- c(
  "a","about","above","after","again","against","all","am","an","and","any","are","as","at",
  "be","because","been","before","being","below","between","both","but","by","can","cannot",
  "could","did","do","does","doing","down","during","each","few","for","from","further","had",
  "has","have","having","he","her","here","hers","herself","him","himself","his","how","i",
  "if","in","into","is","it","its","itself","just","me","more","most","my","myself","no",
  "nor","not","now","of","off","on","once","only","or","other","ought","our","ours","ourselves",
  "out","over","own","same","she","should","so","some","such","than","that","the","their",
  "theirs","them","themselves","then","there","these","they","this","those","through","to",
  "too","under","until","up","very","was","we","were","what","when","where","which","while",
  "who","whom","why","will","with","would","you","your","yours","yourself","yourselves",
  "also","one","two","get","got","like","make","made","may","might","much","must","need",
  "new","well","way","even","still","back","see","know","think","say","said","going","want",
  "really","good","use","used","using","many","first","time","people","writes","wrote",
  "article","subject","lines","organization","from","re","edu","com","gov","org","net",
  "cant","dont","doesnt","didnt","isnt","arent","wasnt","werent","wont","wouldnt","couldnt",
  "shouldnt","ive","im","youre","theyre","thats","whats","theres","heres","let","lets","etc",
  "yes","yet","may","per","via","non","put","take","come","came","look","work","right","long",
  "little","great","last","part","thing","things","something","anything","nothing","someone",
  "anyone","everyone","much","well","actually","probably","maybe","sure","course","find",
  "give","given","since","though","although","however","therefore","whether","within","without",
  "another","around","away","call","called","case","different","enough","fact","far","feel",
  "found","going","help","keep","kind","least","less","might","must","never","next","often",
  "place","point","possible","rather","read","seem","seems","seen","several","show","since",
  "small","still","tell","thought","tried","try","trying","turn","used","want","went","whole",
  "without","year","years","day","days","high","low","large","number","problem","question",
  "answer","post","posted","posting","mail","email","news","group","list","send","sent","please",
  "thanks","thank","hello","hi","regards","sorry","true","false","real","really","quite","pretty"
)

parse_news_doc <- function(filepath, forum, split_name) {
  lns <- readLines(filepath, warn = FALSE, encoding = "latin1")
  # Strip non-ASCII bytes safely
  lns <- iconv(lns, from = "latin1", to = "ASCII", sub = " ")
  bl <- which(trimws(lns) == "")[1L]
  if (is.na(bl) || bl >= length(lns)) return(NULL)
  hdr <- lns[seq_len(bl - 1L)]
  body <- lns[(bl + 1L):length(lns)]

  # Extract metadata strictly from headers (headers are excluded from body tokens)
  fm <- hdr[grep("^From:", hdr, ignore.case = TRUE)][1L]
  sb <- hdr[grep("^Subject:", hdr, ignore.case = TRUE)][1L]
  if (is.na(fm)) fm <- ""
  if (is.na(sb)) sb <- ""

  is_reply <- as.integer(grepl("^Subject:\\s*Re:", sb, ignore.case = TRUE))
  is_academic <- as.integer(grepl("\\.(edu|gov|ac\\.[a-z]{2})\\b", fm, ignore.case = TRUE))
  em <- regmatches(fm, regexpr("[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\\.[A-Za-z]{2,}", fm))
  author_id <- if (length(em) == 1L && nzchar(em)) tolower(em) else paste0("anon_", basename(filepath))
  subj_clean <- trimws(sub("^Subject:\\s*", "", sb, ignore.case = TRUE))

  # Strip signature block (after "-- " or "--") and quoted lines starting with ">" or "|"
  sig_idx <- which(grepl("^--\\s*$", body))[1L]
  if (!is.na(sig_idx) && sig_idx > 1L) body <- body[seq_len(sig_idx - 1L)]
  # Remove attribution lines ("In article <...> ... writes:") and quoted lines
  keep_ln <- !grepl("^\\s*[>|:#]", body) & !grepl("^In article <", body, ignore.case = TRUE) &
    !grepl("writes:\\s*$", body, ignore.case = TRUE)
  body_clean <- paste(body[keep_ln], collapse = " ")

  # Tokenize alphabetic words length >= 3, lowercase, remove stopwords
  toks <- unlist(strsplit(tolower(body_clean), "[^a-z]+"))
  toks <- toks[nchar(toks) >= 3L & nchar(toks) <= 22L & !(toks %in% stopwords_en)]
  if (length(toks) < 35L) return(NULL)

  list(
    doc_id = paste(split_name, forum, basename(filepath), sep = "_"),
    forum = forum,
    split = split_name,
    period = as.integer(split_name == "test"),
    is_reply = is_reply,
    is_academic = is_academic,
    author_id = author_id,
    subject = subj_clean,
    snippet = substr(gsub("\\s+", " ", trimws(body_clean)), 1L, 350L),
    tokens = toks
  )
}

docs_list <- list()
idx <- 0L
for (sp in names(roots)) {
  for (fm in forums) {
    fs <- sort(list.files(file.path(roots[[sp]], fm), full.names = TRUE))
    for (f in fs) {
      d <- parse_news_doc(f, fm, sp)
      if (!is.null(d)) {
        idx <- idx + 1L
        docs_list[[idx]] <- d
      }
    }
  }
}

# Build vocabulary: retain terms appearing in >= 15 documents and <= 50% of documents
D_raw <- length(docs_list)
tok_list <- lapply(docs_list, `[[`, "tokens")
df_tab <- table(unlist(lapply(tok_list, unique), use.names = FALSE))
vocab <- sort(names(df_tab)[df_tab >= 15L & df_tab <= floor(0.50 * D_raw)])
v_map <- stats::setNames(seq_along(vocab), vocab)

# Build sparse dgCMatrix
i_list <- vector("list", D_raw)
j_list <- vector("list", D_raw)
x_list <- vector("list", D_raw)
keep_doc <- logical(D_raw)
for (d in seq_len(D_raw)) {
  m <- v_map[tok_list[[d]]]
  m <- m[!is.na(m)]
  if (length(m) >= 25L) {
    tb <- tabulate(m, nbins = length(vocab))
    nz <- which(tb > 0L)
    if (length(nz) >= 15L) {
      keep_doc[d] <- TRUE
      i_list[[d]] <- rep(d, length(nz))
      j_list[[d]] <- nz
      x_list[[d]] <- tb[nz]
    }
  }
}
sel <- which(keep_doc)
D <- length(sel)
# Remap row indices to 1..D
row_map <- integer(D_raw); row_map[sel] <- seq_len(D)
dtm <- Matrix::sparseMatrix(
  i = row_map[unlist(i_list[sel], use.names = FALSE)],
  j = unlist(j_list[sel], use.names = FALSE),
  x = as.numeric(unlist(x_list[sel], use.names = FALSE)),
  dims = c(D, length(vocab)),
  dimnames = list(vapply(docs_list[sel], `[[`, character(1L), "doc_id"), vocab)
)
meta <- data.frame(
  doc_id      = vapply(docs_list[sel], `[[`, character(1L), "doc_id"),
  forum       = factor(vapply(docs_list[sel], `[[`, character(1L), "forum"), levels = forums),
  split       = vapply(docs_list[sel], `[[`, character(1L), "split"),
  period      = vapply(docs_list[sel], `[[`, integer(1L), "period"),
  is_reply    = vapply(docs_list[sel], `[[`, integer(1L), "is_reply"),
  is_academic = vapply(docs_list[sel], `[[`, integer(1L), "is_academic"),
  author_id   = vapply(docs_list[sel], `[[`, character(1L), "author_id"),
  subject     = vapply(docs_list[sel], `[[`, character(1L), "subject"),
  doc_len     = as.numeric(Matrix::rowSums(dtm)),
  stringsAsFactors = FALSE
)
snippets <- vapply(docs_list[sel], `[[`, character(1L), "snippet")
rm(docs_list, tok_list, i_list, j_list, x_list); gc(FALSE)

cat(sprintf("Corpus: D = %d posts, %d unique authors, V = %d terms, total tokens = %d, median len = %.0f\n",
            nrow(dtm), length(unique(meta$author_id)), ncol(dtm), sum(meta$doc_len), median(meta$doc_len)))
print(table(Forum = meta$forum, Reply = meta$is_reply))
print(table(Forum = meta$forum, Academic = meta$is_academic))

cat("\n=== 2. Model Selection (search_k across K = 4, 6, 8, 10, 12, 16, 20) ===\n")
if (Sys.getenv("SKIP_SEARCH_K", "0") == "1") {
  cat("Skipping search_k (already saved in fig_news_searchk.pdf).\n")
  sk_news <- NULL
} else {
  t_sk <- proc.time()[3L]
  sk_news <- search_k(
    dtm, K = c(4L, 6L, 8L, 10L, 12L, 16L, 20L),
    prevalence  = ~ is_reply + is_academic + period,
    granularity = ~ is_reply + is_academic + period,
    dispersion  = ~ is_reply + is_academic + period,
    data = meta,
    heldout_n = 300L, M = 10L, max_em_its = 40L, em_tol = 1e-4,
    seed = 2026, verbose = TRUE
  )
  cat(sprintf("search_k elapsed: %.1fs\n", proc.time()[3L] - t_sk))
  print(sk_news)

  grDevices::pdf(file.path(out_fig, "fig_news_searchk.pdf"), width = 10.5, height = 6.2)
  plot(sk_news)
  grDevices::dev.off()
}

cat("\n=== 3. Main Structured ESTM (K = 8) ===\n")
f_main <- ~ is_reply + is_academic + period
fit_main <- estm(
  dtm, K = 8L,
  prevalence  = f_main,
  granularity = f_main,
  dispersion  = f_main,
  data = meta,
  granularity_mode = "latent", dispersion_mode = "latent",
  max_em_its = 70L, em_tol = 1e-5, seed = 2026, verbose = TRUE, report_every = 10L
)
print(fit_main)
tt_main <- tidy_topics(fit_main, n_words = 7L)
for (k in seq_len(fit_main$K)) {
  cat(sprintf("T%02d | prev=%.3f | H=%.2f | sd(lam)=%.3f | FREX: %s\n",
              k, tt_main$prevalence[k], tt_main$base_entropy[k], tt_main$granularity_sd[k], tt_main$top_frex[k]))
}

# Author-clustered CR1 inference across all layers (200 posterior draws)
ef_prev_qb  <- estimate_prevalence(fit_main, f_main, meta, family = "quasibinomial",
                                   vcov_type = "CR1", cluster = "author_id", nsims = 200L, seed = 2026)
ef_prev_lin <- estimate_prevalence(fit_main, f_main, meta, family = "gaussian",
                                   vcov_type = "CR1", cluster = "author_id", nsims = 200L, seed = 2026)
ef_gran_cr  <- estimate_granularity(fit_main, f_main, meta, scale = "lambda", weight = "topic_count",
                                    family = "gaussian", vcov_type = "CR1", cluster = "author_id",
                                    nsims = 200L, seed = 2026)
ef_disp_cr  <- estimate_dispersion(fit_main, f_main, meta, family = "gaussian",
                                   vcov_type = "CR1", cluster = "author_id", nsims = 200L, seed = 2026)

cat("\n--- Dispersion (Layer 2) Effects (CR1 Author-Clustered) ---\n")
summary(ef_disp_cr)

ct_rep_prev <- contrast_effects(ef_prev_qb, "is_reply", 1, 0, type = "ame")
ct_rep_gran <- contrast_effects(ef_gran_cr, "is_reply", 1, 0, type = "ame")
ct_aca_prev <- contrast_effects(ef_prev_qb, "is_academic", 1, 0, type = "ame")
ct_aca_gran <- contrast_effects(ef_gran_cr, "is_academic", 1, 0, type = "ame")

cat("\n--- REPLY vs ORIGINAL Dual Contrasts (Fractional Logit AME & CR1 Granularity) ---\n")
print(data.frame(
  Topic = ct_rep_prev$topic,
  prev_ame = round(ct_rep_prev$estimate, 3), prev_padj = signif(ct_rep_prev$p_adj, 2),
  gran_est = round(ct_rep_gran$estimate, 3), gran_padj = signif(ct_rep_gran$p_adj, 2)
), row.names = FALSE)

cat("\n--- ACADEMIC (.edu/.gov) vs NON-ACADEMIC Dual Contrasts ---\n")
print(data.frame(
  Topic = ct_aca_prev$topic,
  prev_ame = round(ct_aca_prev$estimate, 3), prev_padj = signif(ct_aca_prev$p_adj, 2),
  gran_est = round(ct_aca_gran$estimate, 3), gran_padj = signif(ct_aca_gran$p_adj, 2)
), row.names = FALSE)

td_main <- tidy_documents(fit_main, metadata = meta, add_quadrant = TRUE)
cat("\n--- 2x2 Typology by Reply Status ---\n"); print(table(Reply = td_main$is_reply, Quadrant = td_main$quadrant))
cat("\n--- 2x2 Typology by Academic Affiliation ---\n"); print(table(Academic = td_main$is_academic, Quadrant = td_main$quadrant))
cat("\n--- 2x2 Typology by Forum ---\n"); print(table(Forum = td_main$forum, Quadrant = td_main$quadrant))

cat("\n=== 4. Prior-Free Unsupervised Robustness Protocol (Zero Covariates in Model) ===\n")
fit_pf <- estm(
  dtm, K = 8L,
  prevalence = NULL, granularity = NULL, dispersion = NULL,
  granularity_mode = "latent", dispersion_mode = "latent",
  max_em_its = 60L, em_tol = 1e-4, seed = 2026, verbose = FALSE
)
cat(sprintf("Prior-free ESTM converged in %d iters (%.1fs)\n",
            fit_pf$convergence$iterations, fit_pf$convergence$elapsed_sec))

# Length invariance check on real corpus
cat(sprintf("Prior-free max |cor(lambda_k, doc_len)| = %.3f\n",
            max(abs(cor(fit_pf$granularity$mean, meta$doc_len)))))

ef_pf_within <- estimate_doc_entropy(
  fit_pf, ~ is_reply + is_academic + period + forum, meta,
  metric = "within_entropy", family = "gamma", vcov_type = "CR1", cluster = "author_id",
  nsims = 200L, seed = 2026
)
ef_pf_between <- estimate_doc_entropy(
  fit_pf, ~ is_reply + is_academic + period + forum, meta,
  metric = "between_entropy", family = "gaussian", vcov_type = "CR1", cluster = "author_id",
  nsims = 200L, seed = 2026
)
cat("\n--- Prior-Free Within-Topic Entropy (Gamma log-link CR1) ---\n"); summary(ef_pf_within)
cat("\n--- Prior-Free Between-Topic Entropy (Gaussian CR1) ---\n"); summary(ef_pf_between)

# Author-clustered / document permutation tests on prior-free model (999 permutations, 150 posterior draws)
gt_rep_gran   <- test_group_entropy(fit_pf, "is_reply", meta, metric = "mean_granularity",
                                    nsims = 150L, nperm = 999L, seed = 2026)
gt_rep_with   <- test_group_entropy(fit_pf, "is_reply", meta, metric = "mean_within_entropy",
                                    nsims = 150L, nperm = 999L, seed = 2026)
gt_rep_agenda <- test_group_entropy(fit_pf, "is_reply", meta, metric = "corpus_agenda_entropy",
                                    nsims = 150L, nperm = 999L, seed = 2026)
gt_aca_gran   <- test_group_entropy(fit_pf, "is_academic", meta, metric = "mean_granularity",
                                    cluster = "author_id", nsims = 150L, nperm = 999L, seed = 2026)
gt_aca_agenda <- test_group_entropy(fit_pf, "is_academic", meta, metric = "corpus_agenda_entropy",
                                    cluster = "author_id", nsims = 150L, nperm = 999L, seed = 2026)
print(gt_rep_gran); print(gt_rep_with); print(gt_rep_agenda); print(gt_aca_gran); print(gt_aca_agenda)

# Qualitative exemplars on focal Spaceflight topic (pure granularity contrast for academic authors)
shuttle_k <- grep("shuttle|launch|rocket", tt_main$top_frex, ignore.case = TRUE)
focal_k <- if (length(shuttle_k) > 0L) shuttle_k[1L] else which.max(tt_main$granularity_sd)
cat(sprintf("\n=== 5. Qualitative Exemplars for Focal Topic T%02d (%s) ===\n", focal_k, tt_main$top_frex[focal_k]))
ex_focal <- find_exemplars(fit_main, topic = focal_k, texts = snippets, n = 4L, min_theta = 0.35)
for (lbl in c("high_granularity", "low_granularity")) {
  cat(sprintf(" [%s]\n", toupper(lbl)))
  df_e <- ex_focal[[lbl]]
  for (r in seq_len(nrow(df_e))) {
    i <- df_e$doc_idx[r]
    cat(sprintf("  #%d [%s | reply=%d, acad=%d | len=%d] %s | theta=%.2f, lam=%+.3f, H=%.2f\n     Snippet: %s\n",
                r, as.character(meta$forum[i]), meta$is_reply[i], meta$is_academic[i], meta$doc_len[i],
                substr(meta$subject[i], 1, 55), df_e$theta[r], df_e$lambda[r], df_e$entropy[r],
                substr(snippets[i], 1, 140)))
  }
}

saveRDS(list(
  sk_news = sk_news, tt_main = tt_main, td_main = td_main,
  ef_disp_cr = ef_disp_cr,
  ct_rep_prev = ct_rep_prev, ct_rep_gran = ct_rep_gran,
  ct_aca_prev = ct_aca_prev, ct_aca_gran = ct_aca_gran,
  ef_pf_within = ef_pf_within, ef_pf_between = ef_pf_between,
  gt_rep_gran = gt_rep_gran, gt_rep_with = gt_rep_with, gt_rep_agenda = gt_rep_agenda,
  gt_aca_gran = gt_aca_gran, gt_aca_agenda = gt_aca_agenda,
  focal_k = focal_k, ex_focal = ex_focal, meta_summary = list(
    D = nrow(dtm), n_authors = length(unique(meta$author_id)),
    V = ncol(dtm), total_tokens = sum(meta$doc_len), median_len = median(meta$doc_len)
  )
), file = file.path(out_res, "news_results.rds"))

# Vector PDF Figures
grDevices::pdf(file.path(out_fig, "fig_news_dual_effects.pdf"), width = 10.5, height = 4.6)
graphics::par(mfrow = c(1L, 2L), mar = c(4.4, 4.4, 2.8, 1.2))
plot_dual_effects(ef_prev_lin, ef_gran_cr, term = "is_reply")
plot_dual_effects(ef_prev_lin, ef_gran_cr, term = "is_academic")
grDevices::dev.off()

grDevices::pdf(file.path(out_fig, "fig_news_typology.pdf"), width = 10.5, height = 4.6)
graphics::par(mfrow = c(1L, 2L), mar = c(4.4, 4.4, 2.8, 1.2))
plot(fit_main, type = "typology")
plot(fit_main, type = "topic_landscape")
grDevices::dev.off()

grDevices::pdf(file.path(out_fig, "fig_news_perm.pdf"), width = 12.2, height = 4.6)
graphics::par(mfrow = c(1L, 2L), mar = c(4.3, 4.3, 2.8, 1.4), cex.main = 0.90)
plot(gt_rep_agenda)
plot(gt_aca_agenda)
grDevices::dev.off()

grDevices::pdf(file.path(out_fig, "fig_news_word_shift.pdf"), width = 10.5, height = 3.8)
plot(fit_main, type = "word_shift", topics = focal_k, n = 8L)
grDevices::dev.off()

cat("\nALL 20 NEWSGROUPS (sci.*) EMPIRICAL ANALYSES COMPLETE!\n")
