# All statistics, tables and figures for the paper. Each section skips itself if its inputs
# are not there yet, so this can be re-run as jobs finish.
#   Rscript ~/pgi_placebo/10_analysis.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
WORK <- Sys.getenv("WORK"); setwd(WORK); dir.create("results", showWarnings = FALSE)
out <- file("results/summary.txt", "w")
say <- function(...) { s <- sprintf(...); cat(s, "\n"); writeLines(s, out) }
have <- function(...) all(file.exists(c(...)))
theme_set(theme_bw(base_size = 11))
SP_COL <- c(AFR = "#E69F00", AMR = "#CC79A7", EAS = "#009E73", EUR = "#0072B2", SAS = "#D55E00")

pop <- fread("meta/pop_table.tsv", header = FALSE, col.names = c("IID", "POP", "SUPERPOP", "SEX"))
pop_order <- pop[, .N, by = .(SUPERPOP, POP)][order(SUPERPOP, POP), POP]
pop[, POP := factor(POP, levels = pop_order)]
say("Samples: %d unrelated in %d populations", nrow(pop), uniqueN(pop$POP))

## ---------------- QC ----------------
if (have("qc/variant_counts_by_chr.tsv")) {
  vc <- fread("qc/variant_counts_by_chr.tsv", header = FALSE, col.names = c("chr", "after_maf_geno", "hwe_fail", "final"))
  fwrite(vc, "results/table_variant_counts.tsv", sep = "\t")
  say("QC: %s SNPs after MAF/missingness, %s removed by within-population HWE, %s final",
      format(sum(vc$after_maf_geno), big.mark = ","), format(sum(vc$hwe_fail), big.mark = ","),
      format(sum(vc$final), big.mark = ","))
}
if (have("qc/prune.prune.in")) say("LD-pruned SNPs: %s", format(length(readLines("qc/prune.prune.in")), big.mark = ","))
if (have("qc/king.kin0")) {
  k <- fread("qc/king.kin0"); say("KING pairs with kinship >= 0.0884: %d", nrow(k))
  if (nrow(k)) fwrite(k, "results/table_king_pairs.tsv", sep = "\t")
}
if (have("qc/chrX_het.tsv")) {
  x <- fread("qc/chrX_het.tsv", header = FALSE, col.names = c("IID", "nRefHom", "nAltHom", "nHet", "nHapRef", "nHapAlt"))
  x[, het_rate := nHet / (nRefHom + nAltHom + nHet + nHapRef + nHapAlt)]
  x <- merge(x, pop[, .(IID, SEX)], by = "IID")
  x[, sex := fifelse(SEX == 1, "male", "female")]
  thr <- 0.5 * max(x[sex == "male", quantile(het_rate, 0.99)], 1e-4) + 0.5 * x[sex == "female", quantile(het_rate, 0.01)]
  x[, flag := (sex == "male" & het_rate > thr) | (sex == "female" & het_rate < thr)]
  say("Sex check (chrX non-PAR het rate): male median %.4f, female median %.4f, %d discordant",
      x[sex == "male", median(het_rate)], x[sex == "female", median(het_rate)], sum(x$flag))
  fwrite(x, "results/table_sexcheck.tsv", sep = "\t")
}

## ---------------- Variant-calling validation ----------------
if (have("gatk/concordance_stats.txt")) {
  L <- grep("^GCsS", readLines("gatk/concordance_stats.txt"), value = TRUE)
  g <- fread(text = paste(L, collapse = "\n"), header = FALSE)
  g <- g[, .(sample = V3, nr_discordance = V4, RR_match = V5, RA_match = V6, AA_match = V7,
             RR_mismatch = V8, RA_mismatch = V9, AA_mismatch = V10)]
  g[, concordance := (RR_match + RA_match + AA_match) /
                     (RR_match + RA_match + AA_match + RR_mismatch + RA_mismatch + AA_mismatch)]
  g[, nonref_concordance := 1 - nr_discordance / 100]
  g <- merge(g, pop[, .(sample = IID, POP, SUPERPOP)], by = "sample")
  fwrite(g, "results/table1_concordance.tsv", sep = "\t")
  say("chr22 re-calling: %d samples, genotype concordance median %.4f (range %.4f-%.4f); non-ref concordance median %.4f",
      nrow(g), median(g$concordance), min(g$concordance), max(g$concordance), median(g$nonref_concordance))
  if (have("gatk/site_overlap.txt")) say("  %s", paste(readLines("gatk/site_overlap.txt"), collapse = "; "))
}

## ---------------- Population structure ----------------
if (have("struct/pca.eigenvec")) {
  pc <- fread("struct/pca.eigenvec"); setnames(pc, 1, "IID")
  pc <- merge(pc, pop, by = "IID")
  ev <- scan("struct/pca.eigenval", quiet = TRUE)
  p1 <- ggplot(pc, aes(PC1, PC2, colour = SUPERPOP)) + geom_point(size = 0.8, alpha = 0.7) +
    scale_colour_manual(values = SP_COL) + labs(colour = NULL)
  p2 <- ggplot(pc, aes(PC3, PC4, colour = SUPERPOP)) + geom_point(size = 0.8, alpha = 0.7) +
    scale_colour_manual(values = SP_COL) + labs(colour = NULL)
  ggsave("results/fig1a_pca_pc12.png", p1, width = 5.5, height = 4.5, dpi = 300)
  ggsave("results/fig1b_pca_pc34.png", p2, width = 5.5, height = 4.5, dpi = 300)
  say("PCA eigenvalues (PC1-PC4): %s", paste(round(ev[1:4], 1), collapse = ", "))
}
if (length(Sys.glob("struct/admixture/K*.log"))) {
  cv <- rbindlist(lapply(Sys.glob("struct/admixture/K*.log"), function(f) {
    l <- grep("CV error", readLines(f), value = TRUE)
    if (!length(l)) return(NULL)
    data.table(K = as.integer(sub(".*K=([0-9]+).*", "\\1", l)), cv_error = as.numeric(sub(".*: ", "", l)))
  }))
  if (!nrow(cv)) say("ADMIXTURE still running: no CV errors yet") else {
  setorder(cv, K)
  fwrite(cv, "results/table_admixture_cv.tsv", sep = "\t")
  bestK <- cv$K[which.min(cv$cv_error)]
  say("ADMIXTURE CV error by K: %s; best K = %d", paste(sprintf("K%d=%.4f", cv$K, cv$cv_error), collapse = ", "), bestK)
  ggsave("results/figS1_admixture_cv.png", ggplot(cv, aes(K, cv_error)) + geom_line() + geom_point() +
           labs(y = "5-fold CV error"), width = 4, height = 3, dpi = 300)
  for (K in unique(c(bestK, 5L))) {
    qf <- sprintf("struct/admixture/admix_input.%d.Q", K)
    if (!file.exists(qf)) next
    q <- fread(qf, header = FALSE); fam <- fread("struct/admix_input.fam", header = FALSE)
    q[, IID := fam$V2]; q <- merge(q, pop, by = "IID")
    setorder(q, SUPERPOP, POP, V1); q[, x := .I]
    ql <- melt(q, id.vars = c("IID", "POP", "SUPERPOP", "SEX", "x"), variable.name = "k", value.name = "q")
    brk <- q[, .(mid = mean(x), end = max(x)), by = POP]
    pa <- ggplot(ql, aes(x, q, fill = k)) + geom_col(width = 1) +
      geom_vline(xintercept = brk$end + 0.5, linewidth = 0.2) +
      scale_x_continuous(breaks = brk$mid, labels = brk$POP, expand = c(0, 0)) +
      scale_y_continuous(expand = c(0, 0)) + labs(x = NULL, y = "Ancestry proportion", fill = NULL) +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7), legend.position = "none",
            panel.grid = element_blank())
    ggsave(sprintf("results/fig2_admixture_K%d.png", K), pa, width = 10, height = 3, dpi = 300)
  }
  }
}
if (have("struct/fst_pop.fst.summary")) {
  f <- fread("struct/fst_pop.fst.summary"); setnames(f, c("POP1", "POP2", "FST"))
  fwrite(f, "results/table_fst_pairs.tsv", sep = "\t")
  ff <- rbind(f, f[, .(POP1 = POP2, POP2 = POP1, FST)])
  ff[, `:=`(POP1 = factor(POP1, levels = pop_order), POP2 = factor(POP2, levels = pop_order))]
  ph <- ggplot(ff, aes(POP1, POP2, fill = FST)) + geom_tile() + scale_fill_viridis_c() +
    labs(x = NULL, y = NULL, fill = expression(F[ST])) + coord_fixed() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7), axis.text.y = element_text(size = 7))
  ggsave("results/figS2_fst_heatmap.png", ph, width = 7, height = 6, dpi = 300)
  say("Hudson F_ST across %d population pairs: median %.4f, max %.4f (%s-%s)", nrow(f), median(f$FST),
      max(f$FST), f[which.max(FST), POP1], f[which.max(FST), POP2])
}
if (have("struct/fst_superpop.fst.summary")) {
  fs <- fread("struct/fst_superpop.fst.summary"); setnames(fs, c("POP1", "POP2", "FST"))
  fwrite(fs, "results/table_fst_superpop.tsv", sep = "\t")
}

## ---------------- Real scores vs placebos ----------------
read_sscore <- function(f) { d <- fread(f); setnames(d, 1, "IID"); d }
if (have("scores/real.sscore", "struct/pca.eigenvec", "struct/pca_eur.eigenvec")) {
  real <- read_sscore("scores/real.sscore")
  pc <- fread("struct/pca.eigenvec"); setnames(pc, 1, "IID")
  pce <- fread("struct/pca_eur.eigenvec"); setnames(pce, 1, "IID")
  ids <- pop$IID
  stopifnot(all(ids %in% real$IID))
  g <- pop$POP; sp <- pop$SUPERPOP
  PCm <- as.matrix(pc[match(ids, IID), paste0("PC", 1:4)])
  eur <- which(sp == "EUR")
  PCe <- as.matrix(pce[match(ids[eur], IID), c("PC1", "PC2")])
  gm_pc <- rowsum(PCm, g) / as.vector(table(g))      # population means of PC1-PC4 (rows in level order)

  # statistics for a matrix of scores (columns = scores)
  stats_for <- function(S) {
    S <- scale(S)                                   # z-score each score across all 2,504
    n_g <- as.vector(table(g)); gm <- rowsum(S, g) / n_g
    between <- colSums(gm^2 * n_g) / colSums(S^2)   # ANOVA between-population share of variance
    r2_pc <- apply(gm, 2, function(y) summary(lm(y ~ gm_pc[rownames(gm), ]))$r.squared)
    ce <- cor(S[eur, , drop = FALSE], PCe)
    data.table(between_share = between, r2_popmean_on_PC1to4 = r2_pc,
               abs_cor_eur_PC1 = abs(ce[, 1]), abs_cor_eur_PC2 = abs(ce[, 2]))
  }

  res <- list(); popmeans <- list(); placebo_stats <- list()
  for (tr in c("edu", "height")) {
    xr <- as.matrix(real[match(ids, IID), get(paste0(toupper(tr), "_SUM"))])
    fs <- sort(Sys.glob(sprintf("scores/%s_placebo_b*.sscore", tr)))
    if (!length(fs)) next
    P <- do.call(cbind, lapply(fs, function(f) {
      d <- read_sscore(f); cols <- grep("^P[0-9]+_SUM$", names(d), value = TRUE)
      as.matrix(d[match(ids, IID), ..cols])
    }))
    sr <- stats_for(xr); spl <- stats_for(P)
    placebo_stats[[tr]] <- cbind(trait = tr, spl)
    for (st in names(sr)) {
      res[[length(res) + 1]] <- data.table(trait = tr, statistic = st, real = sr[[st]],
        placebo_median = median(spl[[st]]), placebo_q025 = quantile(spl[[st]], 0.025),
        placebo_q975 = quantile(spl[[st]], 0.975),
        empirical_p = (1 + sum(spl[[st]] >= sr[[st]])) / (ncol(P) + 1), n_placebo = ncol(P))
    }
    # population means (z units) for figure 3
    zr <- scale(xr)[, 1]; zp <- scale(P)
    pm_real <- tapply(zr, g, mean); pm_p <- rowsum(zp, g) / as.vector(table(g))
    popmeans[[tr]] <- data.table(trait = tr, POP = names(pm_real), real = as.numeric(pm_real),
      lo = apply(pm_p[names(pm_real), ], 1, quantile, 0.025), hi = apply(pm_p[names(pm_real), ], 1, quantile, 0.975))
  }
  res <- rbindlist(res); fwrite(res, "results/table2_placebo_tests.tsv", sep = "\t")
  ps <- rbindlist(placebo_stats); fwrite(ps, "results/placebo_statistics_all.tsv", sep = "\t")
  for (i in seq_len(nrow(res))) say("%-7s %-24s real=%.4f placebo median=%.4f [%.4f, %.4f] p=%.3f",
    res$trait[i], res$statistic[i], res$real[i], res$placebo_median[i], res$placebo_q025[i], res$placebo_q975[i], res$empirical_p[i])

  pm <- rbindlist(popmeans)
  pm <- merge(pm, unique(pop[, .(POP = as.character(POP), SUPERPOP)]), by = "POP")
  pm[, POP := factor(POP, levels = pop_order)]
  pm[, trait := factor(trait, levels = c("edu", "height"), labels = c("Educational attainment (PGS002538)", "Height (PGS002551)"))]
  p3 <- ggplot(pm, aes(POP, real, colour = SUPERPOP)) +
    geom_linerange(aes(ymin = lo, ymax = hi), colour = "grey60", linewidth = 2.5) +
    geom_point(size = 2) + geom_hline(yintercept = 0, linewidth = 0.3) +
    facet_wrap(~trait, ncol = 1) + scale_colour_manual(values = SP_COL) +
    labs(x = NULL, y = "Population mean score (SD units)", colour = NULL,
         caption = "Grey bars: central 95% of population means across 500 placebo scores") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
  ggsave("results/fig3_population_means.png", p3, width = 8, height = 6.5, dpi = 300)

  ps_l <- melt(ps, id.vars = "trait", variable.name = "statistic")
  rr <- res[, .(trait, statistic, real)]
  p4 <- ggplot(ps_l, aes(value)) + geom_histogram(bins = 40, fill = "grey70") +
    geom_vline(data = rr, aes(xintercept = real), colour = "red") +
    facet_grid(trait ~ statistic, scales = "free") + labs(x = "Statistic", y = "Placebo scores")
  ggsave("results/fig4_placebo_distributions.png", p4, width = 11, height = 5, dpi = 300)
}

## ---------------- Score matching ----------------
if (have("results/score_matching.tsv")) {
  sm <- fread("results/score_matching.tsv")
  for (i in seq_len(nrow(sm))) say("%s: %d of %d weights matched (%.1f%%); dropped %d indels, %d strand-ambiguous, %d sex-chr, %d not in call set; placebo window +/-%g kb",
    sm$trait[i], sm$matched[i], sm$in_file[i], 100 * sm$match_rate[i], sm$indel_or_nonACGT[i],
    sm$strand_ambiguous[i], sm$sex_chr_or_mt[i], sm$not_in_callset[i], sm$placebo_window_kb[i])
}
close(out)
cat("\nWrote results/ (summary.txt, tables, figures)\n")
