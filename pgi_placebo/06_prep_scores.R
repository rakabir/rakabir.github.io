# Match PGS Catalog weights to the QC'd call set and build 500 placebo scores per trait.
# Writes PLINK 2 --score files plus a job list read by 07_score.slurm.
#
# Placebo design (from the proposal):
#   same number of variants as the matched real score; drawn from outside the real score's
#   regions (+/- 500 kb, shrunk only if a frequency bin runs out of candidates, and reported);
#   matched on EUR allele frequency in 20 bins; real weights shuffled and given random signs.
suppressPackageStartupMessages(library(data.table))
WORK <- Sys.getenv("WORK"); setwd(WORK)
N_PLACEBO <- as.integer(Sys.getenv("N_PLACEBO", "500"))
BATCH <- as.integer(Sys.getenv("PLACEBO_BATCH", "50"))
set.seed(as.integer(Sys.getenv("SEED", "526")))
traits <- c(edu = Sys.getenv("PGS_EDU"), height = Sys.getenv("PGS_HEIGHT"))
dir.create("scores", showWarnings = FALSE)

comp <- c(A = "T", C = "G", G = "C", T = "A")

message("reading call set")
pvar <- fread("qc/all.pvar", skip = "#CHROM", select = 1:5,
              col.names = c("chr", "pos", "id", "ref", "alt"),
              colClasses = list(character = c(1, 3, 4, 5)))
pvar[, chr := as.integer(sub("^chr", "", chr))]
frq <- fread("qc/eur.afreq", select = c("ID", "ALT_FREQS"), col.names = c("id", "eur_alt"))
pvar <- merge(pvar, frq, by = "id", sort = FALSE)
pvar[, ambig := paste0(ref, alt) %in% c("AT", "TA", "CG", "GC")]
pvar[, key := paste(chr, pos, sep = ":")]
bin_of <- function(f) pmin(floor(f * 20), 19L) + 1L
message(nrow(pvar), " SNPs in call set")

summ <- list(); jobs <- list()
real_long <- list()

for (tr in names(traits)) {
  id <- traits[[tr]]
  s <- fread(cmd = sprintf("gzip -dc meta/%s_hmPOS_GRCh38.txt.gz | grep -v '^#'", id),
             colClasses = list(character = c("effect_allele", "other_allele", "hm_chr", "hm_inferOtherAllele")))
  n0 <- nrow(s)
  s[, oa := fifelse(!is.na(other_allele) & other_allele != "", other_allele, hm_inferOtherAllele)]
  s[, hm_chr := as.character(hm_chr)]
  c_unmapped <- s[is.na(hm_chr) | hm_chr == "" | is.na(hm_pos), .N]
  c_x <- s[hm_chr %in% c("X", "Y", "XY", "MT"), .N]
  c_alt <- s[!is.na(hm_chr) & hm_chr != "" & !(hm_chr %in% c(as.character(1:22), "X", "Y", "XY", "MT")), .N]
  s <- s[hm_chr %in% as.character(1:22) & !is.na(hm_pos)]
  s[, snp := nchar(effect_allele) == 1 & nchar(oa) == 1 &
             effect_allele %in% names(comp) & oa %in% names(comp)]
  c_nonsnp <- s[snp == FALSE, .N]; s <- s[snp == TRUE]
  s[, ambig := paste0(effect_allele, oa) %in% c("AT", "TA", "CG", "GC")]
  c_ambig <- s[ambig == TRUE, .N]; s <- s[ambig == FALSE]
  s[, key := paste(as.integer(hm_chr), hm_pos, sep = ":")]

  m <- merge(s[, .(key, ea = effect_allele, oa, w = effect_weight)],
             pvar[, .(key, id, ref, alt, eur_alt, chr, pos)], by = "key")
  m[, ea_use := fcase(
    ea == alt & oa == ref, alt,
    ea == ref & oa == alt, ref,
    comp[ea] == alt & comp[oa] == ref, alt,      # strand flip
    comp[ea] == ref & comp[oa] == alt, ref,
    default = NA_character_)]
  c_allele_mismatch <- m[is.na(ea_use), .N]
  m <- m[!is.na(ea_use)]
  m <- m[!duplicated(id)]
  m[, eur_eff := fifelse(ea_use == alt, eur_alt, 1 - eur_alt)]
  m[, bin := bin_of(eur_eff)]
  n_match <- nrow(m)
  message(sprintf("%s (%s): %d in file, %d matched (%.1f%%)", tr, id, n0, n_match, 100 * n_match / n0))

  # Express every weight on the ALT allele (flip sign when the effect allele is REF). This only
  # shifts each person's score by a constant, so variance shares and correlations are unchanged,
  # and it lets both real scores share one file even if they overlap with opposite alleles.
  real_long[[tr]] <- m[, .(id, a1 = alt, score = toupper(tr), w = fifelse(ea_use == alt, w, -w))]
  fwrite(m[, .(id, chr, pos, ea = ea_use, w, eur_eff, bin)], sprintf("scores/%s_real_matched.tsv", tr), sep = "\t")

  # candidate pool: non-ambiguous SNPs outside +/- W of every real score variant (same chromosome)
  need <- m[, .N, by = bin]
  pool_for <- function(W) {
    keep <- rep(TRUE, nrow(pvar))
    for (ch in unique(m$chr)) {
      rp <- sort(m[chr == ch, pos]); idx <- which(pvar$chr == ch)
      p <- pvar$pos[idx]
      j <- findInterval(p, rp)                       # nearest real variant on the left
      dl <- ifelse(j > 0, p - rp[pmax(j, 1)], Inf)
      dr <- ifelse(j < length(rp), rp[pmin(j + 1, length(rp))] - p, Inf)
      keep[idx] <- pmin(dl, dr) > W
    }
    pvar[keep & !ambig, .(id, alt, bin = bin_of(eur_alt))]
  }
  for (W in c(5e5, 2.5e5, 1e5, 5e4, 2.5e4)) {
    pool <- pool_for(W)
    have <- pool[, .(have = .N), by = bin]
    chk <- merge(need, have, by = "bin", all.x = TRUE)[is.na(have), have := 0L]
    if (all(chk$have >= 3 * chk$N)) break
  }
  if (!all(chk$have >= chk$N)) stop("not enough candidate variants in some frequency bin for ", tr)
  message(sprintf("  placebo window +/- %d kb; pool %d SNPs; min pool/need ratio %.1f",
                  W / 1000, nrow(pool), min(chk$have / chk$N)))
  fwrite(chk, sprintf("scores/%s_bins.tsv", tr), sep = "\t")

  # draw placebos
  pool_by_bin <- split(pool$id, pool$bin)
  alt_of <- setNames(pool$alt, pool$id)
  bins <- m$bin; wts <- m$w
  nb <- ceiling(N_PLACEBO / BATCH)
  for (b in seq_len(nb)) {
    ps <- ((b - 1) * BATCH + 1):min(b * BATCH, N_PLACEBO)
    long <- rbindlist(lapply(ps, function(p) {
      ids <- unlist(lapply(split(seq_along(bins), bins), function(ix)
        sample(pool_by_bin[[as.character(bins[ix[1]])]], length(ix))), use.names = FALSE)
      ord <- unlist(split(seq_along(bins), bins), use.names = FALSE)   # same order as ids
      data.table(id = ids, w = sample(wts)[seq_along(ord)] * sample(c(-1, 1), length(ord), TRUE),
                 score = sprintf("P%03d", p))
    }))
    wide <- dcast(long, id ~ score, value.var = "w", fill = 0)
    wide[, a1 := alt_of[id]]
    setcolorder(wide, c("id", "a1"))
    f <- sprintf("scores/%s_placebo_b%02d.tsv", tr, b)
    fwrite(wide, f, sep = "\t")
    jobs[[length(jobs) + 1]] <- data.table(name = sprintf("%s_placebo_b%02d", tr, b), file = f, ncol = ncol(wide))
  }

  summ[[tr]] <- data.table(trait = tr, pgs_id = id, in_file = n0, unmapped = c_unmapped,
    sex_chr_or_mt = c_x, alt_contig = c_alt, indel_or_nonACGT = c_nonsnp, strand_ambiguous = c_ambig,
    not_in_callset = n0 - c_unmapped - c_x - c_alt - c_nonsnp - c_ambig - n_match - c_allele_mismatch,
    allele_mismatch = c_allele_mismatch, matched = n_match, match_rate = round(n_match / n0, 4),
    placebo_window_kb = W / 1000, pool_size = nrow(pool))
}

# real scores in one file (zero weight where a variant is not in that score)
rl <- rbindlist(real_long)
rw <- dcast(rl, id + a1 ~ score, value.var = "w", fill = 0)
fwrite(rw, "scores/real.tsv", sep = "\t")
jobs <- rbindlist(c(list(data.table(name = "real", file = "scores/real.tsv", ncol = ncol(rw))), jobs))
fwrite(jobs, "scores/jobs.tsv", sep = "\t")
fwrite(rbindlist(summ), "results/score_matching.tsv", sep = "\t")
print(rbindlist(summ))
message(nrow(jobs), " scoring jobs written to scores/jobs.tsv")
