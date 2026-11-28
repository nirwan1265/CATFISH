#!/usr/bin/env Rscript
## =============================================================================
## 01_null_calibration.R -- type I error and genomic-control lambda under the
## global null, across LD strength and pathway size, for every calibration.
##
##   analytic    : component p-values combined directly (assumes independence)
##   mvn         : per-pathway MVN calibration (CATFISH's current default)
##   bonferroni  : analytic, threshold alpha/NP
##   wy          : genome-wide max-statistic (this paper)
##
##   Rscript 01_null_calibration.R [NREP] [B] [NP]
## =============================================================================
source("00_lib.R")
args  <- commandArgs(trailingOnly = TRUE)
NREP  <- if (length(args) >= 1) as.integer(args[[1]]) else 500L   # null datasets
B     <- if (length(args) >= 2) as.integer(args[[2]]) else 1000L  # calibration draws
NP    <- if (length(args) >= 3) as.integer(args[[3]]) else 200L   # pathways per dataset
## B_BONF (environment, default 0 = off). Size of an extra per-size null bank
## used only for a Bonferroni correction of the MVN-CALIBRATED p-values, the
## baseline that separates within-pathway calibration from the family-wise step.
## The bank of B draws floors calibrated p at 1/(B+1), above alpha/NP, so
## Bonferroni on it could never reject. The extra bank uses its own seed and the
## RNG state is restored afterwards, so every other number is unchanged.
## Under the global null Holm rejects something only if Bonferroni does, so its
## family-wise error is the same column.
##   B_BONF=100000 Rscript 01_null_calibration.R 500 1000 200
B_BONF <- as.integer(Sys.getenv("B_BONF", "0"))
set.seed(20260706)

RHO  <- c(independent = 0.0, moderate = 0.3, strong = 0.6)
SIZE <- c(5L, 20L, 50L)
ALPHA <- c(0.05, 0.01)
OUT <- "../results"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("null calibration: %d datasets x %d pathways, B=%d\n", NREP, NP, B))
res <- list()

for (rn in names(RHO)) {
  for (m in SIZE) {
    U <- safe_chol(R_exch(m, RHO[[rn]]))
    ## shared per-size null bank for MVN calibration
    bank <- components_from_zmat(draw_zmat(U, B))[, "Omnibus"]
    big <- NULL
    if (B_BONF > 0L) {
      rs <- .Random.seed
      set.seed(20260706L + 1000L * match(rn, names(RHO)) + m)
      chunks <- split(seq_len(B_BONF), ceiling(seq_len(B_BONF) / 200L))   # small blocks: cost grows faster than linearly with block size
      big <- unlist(lapply(chunks, function(ix)
        components_from_zmat(draw_zmat(U, length(ix)))[, "Omnibus"]), use.names = FALSE)
      big <- sort(big[is.finite(big)])
      assign(".Random.seed", rs, envir = .GlobalEnv)
    }

    p_analytic <- numeric(NREP * NP)
    p_mvn      <- numeric(NREP * NP)
    minp_wy    <- numeric(NREP)
    k <- 0L
    for (r in seq_len(NREP)) {
      st <- components_from_zmat(draw_zmat(U, NP))[, "Omnibus"]
      idx <- (k + 1L):(k + NP); k <- k + NP
      p_analytic[idx] <- exp(st)
      p_mvn[idx] <- vapply(st, function(s) mvn_calibrate(s, bank), numeric(1))
      minp_wy[r] <- min(st)               # max-statistic across the family
    }
    ## WY: the threshold is fitted on one half of the datasets and the
    ## family-wise rate measured on the OTHER half. Fitting and evaluating on
    ## the same sample returns alpha by construction and measures nothing.
    half    <- seq_len(floor(NREP / 2L))
    cal_min <- minp_wy[half]
    ev_min  <- minp_wy[-half]
    ## Empirical Westfall-Young adjusted p-value, not a quantile threshold.
    ## A quantile plus an inclusive comparison fails when the 5% point sits on
    ## an atom: every draw tied at that value is then rejected. Counting
    ## null minima at least as extreme as the observed one handles ties
    ## conservatively and is the standard WY construction.
    wy_p_eval <- vapply(ev_min, function(s)
                        (1 + sum(cal_min <= s)) / (length(cal_min) + 1), numeric(1))
    wy_thresh <- stats::quantile(cal_min, ALPHA, names = FALSE)   # reported only
    ## Saturation diagnostic. The ACAT omnibus of C components, one of which is
    ## at the floor, lands near C * floor -- not at the floor itself, which is
    ## what the previous version tested and why it always read zero.
    nC <- length(STAT_NAMES) - 1L
    floor_frac <- mean(abs(minp_wy - log(nC * MIN_P_DEFAULT)) < 1e-6)
    ## distinct values in the family minimum: 1 means no resolution at all
    n_distinct <- length(unique(round(minp_wy, 10)))

    for (ai in seq_along(ALPHA)) {
      a <- ALPHA[ai]
      row <- data.frame(
        rho = RHO[[rn]], ld = rn, m = m, alpha = a,
        t1_analytic   = type1(p_analytic, a),
        t1_mvn        = type1(p_mvn, a),
        t1_bonferroni = type1(p_analytic, a / NP) * NP,  # expected false rejections per family
        t1_bonf_fwer  = mean(exp(minp_wy) < a / NP),     # Bonferroni family-wise error rate
        np            = NP,
        t1_wy         = mean(wy_p_eval <= a),
        wy_tie_frac   = mean(ev_min == stats::quantile(cal_min, a, names = FALSE)),
        wy_floor_frac = floor_frac,
        wy_n_distinct = n_distinct,
        lambda_analytic = lambda_gc(p_analytic),
        lambda_mvn      = lambda_gc(p_mvn),
        stringsAsFactors = FALSE)
      if (!is.null(big)) {
        ## smallest calibrated p in each family, against the big bank; Bonferroni
        ## (and Holm) make a false call iff it is <= alpha/NP
        p_min_cal <- (1 + findInterval(minp_wy, big)) / (length(big) + 1)
        row$t1_calbonf_fwer <- mean(p_min_cal <= a / NP)
        row$b_bonf <- length(big)
      }
      res[[length(res) + 1L]] <- row
    }
    cat(sprintf("  LD=%-11s m=%-3d  analytic t1(.05)=%.4f  mvn=%.4f  lambda_an=%.2f\n",
                rn, m, type1(p_analytic, 0.05), type1(p_mvn, 0.05), lambda_gc(p_analytic)))
  }
}
out <- do.call(rbind, res)
write.csv(out, file.path(OUT, "01_null_calibration.csv"), row.names = FALSE)
cat("\nwrote results/01_null_calibration.csv\n")
print(out[out$alpha == 0.05, c("ld","m","t1_analytic","t1_mvn","t1_wy","lambda_analytic","lambda_mvn")])
