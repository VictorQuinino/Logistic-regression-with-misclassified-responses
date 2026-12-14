## =============================================================================
## Section 5 (Application to lens inspection data): Table 5, and Section S5
## and Table S8 of the Supplementary Material, with the numbers quoted in
## Section 5. The data are those of Table 4 of the paper.
## Running time: about 2 minutes (parametric bootstrap of the goodness of fit).
## Output: results/lens_results.txt
## =============================================================================
## ---- Start: use the folder of this program, which must also contain
##      functions.R and fla_fit.R. Works with Rscript and with "Source" in
##      RStudio; otherwise set the working directory to this folder. ---------
here <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else
    tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(f) && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) f <- rstudioapi::getSourceEditorContext()$path
  if (is.null(f) || !nzchar(f)) getwd() else dirname(normalizePath(f))
})
if (!file.exists(file.path(here, "functions.R")))
  stop("functions.R not found. Keep all programs in the same folder and set it ",
       "as the working directory (RStudio: Session > Set Working Directory > ",
       "To Source File Location).")
setwd(here)
source("functions.R")

dir.create("results", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)
eps <- function(f) {                       # EPS copy of a PDF figure (Poppler)
  st <- suppressWarnings(tryCatch(system2("pdftops", c("-eps", file.path("figures",
          paste0(f, ".pdf")), file.path("figures", paste0(f, ".eps")))),
          error = function(e) 1))
  if (st != 0) message("pdftops not found: EPS copy of ", f, " not created")
}
## ----------------------------------------------------------------------------
## Number of lenses with s = 0..5 'perfect' classifications, by (L, R)
counts <- rbind("L0R0" = c(13, 11, 5,  3, 20, 48),
                "L0R1" = c( 8,  9, 4,  9, 27, 43),
                "L1R0" = c( 5,  2, 2,  5, 31, 55),
                "L1R1" = c( 1,  1, 2, 11, 34, 51))
m   <- 5
grp <- data.frame(L = c(0, 0, 1, 1), R = c(0, 1, 0, 1), row.names = rownames(counts))
lens <- do.call(rbind, lapply(rownames(counts), function(g)
  data.frame(L = grp[g, "L"], R = grp[g, "R"], S = rep(0:m, counts[g, ]))))
X <- model.matrix(~ L + R, lens); S <- lens$S

## ---- SM: the analyst needs only these two lines ------------------------------
lens$Y <- as.integer(lens$S >= 3)                       # majority of 5
fit    <- glm(Y ~ L + R, family = binomial, data = lens)
print(summary(fit))
sm <- sm_fit(X, S, m)                                   # adds sandwich SEs

## ---- SM restricted to the units with unanimous classifications (Section 4.5) --
lens$U <- as.integer(lens$S %in% c(0, m))
fitU   <- glm(Y ~ L + R, family = binomial, data = lens, subset = U == 1)
un     <- unan_fit(X, S, m)

## ---- moment estimators of e1, e2 and probabilities that the majority errs ----
## fixed design: within-group covariance of the factorial moments (Section S1)
me   <- moment_e(S, m, group = interaction(lens$L, lens$R))
me_overall <- moment_e(S, m)
ahat <- a_probs(m, me$e[1], me$e[2])

## ---- FLA ----------------------------------------------------------------------
fl <- fla_fit(X, S, m)
pub <- c(0.853, 1.584, 0.531, fl$coef[4:5])             # Valadares et al. (2021)

## ---- Table 5: estimates (standard errors), odds ratios, 95% Wald intervals
##      and p-values; SM, SM fitted to the unanimous units and FLA ------------
f3 <- function(est, se) sprintf("%.3f (%.3f)", est, se)
trow <- function(par, method, b, se, k) {
  slope <- k > 1
  data.frame(parameter = par, method = method, estimate = f3(b[k], se[k]),
             OR = if (slope) sprintf("%.2f", exp(b[k])) else "",
             CI = if (slope) sprintf("(%.2f; %.2f)", exp(b[k] - 1.96 * se[k]),
                                     exp(b[k] + 1.96 * se[k])) else "",
             p  = if (slope) sprintf("%.3f", 2 * pnorm(-abs(b[k] / se[k]))) else "")
}
pars <- c("beta0 (intercept)", "beta1 (Laboratory)", "beta2 (Region)")
tab5 <- rbind(
  trow(pars[1], "SM", sm$coef, sm$se_usual, 1),
  trow(pars[1], "FLA", fl$coef, fl$se, 1),
  do.call(rbind, lapply(2:3, function(k) rbind(
    trow(pars[k], "SM", sm$coef, sm$se_usual, k),
    trow(pars[k], "SM (unan.)", un$coef, un$se_usual, k),
    trow(pars[k], "FLA", fl$coef, fl$se, k)))),
  data.frame(parameter = rep(c("e1", "e2"), each = 2), method = rep(c("SM (moments)", "FLA"), 2),
             estimate = c(f3(me$e[1], me$se[1]), f3(fl$coef[4], fl$se[4]),
                          f3(me$e[2], me$se[2]), f3(fl$coef[5], fl$se[5])),
             OR = "", CI = "", p = ""))
se_sand <- sprintf("Sandwich standard errors of the SM (caption of Table 5): %s",
                   paste(sprintf("%.3f", sm$se_sandwich), collapse = ", "))
## the SM estimates coincide with those of glm() on the majority response
stopifnot(all.equal(unname(coef(fit)), unname(sm$coef)),
          all.equal(unname(coef(fitU)), unname(un$coef)))

## ---- Table S8: P(perfect lens) with 95% CI (logit scale) ----------------------
Xg <- cbind(1, grp$L, grp$R)
ci <- function(b, V) {
  eta <- drop(Xg %*% b); se <- sqrt(rowSums((Xg %*% V) * Xg))
  sprintf("%.3f (%.3f; %.3f)", expit(eta), expit(eta - 1.96 * se), expit(eta + 1.96 * se))
}
tabS8 <- data.frame(group = rownames(grp), SM = ci(sm$coef, sm$vcov_usual),
                    FLA = ci(fl$coef[1:3], fl$vcov[1:3, 1:3]))

## ---- goodness of fit of the binomial mixture: Pearson X^2, 15 df -------------
pearson <- function(theta, cnt) {
  F <- expit(drop(Xg %*% theta[1:3]))
  E <- t(sapply(1:4, function(g) sum(cnt[g, ]) *
         (F[g] * dbinom(0:m, m, 1 - theta[4]) + (1 - F[g]) * dbinom(0:m, m, theta[5]))))
  sum((cnt - E)^2 / E)
}
X2 <- pearson(fl$coef, counts)
## parametric bootstrap p-value
set.seed(20261018); B <- 1000
X2b <- replicate(B, {
  F <- expit(drop(Xg %*% fl$coef[1:3]))
  cb <- t(sapply(1:4, function(g) {
    Yt <- rbinom(sum(counts[g, ]), 1, F[g])
    Sb <- ifelse(Yt == 1, rbinom(length(Yt), m, 1 - fl$coef[4]), rbinom(length(Yt), m, fl$coef[5]))
    tabulate(Sb + 1, nbins = m + 1) }))
  Sb <- rep(rep(0:m, 4), as.vector(t(cb)))
  Xb <- Xg[rep(rep(1:4, each = m + 1), as.vector(t(cb))), , drop = FALSE]
  fb <- fla_fit(Xb, Sb, m)
  if (isTRUE(fb$ok)) pearson(fb$coef, cb) else NA })
p_boot <- mean(X2b >= X2, na.rm = TRUE)

## ---- asymptotic comparison for this design (Section S5) ----------------------
Gl <- list(X = Xg, w = rep(1 / 4, 4))
bl <- setNames(fl$coef[1:3], c("b0", "b1", "b2"))
asl <- compare_scenario(bl, m, fl$coef[4], fl$coef[5], 400, Gl, size = FALSE)

## ---- output ----------------------------------------------------------------------
sink("results/lens_results.txt")
cat("Table 5\n"); print(tab5, row.names = FALSE)
cat(se_sand, "\n")
cat("\nTable S8\n"); print(tabS8, row.names = FALSE)
cat(sprintf("\nUnanimous lenses: %d; not unanimous: %d (%.0f%%)\n", un$n_unan,
            nrow(lens) - un$n_unan, 100 * (1 - un$n_unan / nrow(lens))))
dev_int <- anova(fit, glm(Y ~ L * R, family = binomial, data = lens), test = "Chisq")
cat(sprintf("SM, deviance of the model without interaction: %.2f on %d df (p = %.2f)\n",
            dev_int$Deviance[2], dev_int$Df[2], dev_int$`Pr(>Chi)`[2]))
cat(sprintf("SE of e1, e2: within-group %.4f, %.4f; overall covariance %.4f, %.4f (Section S1)\n",
            me$se[1], me$se[2], me_overall$se[1], me_overall$se[2]))
cat(sprintf("a1hat = %.3f, a2hat = %.3f\n", ahat[1], ahat[2]))
cat(sprintf("SM/FLA estimate of the laboratory effect: %.3f\n", sm$coef[2] / fl$coef[2]))
cat(sprintf("Interval widths, SM/FLA (log OR): L %.3f, R %.3f\n",
            sm$se_usual[2] / fl$se[2], sm$se_usual[3] / fl$se[3]))
cat(sprintf("Interval widths, unanimous/SM (log OR): L %.3f, R %.3f\n",
            un$se_usual[2] / sm$se_usual[2], un$se_usual[3] / sm$se_usual[3]))
cat(sprintf("FLA log-likelihood at ML: %.2f; at published beta (Section S5): %.2f\n",
            fl$loglik, -fla_nll(pub, X, S, m)))
cat(sprintf("Pearson X2 = %.1f (15 df); parametric bootstrap p = %.2f (B = %d, %d valid)\n",
            X2, p_boot, B, sum(!is.na(X2b))))
cat("Max. difference between estimated probabilities (SM vs FLA):",
    sprintf("%.3f", max(abs(expit(drop(Xg %*% sm$coef)) - expit(drop(Xg %*% fl$coef[1:3]))))), "\n")
cat("\nAsymptotic comparison for this design (n = 400), FLA estimates as true values\n")
print(asl[, c("coef", "mse_ratio", "nstar", "cov_sandwich")], digits = 3)
sink()
cat(readLines("results/lens_results.txt"), sep = "\n")
