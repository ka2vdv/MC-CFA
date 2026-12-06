## Put the data file in the project folder (working directory) -> no personal path
data <- read.csv("data2.csv", header = TRUE, sep = ";")
dataC <- data[c(seq(from = 1, to = 168, by = 3))]
new_data <- cbind(dataC, data["hand"])
new_data1 <- new_data[new_data$hand != 0, ]

## Groups: 1 = right-handed (reference), 2 = left-handed (2) + ambidextrous (3)
new_data1$hand_new <- ifelse(new_data1$hand == 3, 2, new_data1$hand)
new_data1 <- new_data1[, -57]            # drops the original hand column
REAL_N <- c(right = sum(new_data1$hand_new == 1), left = sum(new_data1$hand_new == 2))
cat("Group sizes (right / left + ambidextrous):", REAL_N, "\n")
library(semTools)
library(stats)
library(lavaan)
library(MASS)

## Establishing the theoretically grounded factors
blocks <- list(
  F1 = paste0("Q", c(1:14), "A"),
  F2 = paste0("Q", c(15:28), "A"),
  F3 = paste0("Q", c(29:42), "A"),
  F4 = paste0("Q", c(43:56), "A")
)
model <- paste(sapply
               (names(blocks),
                 function(f)
                   paste(f, "=~", paste(blocks[[f]],
                                        collapse = " + "))),
               collapse = "\n")

cat(model)

## Establishing baseline population parameters
fit1 <- cfa(model,
            data = new_data1,
            ordered = TRUE,
            group = "hand_new",
            std.lv = TRUE, 
            )

## Checking whether our CFA model produces the methodology that Wu and Estabrook established. 
abc <- measEq.syntax(model, 
                     data = new_data1, 
                     ID.cat = "Wu.Estabrook.2016", 
                     group.equal = "thresholds", 
                     group = "hand_new")
cd <- as.character(abc)
aaac1 <- cfa(abc, data = new_data1,
              ordered = TRUE,
              group = "hand_new",
              std.lv = TRUE, 
              group.equal = "thresholds")
aaac <- cfa(model, data = new_data1,
              ordered = TRUE,
              group = "hand_new",
              std.lv = TRUE, 
              group.equal = "thresholds")

## Number of parameters should be equal:
print(cbind(c(lavInspect(aaac, "npar"), 
              lavInspect(aaac1, "npar"))))


## ---- Item selection: 5 highest-loading items per factor ---------------
## Rule: within each block of 14 items (Q1-14, Q15-28, Q29-42, Q43-56),
## keep the N_TOP items with the largest absolute loading on their factor
## in the reference group (hand_new == 1, right-handed). The selected
## items are kept in questionnaire order within each factor.
## Their loadings, factor covariances and thresholds are saved as the
## population values for the simulation below (this overwrites any older
## 56-item pop_values.rds).
N_TOP   <- 5
est_all    <- lavInspect(fit1, "est")
grp_labels <- lavInspect(fit1, "group.label")
cat("Group labels in fit1:", grp_labels, "\n")
if (!is.null(est_all$lambda)) {
  est <- est_all                                # single-group fit
} else if ("1" %in% names(est_all)) {
  est <- est_all[["1"]]                         # reference group (right)
} else {
  est <- est_all[[1]]                           # first group as reference
  warning("No group labelled '1'; using first group: ", names(est_all)[1])
}
stopifnot(is.matrix(est$lambda), all(unlist(blocks) %in% rownames(est$lambda)))

keep <- unlist(lapply(names(blocks), function(f) {
  l   <- est$lambda[blocks[[f]], f]             # loadings of this block on F_f
  top <- names(sort(abs(l), decreasing = TRUE))[seq_len(N_TOP)]
  blocks[[f]][blocks[[f]] %in% top]             # keep questionnaire order
}))

lambda <- est$lambda[keep, , drop = FALSE]      # (20 x 4)
psi    <- est$psi                               # factor covariances (4 x 4)
tau    <- lapply(keep, function(it)
  unname(est$tau[grep(paste0("^", it, "\\|t"), rownames(est$tau)), 1]))
names(tau) <- keep
stopifnot(all(vapply(tau, length, 1L) == 3))    # 3 thresholds = 4 categories

cat("\nSelected items (", N_TOP, " per factor):\n", sep = "")
print(round(lambda, 3))

saveRDS(list(lambda = lambda, psi = psi, tau = tau, items = keep, n = REAL_N),
        "pop_values.rds")

## =====================================================================
## Computational Statistics -- Option B
## Monte Carlo study: testing measurement invariance across handedness
## groups with ordinal data (adapted from the course template)
##
##   Aim        : compare the chi-square difference test with the permutation
##                test of measurement invariance (semTools::permuteMeasEq),
##                treating the items as continuous versus ordinal
##   D (DGM)    : groups (right / left), 4 factors x 5 ordinal items,
##                population values taken from the real FTI fit;
##                conditions: truth (none / small / large non-invariance) x
##                group-size balance (balanced / unbalanced)
##                = 3 x 2 = 6 data conditions
##   E (target) : "are the loadings equal across groups?" (known, because we
##                simulate: yes in 'none', no in 'small' and 'large')
##   M (methods): chi-square difference test and permutation test, each
##                analysing the items as ordinal and as continuous (4 analyses)
##   P (perf.)  : rejection rate (= Type I error when truth = none, power
##                when truth = small/large), failure counts, Monte Carlo SE
##
## Structure: 0. settings  1. data generation  2. methods
##            3. one repetition  4. run all  5. performance + MCSE
## Run with source("MC_CFA.R") from the repository root.
## (If you split this file: lines 1-103 = script 1, the rest = script 2.)
## =====================================================================

## ---- 0. Settings ------------------------------------------------------
suppressMessages({ library(lavaan); library(semTools); library(MASS); library(parallel) })
NREP      <- 1000     # reps for the (cheap) chi-square tests
NREP_PERM <- 200      # reps 1..NREP_PERM also get the permutation tests
# (paired with the chi-square tests on the same data);
# MCSE at Type I error .05: .022 (100 reps), .015 (200)
NPERM     <- 200      # permutations per test (p-value resolution .01)
RUN_PERM  <- TRUE     # FALSE = skip the (very slow) permutation tests
PERM_FAST <- TRUE     # fit permutation models with se = "none",
# test = "standard": ~2x faster, same test decisions
# (checked on the "none" conditions)
N_CORES   <- max(1, min(11, parallel::detectCores() - 1))  # parallel workers
CHUNK     <- 2 * N_CORES  # reps per saved chunk (resume point), multiple of N_CORES
## Code check: set NREP <- 4, NREP_PERM <- 2, NPERM <- 10 first.
ALPHA     <- 0.05
BASE_SEED <- 2026
RESULTS_FILE <- "results_raw.rds"

## Reduced model: 4 factors x 5 items (the full 56-item model takes
## 7-15 minutes per fit on the real data, far too slow for a simulation).
## pop_values.rds holds only the 20 items selected above.
pop_lambda     <- readRDS("pop_values.rds")$lambda
N_ITEMS        <- nrow(pop_lambda)                 # 20
N_FAC          <- ncol(pop_lambda)                 # 4
factor_of_item <- max.col(abs(pop_lambda))         # main factor of each item
item_names     <- paste0("y", seq_len(N_ITEMS))
model_syntax <- paste(
  sapply(seq_len(N_FAC), function(f)
    paste0("F", f, " =~ ",
           paste(item_names[factor_of_item == f], collapse = " + "))),
  collapse = "\n")

## Group sizes. Real FTI sizes after cleaning (right / left); the
## unbalanced condition uses them (times SIZE_SCALE), the balanced condition
## splits the same total equally. SIZE_SCALE = 1 is the realistic setting;
## smaller values are for quick code checks only.
REAL_N     <- readRDS("pop_values.rds")$n     # right vs left + ambidextrous
SIZE_SCALE <- 1       # real FTI group sizes; effect sizes calibrated here
group_sizes <- list(
  unbalanced = round(REAL_N * SIZE_SCALE),
  balanced   = setNames(rep(round(sum(REAL_N) * SIZE_SCALE / 2), 2),
                        names(REAL_N)))

## Non-invariance: type, affected items and size.
## Sizes for 'small' and 'large'; 'none' needs no size.
NI_TYPE   <- "loading"          # "loading" or "threshold"
## First selected item of each factor = 4 of the 20 items
## (positions in the reduced 20-item model, not original Q-numbers)
NI_ITEMS  <- vapply(seq_len(N_FAC), function(f) which(factor_of_item == f)[1],
                    integer(1))                    # = c(1, 6, 11, 16)
NI_GROUPS <- c(2)            # left differs from the reference (right)
## small: calibrated with 100 chi-square-only reps at SIZE_SCALE = 1
## (power .15-.73); large: power 1.00 for all methods
NI_SIZE   <- list(loading   = c(small = 0.05, large = 0.20),
                  threshold = c(small = 0.07, large = 0.25))

## Design: 3 truth conditions x 2 balance conditions = 6 data conditions
design <- expand.grid(balance = c("balanced", "unbalanced"),
                      truth   = c("none", "small", "large"),
                      stringsAsFactors = FALSE)
design$cond_id <- seq_len(nrow(design))

## ---- 1. Data generation (D) -------------------------------------------
## Population values come from the real FTI fit (fit1 above): the 5
## highest-loading items per factor, saved as "pop_values.rds" by the
## item-selection block at the top of this script. Without that file,
## PLACEHOLDER values are used.
##
## The generator assumes the latent response of every item has variance 1
## (delta parameterization, lavaan's default for ordinal data), so the
## residual variance is 1 - diag(Lambda Psi Lambda').
load_pop <- function() {
  if (file.exists("pop_values.rds")) return(readRDS("pop_values.rds"))
  warning("pop_values.rds not found: using PLACEHOLDER population values")
  lambda <- matrix(0, N_ITEMS, N_FAC)
  loads  <- rep(c(.45, .55, .65, .70, .50), N_FAC)
  for (j in seq_len(N_ITEMS)) lambda[j, factor_of_item[j]] <- loads[j]
  psi <- matrix(.3, N_FAC, N_FAC); diag(psi) <- 1
  tau <- lapply(seq_len(N_ITEMS), function(j)
    c(-1.8, -0.3, 1.3) + ((j %% 3) - 1) * 0.1)
  list(lambda = lambda, psi = psi, tau = tau)
}
POP <- load_pop()

## Population parameters of ONE group in ONE condition: the reference group
## (right) always has the base values; non-invariance is added to NI_GROUPS.
group_pars <- function(pop, g, truth) {
  lambda <- pop$lambda; tau <- pop$tau
  if (truth != "none" && g %in% NI_GROUPS) {
    d <- unname(NI_SIZE[[NI_TYPE]][truth])
    for (i in NI_ITEMS) {
      if (NI_TYPE == "loading") {
        lambda[i, factor_of_item[i]] <- lambda[i, factor_of_item[i]] - d
      } else {
        tau[[i]] <- tau[[i]] + d
      }
    }
  }
  list(lambda = lambda, psi = pop$psi, tau = tau)
}

## ONE group of n people: factor scores -> latent responses -> 4 categories
gen_group <- function(n, lambda, psi, tau) {
  p    <- nrow(lambda)
  eta  <- MASS::mvrnorm(n, rep(0, ncol(lambda)), psi)
  expl <- rowSums((lambda %*% psi) * lambda)          # explained variance
  if (any(expl >= 1)) stop("explained variance >= 1: lower the loadings")
  eps   <- matrix(rnorm(n * p), n, p) %*% diag(sqrt(1 - expl), p)
  ystar <- eta %*% t(lambda) + eps
  vapply(seq_len(p), function(j) findInterval(ystar[, j], tau[[j]]) + 1L,
         integer(n))                                   # categories 1..4
}

## ONE simulated data set for ONE condition (all groups)
generate_data <- function(cond, pop = POP) {
  sizes <- group_sizes[[cond$balance]]
  parts <- lapply(seq_along(sizes), function(g) {
    gp <- group_pars(pop, g, cond$truth)
    y  <- gen_group(sizes[g], gp$lambda, gp$psi, gp$tau)
    colnames(y) <- item_names
    data.frame(y, group = factor(names(sizes)[g], levels = names(REAL_N)))
  })
  do.call(rbind, parts)
}

## Ordinal models cannot be fitted if a category is empty in some group.
has_empty_cat <- function(dat) {
  any(vapply(split(dat[, item_names], dat$group), function(g)
    any(vapply(g, function(x) length(unique(x)) < 4, logical(1))),
    logical(1)))
}

## Sanity check of the generator (run it once, before anything else):
## with a huge sample the estimated loadings and thresholds must match
## the population values. Prints the largest absolute deviations.
check_generator <- function(n = 20000, seed = 1) {
  set.seed(seed)
  gp <- group_pars(POP, 1, "none")
  y  <- gen_group(n, gp$lambda, gp$psi, gp$tau)
  colnames(y) <- item_names
  d  <- data.frame(y)
  fit <- suppressWarnings(cfa(model_syntax, data = d, ordered = item_names,
                              std.lv = TRUE))
  est <- lavInspect(fit, "est")
  tau_true <- unlist(gp$tau)
  tau_est  <- as.vector(est$tau)
  cat(sprintf("max |loading error|   : %.3f\n", max(abs(est$lambda - gp$lambda))))
  cat(sprintf("max |threshold error| : %.3f\n", max(abs(tau_est - tau_true))))
  cat("(at n = 20000 expect loadings within about 0.03 and thresholds within about 0.05)\n")
  invisible(fit)
}

## ---- 2. Methods (M) ----------------------------------------------------
## The two models that are compared (con = more constrained, uncon = less):
##   ordinal items   : uncon = equal thresholds
##                     con   = equal thresholds + equal loadings (Wu & Estabrook, 2016)
##   continuous items: uncon = configural, 
##                     con = equal loadings (metric step)
fit_models <- function(dat, ordered, fast = FALSE) {
  ord <- if (ordered) item_names else NULL
  ## do.call puts the VALUES of all arguments into the stored call; this is
  ## needed because permuteMeasEq re-evaluates that call internally and would
  ## not find local variables such as 'ord' otherwise.
  args <- list(model = model_syntax, data = dat, group = "group", ordered = ord)
  ## fast: no SEs / scaled test (the permutation test only needs the
  ## chi-square difference); never used for the chi-square LRT
  if (fast) args <- c(args, list(se = "none", test = "standard"))
  ge0 <- if (ordered) "thresholds" else NULL
  ge1 <- if (ordered) c("thresholds", "loadings") else "loadings"
  fit0 <- suppressWarnings(do.call("cfa", c(args, list(group.equal = ge0))))
  fit1 <- suppressWarnings(do.call("cfa", c(args, list(group.equal = ge1))))
  list(fit0 = fit0, fit1 = fit1)
}

## One analysis = (test, item treatment). Returns the p-value and a status.
run_analysis <- function(dat, test, ordered, seed) {
  t0 <- proc.time()["elapsed"]
  res <- tryCatch({
    if (ordered && has_empty_cat(dat)) {
      list(p = NA_real_, status = "empty_category")
    } else {
      fits <- fit_models(dat, ordered, fast = (test == "perm" && PERM_FAST))
      if (!all(vapply(fits, lavInspect, logical(1), what = "converged"))) {
        list(p = NA_real_, status = "nonconverged")
      } else if (test == "chisq") {
        lrt <- suppressMessages(suppressWarnings(lavTestLRT(fits$fit0, fits$fit1)))
        list(p = lrt[2, ncol(lrt)], status = "ok")
      } else {                                  # permutation test
        invisible(capture.output(
          pm <- suppressWarnings(
            permuteMeasEq(nPermute = NPERM, modelType = "mgcfa",
                          con = fits$fit1, uncon = fits$fit0,
                          showProgress = FALSE, iseed = seed))))
        list(p = unname(pm@AFI.pval["chisq"]), status = "ok")
      }
    }
  }, error = function(e) list(p = NA_real_,
                              status = paste("error:", conditionMessage(e))))
  c(res, secs = unname(proc.time()["elapsed"] - t0))
}

## ---- 3. One repetition --------------------------------------------------
## Generate ONE data set, apply ALL four analyses to it (paired comparison),
## and return one row per analysis. Errors are caught, not fatal.
analyses <- data.frame(
  method  = c("chisq_ordinal", "chisq_continuous",
              "perm_ordinal",  "perm_continuous"),
  test    = c("chisq", "chisq", "perm", "perm"),
  ordered = c(TRUE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE)

one_rep <- function(cond, rep) {
  seed <- BASE_SEED + 1000 * cond$cond_id + rep     # reproducible per rep
  set.seed(seed)
  dat <- generate_data(cond)
  todo <- if (RUN_PERM && rep <= NREP_PERM) analyses else
    analyses[analyses$test == "chisq", ]
  out <- lapply(seq_len(nrow(todo)), function(k) {
    a <- run_analysis(dat, todo$test[k], todo$ordered[k], seed)
    data.frame(cond_id = cond$cond_id, balance = cond$balance,
               truth = cond$truth, rep = rep, method = todo$method[k],
               p = a$p, status = a$status, secs = a$secs)
  })
  do.call(rbind, out)
}

## ---- 4. Run all conditions and repetitions -----------------------------
## Raw results (one row per rep x analysis x condition) are SAVED, so the
## performance measures can be recomputed without rerunning everything.
## Runs in parallel over repetitions and saves every chunk of CHUNK reps to
## RESULTS_DIR. Rerunning the script skips chunks that already exist, so a
## crashed run resumes where it stopped. The folder name contains the
## settings; a new folder is used automatically when you change them.
library(parallel)
RESULTS_DIR <- sprintf("results_v2_nrep%d_nperm%d_np%d_fast%d_scale%.2f",
                       NREP, NPERM, NREP_PERM, PERM_FAST, SIZE_SCALE)

if (!exists("SKIP_RUN")) {
  dir.create(RESULTS_DIR, showWarnings = FALSE)
  cl <- makeCluster(N_CORES)
  invisible(clusterEvalQ(cl, suppressMessages({
    library(lavaan); library(semTools); library(MASS) })))
  ## export settings and functions, but not the large real-data objects
  big <- c("data", "dataC", "new_data", "new_data1", "fit1", "est", "est_all", "cl")
  clusterExport(cl, setdiff(ls(globalenv()), big), envir = globalenv())
  
  chunks <- split(seq_len(NREP), ceiling(seq_len(NREP) / CHUNK))
  ## order: first the chunks WITHOUT permutation tests (cheap), then the
  ## chunks with permutation tests, chunk by chunk over ALL conditions, so a
  ## run that is stopped early has the same number of reps in every condition
  has_perm <- vapply(chunks, function(x) min(x) <= NREP_PERM, logical(1))
  order_j  <- c(which(!has_perm), which(has_perm))
  time_used <- system.time({
    for (j in order_j) for (i in seq_len(nrow(design))) {
      f <- file.path(RESULTS_DIR,
                     sprintf("cond%d_chunk%03d.rds", design$cond_id[i], j))
      if (file.exists(f)) next
      res <- parLapplyLB(cl, chunks[[j]],
                         function(r, cond) one_rep(cond, r), cond = design[i, ])
      saveRDS(do.call(rbind, res), f)
      cat(sprintf("[%s] condition %d, chunk %d/%d done\n",
                  format(Sys.time(), "%H:%M"), design$cond_id[i], j, length(chunks)))
    }
  })
  stopCluster(cl)
  
  raw <- do.call(rbind, lapply(list.files(RESULTS_DIR, "^cond\\d+_chunk\\d+\\.rds$",
                                          full.names = TRUE), readRDS))
  saveRDS(raw, RESULTS_FILE)
  cat(sprintf("Elapsed this session: %.2f hours\n", time_used["elapsed"] / 3600))
  print(aggregate(secs ~ method, data = raw, FUN = mean))
}

## ---- 5. Performance measures (P) with Monte Carlo SEs ------------------
## Rejection rate = Type I error (truth = none) or power (truth = large).
## Failed analyses (empty category, non-convergence, error) are COUNTED and
## reported, not dropped silently.
performance <- function(d) {
  ok  <- !is.na(d$p)
  k   <- sum(ok)
  rej <- if (k > 0) mean(d$p[ok] < ALPHA) else NA_real_   # NA if every rep failed
  data.frame(
    balance = d$balance[1], truth = d$truth[1], method = d$method[1],
    measure = if (d$truth[1] == "none") "type_I_error" else "power",
    n_reps = nrow(d), n_ok = k, n_failed = nrow(d) - k,
    rejection = rej,
    mcse = sqrt(rej * (1 - rej) / k),
    ## MCSE at the nominal rate: use this for Type I error (the estimated
    ## MCSE is 0 when the rate is exactly 0 or 1)
    mcse_nominal = if (d$truth[1] == "none") sqrt(ALPHA * (1 - ALPHA) / k) else NA_real_,
    mean_secs = mean(d$secs))
}

if (!exists("SKIP_RUN")) {
  perf <- do.call(rbind, lapply(split(raw, list(raw$cond_id, raw$method),
                                      drop = TRUE), performance))
  perf <- perf[order(perf$truth, perf$balance, perf$method), ]
  print(perf, digits = 3, row.names = FALSE)
  
  cat("\nFailure reasons:\n")
  print(table(raw$method, raw$status))
  
  ## ---- Session info (also written to sessionInfo.txt) -------------------
  sessionInfo()
}
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
sessionInfo()

#Box Plots with invariant loadings 
library(ggplot2)

raw <- readRDS("results_raw.rds")
NREP_BOX <- max(raw$rep[grepl("^perm_", raw$method)])        # 200
raw <- raw[raw$rep <= NREP_BOX & !is.na(raw$p), ]            # same 200 data sets for all methods

lab <- c(chisq_ordinal    = "Chi-sq.,\nordinal",
         chisq_continuous = "Chi-sq.,\ncontinuous",
         perm_ordinal     = "Perm.,\nordinal",
         perm_continuous  = "Perm.,\ncontinuous")
raw$Method  <- factor(lab[raw$method], levels = lab)
raw$truth   <- factor(raw$truth, levels = c("none", "small", "large"),
                      labels = c("Invariant loadings", "Small non-invariance", "Large non-invariance"))
raw$balance <- factor(raw$balance, levels = c("balanced", "unbalanced"),
                      labels = c("Balanced groups", "Unbalanced groups"))
raw$family  <- ifelse(grepl("^chisq", raw$method), "Chi-square", "Permutation")

p <- ggplot(raw, aes(x = Method, y = p, fill = family)) +
  geom_hline(yintercept = 0.05, colour = "grey40", linetype = "dotted") +   # p = .05
  geom_boxplot(width = 0.6, outlier.size = 0.6, outlier.alpha = 0.5, linewidth = 0.4) +
  facet_grid(truth ~ balance) +
  scale_fill_manual(values = c("Chi-square" = "grey80", "Permutation" = "white"), guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = function(x) sub("^0\\.", ".", sub("\\.0+$", "", format(x, nsmall = 1)))) +
  labs(x = NULL, y = "p-value") +
  theme_classic(base_size = 10, base_family = "serif") +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text.x = element_text(size = 8))

ggsave("figure1_pvalues.png", p, width = 6.5, height = 5.4, dpi = 300)

#APA tables 

library(flextable)
library(officer)

perf <- read.csv("performance_table.csv", stringsAsFactors = FALSE)
OUT  <- "apa_tables_1_2.docx"

## ---- Labels ----
lab <- c(chisq_ordinal    = "Chi-square, ordinal",
         chisq_continuous = "Chi-square, continuous",
         perm_ordinal     = "Permutation, ordinal",
         perm_continuous  = "Permutation, continuous")
perf$Method  <- factor(lab[perf$method], levels = lab)
perf$truth   <- factor(perf$truth,   levels = c("none", "small", "large"))
perf$balance <- factor(perf$balance, levels = c("balanced", "unbalanced"))

## APA: no leading zero for values that cannot exceed 1
fmt <- function(x, d = 3) sub("^(-?)0\\.", "\\1.", formatC(x, format = "f", digits = d))
est_se <- function(r, s) ifelse(is.na(r), "NA", paste0(fmt(r), " (", fmt(s), ")"))

get <- function(truth, balance, method, col)
  perf[[col]][perf$truth == truth & perf$balance == balance & perf$method == method]
reps <- function(method) perf$n_reps[perf$method == method][1]

## ---- APA formatting of a flextable ----
apa <- function(ft, n_header = 1, left_cols = 1) {
  rule <- fp_border(color = "black", width = 1)
  ft <- border_remove(ft)
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = 10, part = "all")
  ft <- align(ft, j = seq_len(ncol(ft$body$dataset)), align = "center", part = "all")
  ft <- align(ft, j = seq_len(left_cols), align = "left", part = "all")
  ft <- hline_top(ft, border = rule, part = "header")
  ft <- hline_bottom(ft, border = rule, part = "header")
  ft <- hline_bottom(ft, border = rule, part = "body")
  ft <- padding(ft, padding.top = 2, padding.bottom = 2, part = "all")
  ft <- autofit(ft)
  fit_to_width(ft, max_width = 6.3)
}

## ---- Word document helper ----
doc <- read_docx()
add_table <- function(doc, number, title, ft, note) {
  doc <- body_add_fpar(doc, fpar(ftext(number, fp_text(bold = TRUE, font.family = "Times New Roman", font.size = 11))))
  doc <- body_add_fpar(doc, fpar(ftext(title,  fp_text(italic = TRUE, font.family = "Times New Roman", font.size = 11))))
  doc <- body_add_flextable(doc, ft)
  doc <- body_add_fpar(doc, fpar(
    ftext("Note. ", fp_text(italic = TRUE, font.family = "Times New Roman", font.size = 9)),
    ftext(note,     fp_text(font.family = "Times New Roman", font.size = 9))))
  body_add_par(doc, "", style = "Normal")
}

## ---- Table 1: Type I error rate (invariant loadings) ----
t1 <- data.frame(
  Method = unname(lab),
  Reps   = vapply(names(lab), reps, numeric(1)),
  Balanced   = vapply(names(lab), function(m) est_se(get("none", "balanced",   m, "rejection"), get("none", "balanced",   m, "mcse")), ""),
  Unbalanced = vapply(names(lab), function(m) est_se(get("none", "unbalanced", m, "rejection"), get("none", "unbalanced", m, "mcse")), ""),
  check.names = FALSE)
ft1 <- flextable(t1)
ft1 <- set_header_labels(ft1, Reps = "Repetitions")
ft1 <- add_header_row(ft1, top = TRUE, values = c("", "Group sizes"), colwidths = c(2, 2))
ft1 <- apa(ft1)
ft1 <- hline(ft1, i = 1, j = 3:4, border = fp_border(color = "black", width = 0.75), part = "header")
doc <- add_table(doc, "Table 1", "Type I Error Rate of Each Method When the Loadings Are Invariant", ft1,
                  "The nominal level is .05.")

## ---- Table 2: Power (small and large non-invariance) ----
pw <- function(truth, balance, m)
  est_se(get(truth, balance, m, "rejection"), get(truth, balance, m, "mcse"))
t2 <- data.frame(
  Method = unname(lab),
  Reps   = vapply(names(lab), reps, numeric(1)),
  sb = vapply(names(lab), function(m) pw("small", "balanced",   m), ""),
  su = vapply(names(lab), function(m) pw("small", "unbalanced", m), ""),
  lb = vapply(names(lab), function(m) pw("large", "balanced",   m), ""),
  lu = vapply(names(lab), function(m) pw("large", "unbalanced", m), ""))
ft2 <- flextable(t2)
ft2 <- set_header_labels(ft2, Reps = "Repetitions", sb = "Balanced", su = "Unbalanced",
                         lb = "Balanced", lu = "Unbalanced")
ft2 <- add_header_row(ft2, top = TRUE, values = c("", "Small non-invariance", "Large non-invariance"),
                      colwidths = c(2, 2, 2))
ft2 <- apa(ft2)
thin <- fp_border(color = "black", width = 0.75)
ft2 <- hline(ft2, i = 1, j = 3:4, border = thin, part = "header")
ft2 <- hline(ft2, i = 1, j = 5:6, border = thin, part = "header")
doc <- add_table(doc, "Table 2", "Power of Each Method to Detect Non-Invariant Loadings", ft2,
                 "Columns show the size of the non-invariance and the group sizes.")

print(doc, target = OUT)
cat("Saved:", normalizePath(OUT), "\n")

## ---- Table 3: Failed / non-converged analyses ------------------------------------
fcell <- function(truth, balance, m) {
  nf <- get(truth, balance, m, "n_failed"); n <- get(truth, balance, m, "n_reps")
  sprintf("%d / %d (%.1f%%)", nf, n, 100 * nf / n)
}
cond_cols <- expand.grid(balance = c("balanced", "unbalanced"), truth = c("none", "small", "large"),
                         stringsAsFactors = FALSE)
t3 <- data.frame(Method = unname(lab))
for (k in seq_len(nrow(cond_cols)))
  t3[[paste0("c", k)]] <- vapply(names(lab), function(m) fcell(cond_cols$truth[k], cond_cols$balance[k], m), "")
ft3 <- flextable(t3)
ft3 <- set_header_labels(ft3, c1 = "Balanced", c2 = "Unbalanced", c3 = "Balanced",
                         c4 = "Unbalanced", c5 = "Balanced", c6 = "Unbalanced")
ft3 <- add_header_row(ft3, top = TRUE, values = c("", "Invariant loadings", "Small non-invariance", "Large non-invariance"),
                      colwidths = c(1, 2, 2, 2))
ft3 <- apa(ft3)
for (j in list(2:3, 4:5, 6:7)) ft3 <- hline(ft3, i = 1, j = j, border = thin, part = "header")
ft3 <- fontsize(ft3, size = 9, part = "all")
doc <- body_add_break(doc)
doc <- add_table(doc, "Table A1", "Failed or Non-Converged Analyses per Method and Condition", ft3,
                 "Cells show the number of failed analyses / number of repetitions (percentage).")

## ---- Appendix Table A1: all conditions ----------------------------------------------
a1 <- perf[order(perf$truth, perf$balance, perf$Method), ]
a1 <- data.frame(
  Truth      = c(none = "Invariant", small = "Small", large = "Large")[as.character(a1$truth)],
  Balance    = ifelse(a1$balance == "balanced", "Balanced", "Unbalanced"),
  Method     = as.character(a1$Method),
  Reps       = a1$n_reps,
  Rejection  = fmt(a1$rejection),
  MCSE       = fmt(a1$mcse),
  Seconds    = formatC(a1$mean_secs, format = "f", digits = 1))
ft4 <- flextable(a1)
ft4 <- set_header_labels(ft4, Truth = "Non-invariance", Reps = "Repetitions",
                         Rejection = "Rejection rate", MCSE = "MCSE", Seconds = "Mean time (s)")
ft4 <- apa(ft4, left_cols = 3)
ft4 <- fontsize(ft4, size = 9, part = "all")
doc <- add_table(doc, "Table A2", "Rejection Rates, Monte Carlo Standard Errors, and Computing Time for All Conditions", ft4,
                 "Rejection rate is the Type I error rate when there is no non-invariance and the power otherwise. MCSE = Monte Carlo standard error. Mean time is seconds per repetition for one analysis.")

print(doc, target = OUT)
cat("Saved:", normalizePath(OUT), "\n")
