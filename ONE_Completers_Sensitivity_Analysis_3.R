# PSILAUT: two-sided permutation tests for the linear mixed-effects models

#############################
## CONFIG 
#############################

DATA_PATH       <- "PSILAUT_MASTER_Spreadsheet_AUTISM.csv"
OUTCOME_VAR     <- "Network"                     # within- or between-network connectivity
ID_VAR          <- "ID"
GROUP_VAR       <- "Group"                    # 0 = non-autistic, 1 = autistic
DOSE_VAR        <- "Dose"                     # 0 = placebo, 2 = 2 mg, 5 = 5 mg
EXTRA_COVARS    <- c("Visit", "Mean_FD")

DOSE_LEVELS     <- c(0, 2, 5)
DOSE_LABELS     <- c("Placebo", "2mg", "5mg")
GROUP_LEVELS    <- c(0, 1)
GROUP_LABELS    <- c("Non_Autistic", "Autistic")

EXCLUDE_EXPR    <- "!(ID == 'PSM011' & Dose == 0)"   # unusable placebo scan; "" to disable

N_PERM          <- 10000
SEED_BASE       <- 42
COMPLETERS_ONLY <- TRUE

#############################
## LIBS
#############################
suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
})

# All models are fitted by maximum likelihood (REML = FALSE). The test statistic is the
# coefficient's t value (estimate / SE); p values come from its permutation distribution.

#############################
## LOAD & PREP DATA
#############################
data <- read.csv(DATA_PATH, stringsAsFactors = FALSE)
if (nzchar(EXCLUDE_EXPR)) data <- dplyr::filter(data, !! rlang::parse_expr(EXCLUDE_EXPR))

data <- data %>%
  dplyr::select(all_of(unique(c(OUTCOME_VAR, ID_VAR, GROUP_VAR, DOSE_VAR, EXTRA_COVARS)))) %>%
  tidyr::drop_na() %>%
  mutate(
    !!ID_VAR    := factor(.data[[ID_VAR]]),
    !!GROUP_VAR := factor(.data[[GROUP_VAR]], levels = GROUP_LEVELS, labels = GROUP_LABELS),
    !!DOSE_VAR  := factor(.data[[DOSE_VAR]],  levels = DOSE_LEVELS,  labels = DOSE_LABELS)
  )

# Completers-only sensitivity analysis: participants with a usable session at every dose
if (COMPLETERS_ONLY) {
  n_doses    <- tapply(data[[DOSE_VAR]], data[[ID_VAR]], function(x) length(unique(x)))
  completers <- names(n_doses)[which(n_doses == length(DOSE_LEVELS))]
  data <- droplevels(data[data[[ID_VAR]] %in% completers, ])
  cat("\nCOMPLETERS ONLY:", length(completers), "participants\n")
  print(table(data[!duplicated(data[[ID_VAR]]), GROUP_VAR]))
}

# Every dose must have sessions in both groups, otherwise the model is rank deficient
dose_by_group <- table(data[[DOSE_VAR]], data[[GROUP_VAR]])
cat("\nSessions by dose (rows) and group (columns):\n"); print(dose_by_group)
if (any(dose_by_group == 0)) stop("At least one dose has no sessions in a group.")

# Coding: dose is treatment-coded with placebo as reference; group is sum-coded
# (non-autistic = -0.5, autistic = +0.5), so dose coefficients are the effect of each dose
# relative to placebo averaged across groups. Set after droplevels(), which resets contrasts.
contrasts(data[[GROUP_VAR]]) <- matrix(c(-0.5, 0.5), ncol = 1,
                                       dimnames = list(GROUP_LABELS, "Autistic"))
cat("\nGroup contrasts (should be -0.5 / 0.5):\n"); print(contrasts(data[[GROUP_VAR]]))

#############################
## MODEL FORMULAS
#############################
rhs <- function(...) paste(c(...), collapse = " + ")
make_form <- function(...) as.formula(sprintf("%s ~ %s + (1|%s)", OUTCOME_VAR, rhs(...), ID_VAR))

form_full    <- make_form(sprintf("%s*%s", DOSE_VAR, GROUP_VAR), EXTRA_COVARS)  # omnibus model
form_no_int  <- make_form(DOSE_VAR, GROUP_VAR, EXTRA_COVARS)                    # reduced: no dose x group
form_no_dose <- make_form(GROUP_VAR, EXTRA_COVARS)                              # reduced: no dose terms

#############################
## HELPERS
#############################
t_of <- function(model, coef) as.numeric(summary(model)$coefficients[coef, "t value"])

# Freedman-Lane: residuals from the reduced model are permuted within participant,
# added back to its fitted values, and the full model is refitted
fl_perm_y <- function(m_red, ids) {
  r <- resid(m_red)
  for (ii in split(seq_along(r), ids)) r[ii] <- r[ii][sample.int(length(ii))]
  fitted(m_red) + r
}

#############################
## 1) DOSE x GROUP INTERACTIONS (each dose vs placebo)
#############################
perm_interaction <- function(dat, B = N_PERM, seed = 1) {
  set.seed(seed)
  m_full <- lmer(form_full,   data = dat, REML = FALSE)
  m_red  <- lmer(form_no_int, data = dat, REML = FALSE)
  coefs  <- sprintf("%s%s:%sAutistic", DOSE_VAR, DOSE_LABELS[-1], GROUP_VAR)
  t_obs  <- sapply(coefs, t_of, model = m_full)
  t_null <- replicate(B, {
    dat$Y_perm <- fl_perm_y(m_red, dat[[ID_VAR]])
    sapply(coefs, t_of, model = lmer(update(form_full, Y_perm ~ .), data = dat, REML = FALSE))
  })
  tibble(Term = coefs,
         Estimate = fixef(m_full)[coefs],
         t_obs = t_obs,
         p_perm = rowMeans(abs(t_null) >= abs(t_obs)))
}

#############################
## 2) DOSE MAIN EFFECTS (each dose vs placebo, averaged across groups)
#############################
perm_dose <- function(dat, B = N_PERM, seed = 1) {
  set.seed(seed)
  m_full <- lmer(form_full,    data = dat, REML = FALSE)
  m_red  <- lmer(form_no_dose, data = dat, REML = FALSE)
  coefs  <- sprintf("%s%s", DOSE_VAR, DOSE_LABELS[-1])
  t_obs  <- sapply(coefs, t_of, model = m_full)
  t_null <- replicate(B, {
    dat$Y_perm <- fl_perm_y(m_red, dat[[ID_VAR]])
    sapply(coefs, t_of, model = lmer(update(form_full, Y_perm ~ .), data = dat, REML = FALSE))
  })
  tibble(Term = coefs,
         Estimate = fixef(m_full)[coefs],
         t_obs = t_obs,
         p_perm = rowMeans(abs(t_null) >= abs(t_obs)))
}

#############################
## 3) GROUP EFFECT AT PLACEBO (group labels permuted between participants)
#############################
perm_group <- function(dat, B = N_PERM, seed = 1) {
  set.seed(seed)
  coef   <- paste0(GROUP_VAR, "Autistic")
  m_full <- lmer(form_full, data = dat, REML = FALSE)
  t_obs  <- t_of(m_full, coef)
  subj   <- dat[!duplicated(dat[[ID_VAR]]), c(ID_VAR, GROUP_VAR)]
  t_null <- replicate(B, {
    lab <- setNames(sample(subj[[GROUP_VAR]]), subj[[ID_VAR]])
    d2  <- dat
    d2[[GROUP_VAR]] <- lab[as.character(d2[[ID_VAR]])]
    contrasts(d2[[GROUP_VAR]]) <- contrasts(dat[[GROUP_VAR]])
    t_of(lmer(form_full, data = d2, REML = FALSE), coef)
  })
  tibble(Term = coef, Estimate = fixef(m_full)[coef], t_obs = t_obs,
         p_perm = mean(abs(t_null) >= abs(t_obs)))
}

#############################
## 4) POST-HOC WITHIN-GROUP DOSE EFFECTS (each dose vs placebo, within one group)
#############################

perm_within_group <- function(dat, group_level, B = N_PERM, seed = 1) {
  set.seed(seed)
  d <- dat
  dose_terms <- c()
  for (g in GROUP_LABELS) for (lv in DOSE_LABELS[-1]) {
    nm <- paste0("d", lv, "_", g)                       # e.g. "d5mg_Non_Autistic"
    d[[nm]] <- as.numeric(d[[DOSE_VAR]] == lv & d[[GROUP_VAR]] == g)
    dose_terms <- c(dose_terms, nm)
  }
  coefs  <- paste0("d", DOSE_LABELS[-1], "_", group_level)
  f_full <- make_form(GROUP_VAR, dose_terms, EXTRA_COVARS)
  f_red  <- make_form(GROUP_VAR, setdiff(dose_terms, coefs), EXTRA_COVARS)
  m_full <- lmer(f_full, data = d, REML = FALSE)
  m_red  <- lmer(f_red,  data = d, REML = FALSE)
  t_obs  <- sapply(coefs, t_of, model = m_full)
  t_null <- replicate(B, {
    d$Y_perm <- fl_perm_y(m_red, d[[ID_VAR]])
    sapply(coefs, t_of, model = lmer(update(f_full, Y_perm ~ .), data = d, REML = FALSE))
  })
  tibble(Group = group_level, Term = coefs,
         Estimate = fixef(m_full)[coefs],
         t_obs = t_obs,
         p_perm = rowMeans(abs(t_null) >= abs(t_obs)))
}

#############################
## RUN
#############################
cat("\n1) Dose x group interactions:\n");        print(perm_interaction(data, seed = SEED_BASE + 1))
cat("\n2) Dose main effects:\n");                print(perm_dose(data,        seed = SEED_BASE + 2))
cat("\n3) Group effect at placebo:\n");          print(perm_group(data,       seed = SEED_BASE + 3))
cat("\n4) Post-hoc within-group dose effects:\n")
print(bind_rows(perm_within_group(data, GROUP_LABELS[1], seed = SEED_BASE + 4),
                perm_within_group(data, GROUP_LABELS[2], seed = SEED_BASE + 5)))
