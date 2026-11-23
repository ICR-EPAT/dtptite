# Beta-Binomial conjugate stopping rule for (DTP)-TITE-CRM and TITE-BOIN
#
# Numeric dose / "recommended": stops the trial when the posterior
# probability of excess toxicity at a monitored dose exceeds a confidence
# threshold; no dose elimination.
# dose = "any": BOIN-style elimination of each failing dose and all doses
# above it; stops when no admissible dose remains.
#
# Prior:     p ~ Beta(a, b)
# Posterior: p | data ~ Beta(a + s, b + n - s)
# Stop when: Pr(p > tox_threshold | data) > confidence

# -- Factory -----------------------------------------------------------

#' Stop for excessive toxicity using a Beta-Binomial conjugate posterior.
#'
#' Creates a stopping decorator that monitors one or more doses and halts
#' the trial when the posterior probability of the true toxicity rate
#' exceeding `tox_threshold` is greater than `confidence`.
#'
#' The decorator works in one of two modes, chosen by `dose`:
#'
#' * **Monitoring** (numeric `dose`, or `"recommended"`): the trial stops
#'   (`continue()` is `FALSE`, `recommended_dose()` is `NA`) when a
#'   monitored dose fails the check. Otherwise the parent's recommendation
#'   and `dose_admissible()` pass through unchanged, and no dose is
#'   eliminated. Use `dose = 1` for early stopping with TITE-CRM, which has
#'   no dose elimination. With TITE-BOIN, `dose = 1` is the analogue of the
#'   BOIN/TITEgBOIN `extrasafe` rule (there with `confidence = cutoff.eli -
#'   offset`).
#' * **Elimination** (`dose = "any"`): every dose with at least `n_min`
#'   patients is checked. A dose that fails the check is marked
#'   inadmissible, along with all doses above it, and `recommended_dose()`
#'   is clamped to the highest admissible dose. The trial stops when no
#'   admissible dose remains at or below the parent's recommendation. This
#'   is the BOIN/TITEgBOIN `cutoff.eli` elimination rule.
#'
#' The two can be chained, e.g. BOIN elimination plus extra-safe stopping:
#' `stop_for_beta_binomial_toxicity(dose = "any", confidence = 0.95, ...) |>
#' stop_for_beta_binomial_toxicity(dose = 1, confidence = 0.90, ...)`.
#'
#' @param parent_selector_factory A `selector_factory` object.
#' @param dose Which dose(s) to monitor. A numeric scalar (e.g. `1`),
#'   numeric vector (e.g. `c(1, 2)`), `"recommended"`, or `"any"`.
#'   Default: `1`. See the description for how numeric doses and `"any"`
#'   differ.
#' @param tox_threshold Toxicity probability threshold. Required.
#' @param confidence Posterior exceedance cutoff (default: `0.88`).
#' @param a,b Beta prior hyperparameters. When `NULL` (default), resolved
#'   at fit time from `tox_target()` of the parent selector:
#'   `a = tox_target, b = 1 - tox_target`.
#' @param n_min Minimum number of patients at a dose required before the
#'   exceedance check fires (default: `1`). Mirrors TITEgBOIN's `Neli`
#'   parameter — set to `3` to match TITEgBOIN's default elimination rule.
#' @return A `beta_binom_tox_selector_factory` object.
#' @examples
#' library(escalation)
#' design <- get_dfcrm_tite(skeleton = c(0.124, 0.25, 0.398, 0.542, 0.666),
#'                          target = 0.25) |>
#'   stop_for_beta_binomial_toxicity(dose = 1, tox_threshold = 0.25,
#'                                   confidence = 0.70)
#'
#' # Three DLTs in four patients at the lowest dose stops the trial
#' outcomes <- data.frame(dose = c(1, 1, 1, 1), tox = c(1, 1, 0, 1),
#'                        weight = c(1, 1, 1, 1), cohort = 1:4)
#' x <- fit(design, outcomes)
#' continue(x)
#' recommended_dose(x)
#' @export
stop_for_beta_binomial_toxicity <- function(parent_selector_factory,
                                            dose = 1,
                                            tox_threshold,
                                            confidence = 0.88,
                                            a = NULL,
                                            b = NULL,
                                            n_min = 1) {
  if (is.character(dose)) {
    if (!identical(dose, "recommended") && !identical(dose, "any")) {
      stop("'dose' must be numeric, \"recommended\", or \"any\"")
    }
  } else {
    stopifnot(is.numeric(dose), length(dose) >= 1, all(dose >= 1))
  }
  stopifnot(is.numeric(tox_threshold), length(tox_threshold) == 1,
            tox_threshold > 0, tox_threshold < 1)
  stopifnot(is.numeric(confidence), length(confidence) == 1,
            confidence > 0, confidence < 1)
  if (!is.null(a)) stopifnot(is.numeric(a), length(a) == 1, a > 0)
  if (!is.null(b)) stopifnot(is.numeric(b), length(b) == 1, b > 0)
  stopifnot(is.numeric(n_min), length(n_min) == 1, n_min >= 1)

  x <- list(
    parent = parent_selector_factory,
    dose = dose,
    tox_threshold = tox_threshold,
    confidence = confidence,
    a = a,
    b = b,
    n_min = n_min
  )
  class(x) <- c("beta_binom_tox_selector_factory",
                 "derived_dose_selector_factory",
                 "selector_factory")
  x
}

# -- Fit ---------------------------------------------------------------

#' @export
fit.beta_binom_tox_selector_factory <- function(selector_factory,
                                                outcomes, ...) {
  parent_selector <- selector_factory$parent |> fit(outcomes, ...)

  a <- selector_factory$a
  b <- selector_factory$b
  if (is.null(a)) a <- tox_target(parent_selector)
  if (is.null(b)) b <- 1 - tox_target(parent_selector)
  stopifnot(a > 0, b > 0)

  beta_binom_tox_selector(
    parent_selector = parent_selector,
    dose = selector_factory$dose,
    tox_threshold = selector_factory$tox_threshold,
    confidence = selector_factory$confidence,
    a = a,
    b = b,
    n_min = selector_factory$n_min
  )
}

# -- Selector constructor ----------------------------------------------

beta_binom_tox_selector <- function(parent_selector, dose, tox_threshold,
                                    confidence, a, b, n_min) {
  l <- list(
    parent = parent_selector,
    dose = dose,
    tox_threshold = tox_threshold,
    confidence = confidence,
    a = a,
    b = b,
    n_min = n_min
  )
  class(l) <- c("beta_binom_tox_selector",
                 "derived_dose_selector",
                 "selector")
  l
}

# -- Internal helpers ---------------------------------------------------

.bb_exceedance_probs <- function(x) {
  nd <- num_doses(x)
  n_at <- n_at_dose(x)
  s_at <- tox_at_dose(x)

  exceedance <- rep(NA_real_, nd)
  for (j in seq_len(nd)) {
    if (n_at[j] < x$n_min) next
    exceedance[j] <- 1 - pbeta(x$tox_threshold,
                                x$a + s_at[j],
                                x$b + n_at[j] - s_at[j])
  }
  exceedance
}

.bb_should_stop <- function(x) {
  exceedance <- .bb_exceedance_probs(x)
  dose <- x$dose

  if (is.character(dose)) {
    if (dose == "any") {
      # Elimination mode: individual doses are marked inadmissible via
      # dose_admissible(); the trial stops only when no admissible dose
      # can be recommended (i.e. all reachable doses are eliminated).
      admissible <- dose_admissible(x)
      rec <- recommended_dose(x$parent)
      if (is.na(rec)) return(TRUE)  # nocov
      return(!any(admissible[seq_len(rec)]))
    }
    if (dose == "recommended") {
      rec <- recommended_dose(x$parent)
      if (is.na(rec)) return(FALSE)  # nocov
      dose <- rec
    }
  }

  for (d in dose) {
    if (d >= 1 && d <= length(exceedance) &&
        !is.na(exceedance[d]) && exceedance[d] > x$confidence) {
      return(TRUE)
    }
  }
  FALSE
}

# -- S3 methods ---------------------------------------------------------

#' @export
continue.beta_binom_tox_selector <- function(x, ...) {
  if (!continue(x$parent, ...)) return(FALSE)
  if (.bb_should_stop(x)) return(FALSE)
  TRUE
}

#' @export
recommended_dose.beta_binom_tox_selector <- function(x, ...) {
  if (.bb_should_stop(x)) return(NA)
  rec <- recommended_dose(x$parent, ...)
  # Monitoring modes (numeric dose, "recommended") only stop the trial;
  # they pass the parent's recommendation through unchanged.
  if (!identical(x$dose, "any") || is.na(rec)) return(rec)

  admissible <- dose_admissible(x)
  if (admissible[rec]) return(rec)

  # Clamp to highest admissible dose at or below the recommendation
  candidates <- which(admissible[seq_len(rec)])
  if (length(candidates) == 0L) return(NA_integer_)  # nocov
  as.integer(max(candidates))
}

#' @export
dose_admissible.beta_binom_tox_selector <- function(x, ...) {
  parent_admissible <- dose_admissible(x$parent, ...)
  # Only dose = "any" eliminates doses. Monitoring modes leave the parent's
  # admissibility untouched, so e.g. TITE-CRM keeps its no-elimination design.
  if (!identical(x$dose, "any")) return(parent_admissible)

  exceedance <- .bb_exceedance_probs(x)
  inadmissible <- !is.na(exceedance) & exceedance > x$confidence

  # Cascade: if dose d is eliminated, all doses above d are also eliminated
  # (matches BOIN/TITEgBOIN elimination rule)
  first_elim <- which(inadmissible)[1]
  if (!is.na(first_elim) && first_elim < length(inadmissible)) {
    inadmissible[first_elim:length(inadmissible)] <- TRUE
  }

  parent_admissible & !inadmissible
}
