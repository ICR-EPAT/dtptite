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
#'   offset` and `n_min = Neli`).
#' * **Elimination** (`dose = "any"`): every dose with at least `n_min`
#'   patients is checked. A dose that fails the check is marked
#'   inadmissible, along with all doses above it, and `recommended_dose()`
#'   is clamped to the highest admissible dose. The trial stops when no
#'   admissible dose remains at or below the parent's recommendation. This
#'   is the BOIN/TITEgBOIN `cutoff.eli` elimination rule.
#'
#' The two can be chained, e.g. BOIN elimination plus extra-safe stopping,
#' with `n_min = 3` to match TITEgBOIN's `Neli = 3`:
#' `stop_for_beta_binomial_toxicity(dose = "any", confidence = 0.95,
#' n_min = 3, ...) |> stop_for_beta_binomial_toxicity(dose = 1,
#' confidence = 0.90, n_min = 3, ...)`. TITEgBOIN applies `extrasafe` only
#' while the current dose is 1; `dose = 1` here checks dose 1 at every
#' decision.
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
    # "eliminate" (dose = "any") or "monitor" (numeric dose, "recommended")
    mode = if (identical(dose, "any")) "eliminate" else "monitor",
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
    mode = selector_factory$mode,
    tox_threshold = selector_factory$tox_threshold,
    confidence = selector_factory$confidence,
    a = a,
    b = b,
    n_min = selector_factory$n_min
  )
}

# -- Selector constructor ----------------------------------------------

beta_binom_tox_selector <- function(parent_selector, dose, mode,
                                    tox_threshold, confidence, a, b, n_min) {
  l <- list(
    parent = parent_selector,
    dose = dose,
    mode = mode,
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

# Admissibility in elimination mode: a dose failing the check is
# inadmissible, and so is every dose above it (BOIN/TITEgBOIN rule).
.bb_eliminate <- function(x, ...) {
  parent_admissible <- dose_admissible(x$parent, ...)
  exceedance <- .bb_exceedance_probs(x)
  inadmissible <- !is.na(exceedance) & exceedance > x$confidence
  first_elim <- which(inadmissible)[1]
  if (!is.na(first_elim)) {
    inadmissible[first_elim:length(inadmissible)] <- TRUE
  }
  parent_admissible & !inadmissible
}

# One pass over the fitted selector: whether the rule stops the trial and
# the dose it recommends. continue() and recommended_dose() both use this,
# so the two cannot disagree.
.bb_decide <- function(x, ...) {
  rec <- recommended_dose(x$parent, ...)

  if (x$mode == "eliminate") {
    # Stop only when no admissible dose remains at or below the parent's
    # recommendation; otherwise clamp to the highest admissible one.
    if (is.na(rec)) return(list(stop = TRUE, rec = NA))  # nocov
    admissible <- .bb_eliminate(x, ...)
    if (admissible[rec]) return(list(stop = FALSE, rec = rec))
    candidates <- which(admissible[seq_len(rec)])
    if (length(candidates) == 0L) return(list(stop = TRUE, rec = NA))
    return(list(stop = FALSE, rec = as.integer(max(candidates))))
  }

  # Monitoring mode: stop if a monitored dose fails the check, otherwise
  # pass the parent's recommendation through unchanged.
  monitored <- x$dose
  if (identical(monitored, "recommended")) {
    if (is.na(rec)) return(list(stop = FALSE, rec = rec))  # nocov
    monitored <- rec
  }
  exceedance <- .bb_exceedance_probs(x)
  monitored <- monitored[monitored >= 1 & monitored <= length(exceedance)]
  ex <- exceedance[monitored]
  if (any(!is.na(ex) & ex > x$confidence)) return(list(stop = TRUE, rec = NA))
  list(stop = FALSE, rec = rec)
}

# -- S3 methods ---------------------------------------------------------

#' @export
continue.beta_binom_tox_selector <- function(x, ...) {
  if (!continue(x$parent, ...)) return(FALSE)
  !.bb_decide(x, ...)$stop
}

#' @export
recommended_dose.beta_binom_tox_selector <- function(x, ...) {
  .bb_decide(x, ...)$rec
}

#' @export
dose_admissible.beta_binom_tox_selector <- function(x, ...) {
  # Only elimination mode removes doses. Monitoring mode leaves the parent's
  # admissibility untouched, so e.g. TITE-CRM keeps its no-elimination design.
  if (x$mode == "eliminate") return(.bb_eliminate(x, ...))
  dose_admissible(x$parent, ...)
}
