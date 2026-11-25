### BOCD Implementation for Binomial Distribution with Unknown Mean ###
### A beta prior is used.###

# The computational structure of the BOCD recursion in this implementation
# is adapted from Gregory Gundersen's Python implementation:
# https://github.com/gwgundersen/bocd
#
# The original implementation is distributed under the BSD 3-Clause License.
# See THIRD_PARTY_LICENSES for the original copyright and license notice.
#
# This implementation extends that structure to the beta-binomial model for
# sequential binomial observations.

#' Create a beta-binomial model for changepoint detection
#'
#' Initializes a Beta(a0, b0) prior for the binomial success probability.
#' The model provides predictive probabilities and parameter updates for
#' each possible run length in [bocd_binomial()].
#'
#' @param a0 Finite positive numeric scalar; first Beta prior shape parameter.
#' @param b0 Finite positive numeric scalar; second Beta prior shape parameter.
#'
#' @return A list with
#'   \describe{
#'     \item{a0, b0}{Initial Beta prior shape parameters.}
#'     \item{running_a, running_b}{Beta shape parameters for each run
#'      length at a given time t, initially containing only the prior
#' parameters.}
#'     \item{expected_posterior_p_by_RL}{Posterior means of the success
#'       probability for each run length; empty until the first update.}
#'     \item{log_pred_prob}{Function with arguments \code{t, y_t, N_t, self}
#'       that returns beta-binomial log predictive probabilities.}
#'     \item{update_params}{Function with arguments \code{t, y_t, N_t, self}
#'       that returns an updated model with a reset state and updated
#'       parameters and posterior means for the growing runs.}
#'   }
#'
#' @seealso [bocd_binomial()]
#'
#' @examples
#' model <- BinomialUnknownMean(a0 = 1, b0 = 1)
#' res <- bocd_binomial(Y = c(2, 3, 8), N = c(10, 10, 10),
#'                      model = model, hazard = 0.01)
#'
#' @export
BinomialUnknownMean <- function(a0, b0) {
    validate_beta_prior(a0, b0)

    list(
        a0 = a0,
        b0 = b0,
        running_a = c(a0), # keeps track of posterior of a for all possible run length at time t
        running_b = c(b0),
        expected_posterior_p_by_RL = c(), # E[p_t|y_{1:t}, rt]

        log_pred_prob = function(t, y_t, N_t, self) {
            # Compute posterior predictive of y_t after observing y_{1:t-1}
            # i.e. Pr(y_t|y_{1:t-1})
            posterior_a_tm1 <- self$running_a
            posterior_b_tm1 <- self$running_b

            # Eq. (2)
            log_pred_prob_by_RL_at_t <- dbetabinom_ab(x = y_t, size = N_t, shape1 = posterior_a_tm1, shape2 = posterior_b_tm1, log = TRUE)
            return(log_pred_prob_by_RL_at_t)
        },
        update_params = function(t, y_t, N_t, self) {
            # Update a and b for the posterior distribution of p_t
            new_a <- self$running_a + y_t
            new_b <- self$running_b + (N_t - y_t)

            self$running_a <- c(self$a0, new_a)
            self$running_b <- c(self$b0, new_b)

            # Update E[p_t|y_{1:t}, rt]
            self$expected_posterior_p_by_RL <- self$running_a / (self$running_a + self$running_b)

            invisible(self)
        }
    )
}

# Core algorithm
# Refer to technical_note.pdf for explanation of the algorithm and the notation used in the code.

#' Bayesian online changepoint detection for binomial data
#'
#' Runs the beta-binomial BOCD recursion of Adams & MacKay (2007) on a
#' sequence of binomial observations with a constant hazard.
#'
#' @param Y Integer vector of success counts, `0 <= Y <= N`.
#' @param N Integer vector of trial counts, same length as `Y`.
#' @param model A model created by [BinomialUnknownMean()].
#' @param hazard Constant changepoint hazard, a single number in (0, 1).
#'
#' @return A list with
#'   \describe{
#'     \item{RL_posterior}{T x (T + 1) matrix; row t is P(r_t | y_1:t) for
#'       0 <= r_t <= t. The first column (r_t = 0) always equals `hazard`;
#'       P(r_t = 1 | y_1:t) is the changepoint signal.}
#'     \item{expected_posterior_p}{Numeric vector of length T; posterior mean
#'       E[p_t | y_1:t], averaged over run lengths r_t >= 1.}
#'   }
#'
#' @references Adams, R. P., & MacKay, D. J. (2007). Bayesian online
#'   changepoint detection. arXiv:0710.3742.
#'
#' @examples
#' set.seed(1)
#' N <- rpois(200, 100)
#' Y <- rbinom(200, N, rep(c(0.3, 0.7), each = 100))
#' res <- bocd_binomial(Y, N, BinomialUnknownMean(1, 1), hazard = 0.01)
#'
#' @export
bocd_binomial <- function(Y, N, model, hazard) {
    validate_bocd_inputs(Y, N, hazard)

    T <- length(Y)
    log_R <- matrix(-Inf, T + 1, T + 1)
    log_R[1, 1] <- 0
    colnames(log_R) <- paste0("RL = ", (0:T))
    rownames(log_R) <- paste0("t = ", (0:T))
    log_message <- 0
    log_H <- log(hazard)
    log_1mH <- log(1 - hazard)

    expected_posterior_p <- numeric(T)
    for (t in 1:T) {
        y_t <- Y[t]
        N_t <- N[t]

        # Step 1: Compute predictive probability of y_t, using previous (t-1) observations.
        log_predictive_y <- model$log_pred_prob(t, y_t, N_t, model)

        # Step 2: Compute growth probability (i.e. rt > 0)
        log_growth_probs <- log_1mH + log_message + log_predictive_y # a vector of t items, corresponding to rt = 1,...,t

        # Step 3: Compute changepoint probability (i.e. rt = 0)
        log_changepoint_prob <- log_sum_exp(log_H + log_predictive_y + log_message)

        # Aggregate changepoint probability and growth probability gives the complete joint run length possibility, for rt = 0, 1,..., t-1
        new_log_joint <- c(log_changepoint_prob, log_growth_probs)

        # Step 4: Compute run length posterior probability from joint run length probability
        #         We are basically done with the current iteration.
        log_R[t + 1, 1:(t + 1)] <- new_log_joint - log_sum_exp(new_log_joint)

        # Step 5: Update a_t and b_t after having observed y_t, and posterior estimate of p_t
        model <- model$update_params(t, y_t, N_t, model)

        # Step 6: Compute the expected posterior of p_t
        expected_posterior_p_by_RL <- model$expected_posterior_p_by_RL
        w <- exp(log_R[t + 1, 2:(t + 1)])
        expected_posterior_p[t] <- sum(w * expected_posterior_p_by_RL[-1]) / sum(w)

        # Step 7: Carry over the joint probability to the next iteration.
        log_message <- new_log_joint
    }
    R <- exp(log_R)[2:(T + 1), , drop = FALSE] # Remove dummy row at t = 0
    list(RL_posterior = R, expected_posterior_p = expected_posterior_p)
}

log_sum_exp <- function(x) {
  m <- max(x)
  # Return infinite maxima directly to avoid NaN from Inf - Inf.
  if (!is.finite(m)) {
      return(m)
  }
  # Return regular summation.
  m + log(sum(exp(x - m)))
}

dbetabinom_ab <- function(x, size, shape1, shape2, log = FALSE) {
    # Compute the beta-binomial probability mass function
    # using the formula:
    # Pr(X = x) = choose(size, x) * B(x + shape1, size - x + shape2) / B(shape1, shape2)
    log_prob <- lchoose(size, x) + lbeta(x + shape1, size - x + shape2) - lbeta(shape1, shape2)
    if (log) {
        return(log_prob)
    } else {
        return(exp(log_prob))
    }
}

#' Validate Beta prior parameters
#'
#' @param a0 Finite positive numeric scalar for the Beta shape parameter a.
#' @param b0 Finite positive numeric scalar for the Beta shape parameter b.
#' @return Invisibly returns TRUE if valid; otherwise stops with a descriptive error.
validate_beta_prior <- function(a0, b0) {
    if (!is.numeric(a0) || length(a0) != 1L || !is.finite(a0) || a0 <= 0) {
        stop("`a0` must be a finite positive numeric scalar.", call. = FALSE)
    }
    if (!is.numeric(b0) || length(b0) != 1L || !is.finite(b0) || b0 <= 0) {
        stop("`b0` must be a finite positive numeric scalar.", call. = FALSE)
    }

    invisible(TRUE)
}

#' Validate binomial BOCD observations and hazard
#'
#' Checks that Y and N are nonempty numeric vectors of equal length containing
#' finite integer-valued counts satisfying 0 <= Y <= N. Zero trials are allowed.
#' The hazard must be a finite numeric scalar strictly between 0 and 1.
#'
#' @param Y Vector of observed success counts.
#' @param N Vector of total trial counts corresponding to Y.
#' @param hazard Constant probability of a changepoint between observations.
#' @return Invisibly returns TRUE if valid; otherwise stops with a descriptive error.
#' @examples
#' validate_bocd_inputs(Y = c(0, 2), N = c(0, 3), hazard = 0.01)
validate_bocd_inputs <- function(Y, N, hazard) {
    if (!is.numeric(Y) || !is.null(dim(Y)) ||
        !is.numeric(N) || !is.null(dim(N))) {
        stop("`Y` and `N` must be numeric vectors.", call. = FALSE)
    }
    if (length(Y) == 0L || length(Y) != length(N)) {
        stop("`Y` and `N` must be nonempty vectors of equal length.", call. = FALSE)
    }
    if (any(!is.finite(Y)) || any(!is.finite(N))) {
        stop("`Y` and `N` must contain only finite values (no NA, NaN, or Inf).", call. = FALSE)
    }
    if (any(Y != floor(Y)) || any(N != floor(N))) {
        stop("`Y` and `N` must contain integer-valued counts.", call. = FALSE)
    }
    if (any(N < 0) || any(Y < 0) || any(Y > N)) {
        stop("Counts must satisfy 0 <= Y <= N at every observation.", call. = FALSE)
    }
    if (!is.numeric(hazard) || length(hazard) != 1L ||
        !is.finite(hazard) || hazard <= 0 || hazard >= 1) {
        stop("`hazard` must be a finite numeric scalar strictly between 0 and 1.", call. = FALSE)
    }

    invisible(TRUE)
}
