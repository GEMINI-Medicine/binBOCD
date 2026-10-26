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

library(dplyr)
library(VGAM)

log_sum_exp <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m))) # log sum of conditional probability --> log(marginal)
}

BinomialUnknownMean <- function(a0, b0) {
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
            log_pred_prob_by_RL_at_t <- VGAM::dbetabinom.ab(x = y_t, size = N_t, shape1 = posterior_a_tm1, shape2 = posterior_b_tm1, log = TRUE)
            return(log_pred_prob_by_RL_at_t)
        },

        update_params = function(t, y_t, N_t, self) {
            # Update a and b for the posterior distribution of p_t
            new_a <- self$running_a + y_t
            new_b <- self$running_b + (N_t - y_t)

            self$running_a <- c(self$a0, new_a)
            self$running_b <- c(self$b0, new_b)

            # Update E[p_t|y_{1:t}, rt]
            self$expected_posterior_p_by_RL <- self$running_a/(self$running_a + self$running_b)

            invisible(self)
        }
    )
}

# core algorithm
bocd_binomial <- function(Y, N, model, hazard) {
    T <- length(Y)
    log_R <- matrix(-Inf, T + 1, T + 1)
    log_R[1, 1] <- 0
    colnames(log_R) <- c("hazard", paste0("RL = ", (0:(T - 1))))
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

        # Step 2a: Compute (log) joint run length density at t for run length > 0
        #         It's termed "growth probability"
        log_growth_probs <- log_1mH + log_message + log_predictive_y # a vector of t items, corresponding to rt = 1,...,t

        # Step 2b: Compute (log) joint run length density for at t run length = 0
        #         i.e. changepoint probability
        log_changepoint_prob <- log_sum_exp(log_H + log_predictive_y + log_message)

        # Aggregate changepoint probability and growth probability gives the complete joint run length possibility, for rt = 0, 1,..., t-1
        new_log_joint <- c(log_changepoint_prob, log_growth_probs)

        # Step 3: Compute run length posterior probability from joint run length probability
        #         We are basically done with the current iteration.
        log_R[t + 1, 1:(t + 1)] <- new_log_joint - log_sum_exp(new_log_joint)

        # Step 4: Update a_t and b_t after having observed y_t, and posterior estimate of p_t
        model <- model$update_params(t, y_t, N_t, model)

        # Obtain the expected p_t conditioned on RL
        expected_posterior_p_by_RL <- model$expected_posterior_p_by_RL

        # Compute the overall expected p_t by marginalizing over all RL
        expected_posterior_p[t] <- sum(exp(log_R[t + 1, 1:(t + 1)]) * expected_posterior_p_by_RL)

        # Step 5: Carry over the joint probability to the next iteration.
        log_message <- new_log_joint
    }
    R <- exp(log_R)[2:(T + 1), ] # Remove dummy row at t = 0
    list(RL_posterior = R, expected_posterior_p = expected_posterior_p)
}
