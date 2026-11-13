# Simulated BOCD Example
# Run this script from the repository root directory.
source("R/binomial_BOCD.R")
source("R/utilities.R")

# Step 1: Simulate binomial data with 2 changepoints on the mean (p):
#   p = 0.3 for t = 1,...,100
#   p = 0.8 for t = 101,...,150
#   p = 0.5 for t = 151,...,300
#   Total number of counts at given t (N_t) ~ Poisson(100)
#   Success counts at given t (y_t) ~ Binomial(N_t, p_t)
set.seed(123)
T <- 300
N <- rpois(T, 100)
p <- c(
    rep(0.3, 100),
    rep(0.8, 50),
    rep(0.5, 150)
)
Y <- rbinom(T, N, p)

# Visualize the data
p_data <- make_binomial_plot(
    N = N,
    Y = Y,
    p = p,
    expected_p = rep(NA, T)
)
ggsave(
    filename = "examples/simulated_data.png",
    plot = p_data,
    width = 10,
    height = 6,
    units = "in",
    dpi = 300
)

# Step 2: Run the BOCD algorithm on the simulated data.
#   Use a constant hazard function with hazard = 0.01.
#   Use the uninformative prior Beta(1,1) to start.
hazard <- 0.01
model <- BinomialUnknownMean(a0 = 1, b0 = 1)
bocd_result <- bocd_binomial(Y, N, model, hazard)
bocd_RL_posterior <- bocd_result$RL_posterior
bocd_expected_posterior_p <- bocd_result$expected_posterior_p

# Step 3: Visualize the results.
p1 <- make_bocd_plot(
    N = N,
    Y = Y,
    p = p,
    expected_p = bocd_result$expected_posterior_p,
    bocd_RL_posterior = bocd_result$RL_posterior,
    changepoint = c(101, 151)
)

ggsave(
    filename = "examples/simulated_example.png",
    plot = p1,
    width = 10,
    height = 6,
    units = "in",
    dpi = 300
)
