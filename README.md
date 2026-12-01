# binBOCD: Bayesian Online Changepoint Detection for Binomial Data

An R implementation of Bayesian Online Changepoint Detection (BOCD) for binomial data with a beta prior. The derivation follows the general BOCD framework introduced by [Adams & MacKay (2007)](https://arxiv.org/pdf/0710.3742), specialized here to the beta-binomial model.

## Overview

BOCD detects abrupt changes of the generative parameter of sequential data. The detection is online, meaning the computation at time $t$ only depends on observations up until $t$. In this beta-binomial implementation, BOCD targets changes in $p_t$ in

$$
Y_t \sim \text{Binomial}(N_t, p_t), \quad 1 \leq t \leq T,
$$

where $Y_t, N_t$ are observed and can vary.

![Simulated binomial data with changepoints](examples/simulated_data.png)

Sometimes the data is noisy, making it difficult to identify changepoints by human eyes or have confidence in where exactly changepoints lie. This is where BOCD becomes attractive because it offers quantitative evidence for these questions. Specifically, the framework in [Adams &amp; MacKay (2007)](https://arxiv.org/pdf/0710.3742) enables us to compute the follows:

- Posterior run length probability:

$$
\mathbb{P}(r_t\mid y_{1:t}), \quad 0 \leq r_t \leq t
$$

We use $\mathbb{P}(r_t=1\mid y_{1:t})$ as the changepoint signal. It represents the evidence that supports $y_t$ starting a new run length segment. (Note: $r_t=0$ means the run length segment resets at $t$. A zero run length contains no data, so distribution $r_t|y_{1:t}$ has not taken into account $y_t$ to quantify evidence of changepoint at $t$. In our implementation, $\mathbb{P}(r_t=0\mid y_{1:t})$ always equals the constant hazard $H$.)

- Posterior estimate of $p_t$:

$$
\mathbb{E}[p_t\mid y_{1:t}].
$$

The posterior estimate of $p_t$ shows how incoming data changes the overall expectation of the mean parameter.

More mathematical derivation and implementation details can be found in [Technical Note](technical_note/technical_note.pdf).

## Simulated Example

The following example simulates a sequence of binomial observations with two changepoints.

```r
set.seed(123)
T <- 300
N <- rpois(T, 100)
p <- c(
    rep(0.3, 100),
    rep(0.8, 50), # 1st changepoint at t=101
    rep(0.5, 150) # 2nd changepoint at t=151
)
Y <- rbinom(T, N, p)

hazard <- 0.01 # constant changepoint probability
model <- BinomialUnknownMean(a0 = 1, b0 = 1) # an uninformative prior
bocd_result <- bocd_binomial(Y, N, model, hazard)
```

Result:

![Simulated BOCD example](examples/simulated_example.png)
In this simulation, the run-length posterior has strong evidence at the two true changepoints, $t=101, 151$. Within each run length segment, the posterior run length probabilities concentrates along increasing run lengths. This pattern is consistent with the underlying data generating mechanism.

## Usage

```r
hazard <- 0.01
model <- BinomialUnknownMean(a0 = 1, b0 = 1)
bocd_result <- bocd_binomial(Y, N, model, hazard)
```

**Inputs**

| Argument   | Description                                                                                                        |
| :--------- | :----------------------------------------------------------------------------------------------------------------- |
| `hazard`   | Constant probability for a changepoint to occur, regardless how long the current segment has lasted.               |
| `a0`, `b0` | Hyperparameters that characterize prior knowledge of $p$ before observing data: $p_0 \sim \mathrm{Beta}(a_0, b_0)$ |
| `model`    | Beta-binomial model                                                                                                |
| `Y`        | Vector of observed success counts                                                                                  |
| `N`        | Vector of total counts                                                                                             |

**Outputs**

| Output                 | Description                      |
| :--------------------- | :------------------------------- |
| `RL_posterior`         | Posterior run-length probability |
| `expected_posterior_p` | Posterior estimate of $p_t$      |

Note on `RL_posterior`:

- Structure: For $T>2$,

```math
\begin{array}{c|ccccc}
 & r_t=0 & r_t=1 & r_t=2 & \cdots & r_t=T \\
t=1 & H & 1-H & 0 & \cdots & 0 \\
t=2 & H & \ast & \ast & \cdots & 0 \\
\vdots & \vdots & \vdots & \vdots & \ddots & \vdots \\
t=T & H & \ast & \ast & \cdots & \ast
\end{array}
```

Row $t$ contains $P(r_t|y_{1:t})$ for $0 \leq r_t \leq t$. It is the run length posterior **after** observing $y_t$. Column "RL = r" corresponds to $r_t=r$. At $r_t=0$, it can be shown that the run length posterior probability is always $H$. For $r_t\geq 1$, the run length counts observations in the current segment, including $y_t$. So $r_t=1$ corresponds to the case that $y_t$ is a changepoint that resets the previous segment state.

- **Memory usage: For long sequences, ensure sufficient memory is available and expect higher memory usage during computation.** `RL_posterior` is a dense $T \times (T+1)$ matrix, so memory usage grows at $O(T^2)$ with sequence length.

## Method

The setup is

$$
Y_t \sim \text{Binomial}(N_t, p_t), \quad p_t \sim \text{Beta}(a_t, b_t), \quad 1 \leq t \leq T.
$$

The beta-binomial conjugate pair enables a closed-form expression for the posterior predictive probability

$$
\mathbb{P}(y_t|r_{t-1}=r,y_{1:t-1})=\binom{N_t}{y_t}\frac{B\left(a_{t-1}^{(r)}+y_t,b_{t-1}^{(r)}+N_t-y_t\right)}{B\left(a_{t-1}^{(r)}, b_{t-1}^{(r)}\right)},
$$

where

$$a_{t-1}^{(r)} = a_0 + \sum_{i=t-r}^{t-1}y_i,\quad b_{t-1}^{(r)} = b_0 + \sum_{i=t-r}^{t-1}N_i-y_i.$$

BOCD utilizes this information to recursively compute and update the posterior run length probability at any given $t$,

```math
\mathbb{P}(r_t, y_{1:t})
=
\sum_{r_{t-1}}
\underbrace{\mathbb{P}(r_t \mid r_{t-1})}_{\text{hazard function}}
\underbrace{\mathbb{P}(y_t \mid r_{t-1}, y_{1:t-1})}_{\text{posterior predictive}}
\underbrace{\mathbb{P}(r_{t-1}, y_{1:t-1})}_{\text{previous iteration}}.
```

Normalizing this gives

```math
\mathbb{P}(r_t \mid y_{1:t})
=
\frac{
    \mathbb{P}(r_t, y_{1:t})
}{
    \displaystyle\sum_{r=0}^{t} \mathbb{P}(r_t=r, y_{1:t})
}.
```

Using this output we can further derive that

```math
\mathbb{E}[p_t \mid y_{1:t}]
=
\frac{
    \displaystyle\sum_{r=1}^{t}
    \mathbb{P}(r_t=r \mid y_{1:t})
    \frac{a_t^{(r)}}{a_t^{(r)}+b_t^{(r)}}
}{
    \displaystyle\sum_{r=1}^{t}
    \mathbb{P}(r_t=r \mid y_{1:t})
}.
```

For the full derivation and implementation details, please refer to the [Technical Note](./technical_note/technical_note.pdf).

## Repository Structure

```
binBOCD/
├── R/
│   ├── binomial_BOCD.R
│   └── utilities.R
├── examples/
│   ├── simulated_example.R
│   ├── simulated_data.png
│   └── simulated_example.png
├── technical_note/
│   └── technical_note.pdf
├── README.md
├── LICENSE.md
└── THIRD_PARTY_LICENSES
```

## Execution Requirements

The BOCD algorithm requires no additional packages. To execute, simply run

```r
source("R/binomial_BOCD.R")
```

To plot the results, install the following packages

```
- ggplot2
- patchwork
```

and run

```r
source("R/utilities.R")
```

See [simulated_example.R](examples/simulated_example.R) for a simple demonstration.

## References

Adams, R. P., & MacKay, D. J. (2007). Bayesian online changepoint detection. _arXiv preprint arXiv:0710.3742_.

## Acknowledgements

binBOCD was developed by [Katrina S. Sha](https://github.com/katrinasha) during her internship and
subsequent research visitor appointment with GEMINI at Unity Health
Toronto, with supervision and support from the GEMINI Data Operations
and Analytics team.

The computational structure of the BOCD recursion was adapted from
[Gregory Gundersen's Python implementation](https://github.com/gwgundersen/bocd),
distributed under the BSD 3-Clause License. The beta-binomial
specialization, corresponding derivation, and R implementation were
developed as part of this project. See [THIRD_PARTY_LICENSES](./THIRD_PARTY_LICENSES)
for details.
