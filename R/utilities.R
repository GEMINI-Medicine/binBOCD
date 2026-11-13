library(ggplot2)
library(patchwork)

make_binomial_plot <- function(N, Y, p, expected_p = NA, changepoint = numeric(0)) {
    if (!(length(N) == length(Y) &&
        length(Y) == length(p) &&
        length(p) == length(expected_p))) {
        stop("N, Y, p, and expected_p must have the same length.")
    }

    df <- data.frame(
        time = seq_along(N),
        N = N,
        Y = Y,
        p = p
    )

    if (!is.na(expected_p[1])) {
        df$expected_p <- expected_p
    }

    max_N <- max(df$N, na.rm = TRUE)

    p1 <- ggplot(df, aes(x = time)) +
        geom_col(aes(y = N, fill = "Total (N)"), width = 0.8) +
        geom_col(aes(y = Y, fill = "Success (Y)"), width = 0.8) +
        geom_line(
            aes(y = p * max_N, color = "True p"),
            linewidth = 1
        ) +
        scale_x_continuous(
            limits = c(0.5, length(N) + 0.5),
            breaks = function(limits) {
                ticks <- pretty(c(1, length(N)))
                sort(unique(c(1, ticks[ticks >= 1 & ticks <= length(N)])))
            },
            expand = c(0, 0)
        ) +
        scale_y_continuous(
            name = "Count",
            sec.axis = sec_axis(
                ~ . / max_N,
                name = "Mean (p)",
                breaks = seq(0, 1, by = 0.2)
            )
        ) +
        scale_fill_manual(
            values = c(
                "Total (N)" = "salmon",
                "Success (Y)" = "lightblue"
            ),
            name = "Data",
            breaks = c("Total (N)", "Success (Y)"),
            labels = c("Total (N)", "Success (Y)")
        ) +
        scale_color_manual(
            values = c(
                "True p" = "black",
                "Posterior expectation of p" = "steelblue"
            ),
            name = "Mean of the binomial distribution (p)",
        ) +
        labs(
            title = "Simulated Binomial Data with Changepoints",
            x = "Time"
        ) +
        theme_minimal()

    if (!is.na(expected_p[1])) {
        p1 <- p1 +
            geom_line(
                aes(y = expected_p * max_N, color = "Posterior expectation of p"),
                linewidth = 1
            )
    }

    if (length(changepoint) > 0) {
        changepoint_df <- data.frame(
            changepoint = changepoint
        )

        p1 <- p1 +
            geom_vline(
                data = changepoint_df,
                aes(
                    xintercept = changepoint,
                    linetype = "True changepoint"
                ),
                color = "red",
                linewidth = 1,
                key_glyph = "path"
            ) +
            scale_linetype_manual(
                values = c(
                    "True changepoint" = "dashed"
                ),
                name = NULL
            )
    }

    p1
}

make_RL_posterior_plot <- function(
    bocd_RL_posterior,
    changepoint = numeric(0)
) {
    R <- as.matrix(bocd_RL_posterior)
    T <- nrow(R)

    # bocd_binomial() returns a T x (T + 1) matrix:
    # rows:    time t = 1, ..., T
    # columns: RL = 0, ..., T
    if (ncol(R) != T + 1) {
        stop(
            paste0(
                "bocd_RL_posterior must have T rows and ",
                "T + 1 columns: RL = 0, ..., T."
            )
        )
    }

    # Remove the reset-state column, whose probability equals the hazard.
    RL_posterior <- R[, -1, drop = FALSE]

    # RL_posterior is now T x T:
    # rows:    t = 1, ..., T
    # columns: RL = 1, ..., T
    posterior_df <- data.frame(
        time = rep(seq_len(T), each = T),
        run_length = rep(1:T, times = T),
        posterior_probability = as.vector(t(RL_posterior))
    )

    # Remove structurally 0 posterior run length probabilities.
    posterior_df <- posterior_df[
        posterior_df$run_length <= posterior_df$time,
    ]

    p2 <- ggplot(
        posterior_df,
        aes(
            x = time,
            y = run_length,
            fill = posterior_probability
        )
    ) +
        geom_tile() +
        scale_fill_gradient(
            low = "#F2F2EE",
            high = "#334E5C",
            name = "Posterior\nprobability"
        ) +
        labs(
            title = "BOCD Posterior Run Length Probability",
            x = "Time",
            y = expression("Run Length (" ~ r[t] ~ ")")
        ) +
        scale_x_continuous(
            limits = c(0.5, T + 0.5),
            expand = c(0, 0)
        ) +
        scale_y_continuous(
            limits = c(0.5, T + 0.5),
            breaks = function(limits) {
                ticks <- pretty(c(1, T))
                sort(unique(c(1, ticks[ticks >= 1 & ticks <= T])))
            },
            expand = c(0, 0)
        ) +
        theme_minimal()

    if (length(changepoint) > 0) {
        changepoint_df <- data.frame(
            changepoint = changepoint
        )

        p2 <- p2 +
            geom_vline(
                data = changepoint_df,
                aes(xintercept = changepoint),
                color = "red",
                linetype = "dashed",
                linewidth = 1
            )
    }

    p2
}


make_bocd_plot <- function(
    N,
    Y,
    p,
    expected_p,
    bocd_RL_posterior,
    changepoint = numeric(0)
) {
    T <- length(N)

    if (!(length(Y) == T &&
          length(p) == T &&
          length(expected_p) == T)) {
        stop(
            "N, Y, p, and expected_p must have the same length."
        )
    }

    if (nrow(as.matrix(bocd_RL_posterior)) != T) {
        stop(
            paste0(
                "The number of rows in bocd_RL_posterior ",
                "must equal the number of time points."
            )
        )
    }

    data_plot <- make_binomial_plot(
        N = N,
        Y = Y,
        p = p,
        expected_p = expected_p,
        changepoint = changepoint
    ) +
        theme(
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank()
        ) +
        labs(x = NULL)

    posterior_plot <- make_RL_posterior_plot(
        bocd_RL_posterior = bocd_RL_posterior,
        changepoint = changepoint
    )

    data_plot / posterior_plot +
        plot_layout(
            heights = c(1, 1.25),
            guides = "collect"
        ) &
        theme(legend.position = "right")
}
