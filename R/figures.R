# One function per figure, named plot_<thing>().
# All stochastic functions call set.seed(42) internally.
# Themes and palettes are set once here; do not add ad hoc theme() calls elsewhere.

source("R/utils.R")

theme_set(theme_classic(base_size = 12))

# ---- helpers for life-table / Euler-Lotka ----

.read_us_life_table_2020 <- function() {
  readxl::read_xlsx("data/us_life_table_female_2020.xlsx", skip = 2,
    col_names = c("age_range", "qx", "lx", "dx", "Lx", "Tx", "ex")) |>
    filter(!is.na(lx), str_detect(age_range, "^[0-9]")) |>
    mutate(age = as.integer(str_extract(age_range, "^[0-9]+")),
           lx  = as.numeric(lx) / 100000) |>
    select(age, lx)
}

.read_us_asfr_2018 <- function() {
  midpoints <- c("15-19 Years" = 17.5, "20-24 Years" = 22.5,
                 "25-29 Years" = 27.5, "30-34 Years" = 32.5,
                 "35-39 Years" = 37.5, "40-44 Years" = 42.5,
                 "45-49 Years" = 47.5)
  read_csv("data/us_asfr.csv", show_col_types = FALSE) |>
    filter(Year == 2018, `Age Group` %in% names(midpoints)) |>
    mutate(age = midpoints[`Age Group`],
           mx  = `Birth Rate` / 1000 * 0.4886) |>
    select(age, mx)
}

compute_euler_lotka_us <- function() {
  lt   <- .read_us_life_table_2020()
  asfr <- .read_us_asfr_2018()
  lx_i <- approx(lt$age, lt$lx, xout = asfr$age)$y
  R0   <- sum(lx_i * asfr$mx) * 5
  Tg   <- sum(asfr$age * lx_i * asfr$mx) / sum(lx_i * asfr$mx)
  r_approx <- log(R0) / Tg
  el <- function(r) sum(lx_i * asfr$mx * exp(-r * asfr$age)) * 5 - 1
  r_exact <- uniroot(el, c(-0.5, 0.5))$root
  list(R0 = R0, T = Tg, r_approx = r_approx, r_exact = r_exact)
}

fibonacci_seq <- function(n = 36) {
  R <- numeric(n)
  R[1] <- 1
  R[2] <- 1
  for (t in 3:n) R[t] <- R[t - 1] + R[t - 2]
  tibble(t = 1:n, R = R)
}

plot_fibonacci <- function(n = 36) {
  fibonacci_seq(n) |>
    ggplot(aes(t, R)) +
    geom_line() +
    geom_point() +
    scale_x_continuous(breaks = seq(0, n, by = 6)) +
    labs(x = expression(t ~ "(months)"),
         y = expression(R[t] ~ "(pairs of rabbits)"))
}

plot_fibonacci_log <- function(n = 36) {
  fibonacci_seq(n) |>
    ggplot(aes(t, log(R))) +
    geom_line() +
    geom_point() +
    scale_x_continuous(breaks = seq(0, n, by = 6)) +
    labs(x = expression(t ~ "(months)"),
         y = expression(log ~ R[t]))
}

plot_exponential_growth <- function(t_max = 5, N0 = 1) {
  r_vals <- c(-0.5, 0, 0.5)
  cols   <- c("#e74c3c", "#95a5a6", "#27ae60")

  purrr::map_dfr(r_vals, \(r)
    tibble(t     = seq(0, t_max, length.out = 300),
           log_N = log(N0) + r * t,
           r     = factor(r, levels = r_vals,
                          labels = c("r = -1/2", "r = 0", "r = 1/2")))
  ) |>
    ggplot(aes(t, log_N, color = r)) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = setNames(cols, c("r = -1/2", "r = 0", "r = 1/2")),
                       name = NULL) +
    labs(x = expression(t), y = expression(log ~ N(t))) +
    theme(legend.position = c(0.12, 0.78))
}

plot_exponential_growth_linear <- function(t_max = 5, N0 = 1) {
  r_vals <- c(-0.5, 0, 0.5)
  cols   <- c("#e74c3c", "#95a5a6", "#27ae60")

  purrr::map_dfr(r_vals, \(r)
    tibble(t   = seq(0, t_max, length.out = 300),
           N   = N0 * exp(r * t),
           r   = factor(r, levels = r_vals,
                        labels = c("r = -1/2", "r = 0", "r = 1/2")))
  ) |>
    ggplot(aes(t, N, color = r)) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = setNames(cols, c("r = -1/2", "r = 0", "r = 1/2")),
                       name = NULL) +
    labs(x = expression(t), y = expression(N(t))) +
    theme(legend.position = c(0.88, 0.65))
}

plot_us_lx <- function() {
  .read_us_life_table_2020() |>
    ggplot(aes(age, lx)) +
    geom_line(color = "#2980b9", linewidth = 0.9) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Age (years)", y = expression(l[x]),
         caption = "US females, 2020 (CDC NVSR 71-01)")
}

plot_us_mx <- function() {
  .read_us_asfr_2018() |>
    ggplot(aes(age, mx)) +
    geom_col(fill = "#e67e22", width = 4.5) +
    scale_x_continuous(breaks = seq(15, 50, by = 5), limits = c(12, 52)) +
    labs(x = "Age (years)",
         y = expression(m[x] ~ "(female births · female"^{-1} ~ "· yr"^{-1} * ")"),
         caption = "US females, 2018 (CDC NCHS)")
}

plot_logistic_map_bif <- function(n_r = 600, n_burn = 500, n_keep = 120) {
  r_vals <- seq(1, 4, length.out = n_r)
  purrr::map_dfr(seq_len(n_r), function(idx) {
    r <- r_vals[idx]; N <- 0.5
    for (j in seq_len(n_burn)) N <- r * N * (1 - N)
    Ns <- numeric(n_keep)
    for (j in seq_len(n_keep)) { N <- r * N * (1 - N); Ns[j] <- N }
    tibble(r = r, N = Ns)
  }) |>
    ggplot(aes(r, N)) +
    geom_point(size = 0.05, alpha = 0.25, color = "#555555") +
    scale_x_continuous(breaks = 1:4) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "r", y = expression(N[t] ~ "(attractor)"))
}

plot_logistic_ts_facet <- function(r_show = c(2.0, 3.2, 3.5, 3.9), n_ts = 60) {
  purrr::map_dfr(r_show, function(r) {
    Ns <- numeric(n_ts + 1L); Ns[1L] <- 0.5
    for (t in seq_len(n_ts)) Ns[t + 1L] <- r * Ns[t] * (1 - Ns[t])
    tibble(label = sprintf("r = %.1f", r), t = 0:n_ts, N = Ns)
  }) |>
    mutate(label = factor(label, levels = sprintf("r = %.1f", r_show))) |>
    ggplot(aes(t, N)) +
    geom_line(color = "#2980b9", linewidth = 0.6) +
    geom_point(size = 0.4, color = "#2980b9") +
    facet_wrap(~label, nrow = 1) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "t", y = expression(N[t]))
}

plot_iceman_c14 <- function() {
  meas <- tribble(
    ~lab,                ~material, ~c14_age, ~sigma,
    "Oxford (tissue)",   "tissue",    4500,    30,
    "Oxford (bone)",     "bone",      4580,    30,
    "ETH-8345 (tissue)", "tissue",    4555,    35,
    "ETH-8342 (bone)",   "bone",      4560,    65,
    "ETH-8345-3 (grass)","grass",     4535,    60,
    "Uppsala Ua-2373",   "grass",     4612,    51,
    "Uppsala Ua-2374",   "grass",     4343,   100,
    "Paris GifA",        "grass",     4452,   148,
    "Krueger/Oxford",    "grass",     4555,    48
  ) |>
    mutate(lab = factor(lab, levels = rev(lab)))

  wt_mean <- 4546; wt_sd <- 17

  ggplot(meas, aes(y = lab, x = c14_age)) +
    annotate("rect", xmin = wt_mean - 2*wt_sd, xmax = wt_mean + 2*wt_sd,
             ymin = -Inf, ymax = Inf, alpha = 0.15, fill = "#2980b9") +
    geom_vline(xintercept = wt_mean, color = "#2980b9", linetype = "dashed") +
    geom_errorbarh(aes(xmin = c14_age - 2*sigma, xmax = c14_age + 2*sigma),
                   height = 0.3, color = "grey40") +
    geom_point(aes(shape = material), size = 3) +
    scale_shape_manual(values = c(tissue = 16, bone = 15, grass = 17), name = NULL) +
    labs(x = expression(""^14*"C age (yr BP)"), y = NULL) +
    theme(legend.position = "bottom")
}

plot_human_population <- function() {
  breaks_yr <- c(-10000, -5000, 0, 2000)
  labels_yr  <- c("10000 BCE", "5000 BCE", "1 CE", "2000 CE")

  read_csv("data/owid_world_population.csv", show_col_types = FALSE) |>
    filter(Entity == "World") |>
    ggplot(aes(Year, Population)) +
    geom_line(linewidth = 0.8, color = "#2980b9") +
    scale_x_continuous(breaks = breaks_yr, labels = labels_yr) +
    scale_y_log10(
      labels = \(x) dplyr::case_when(
        x >= 1e9 ~ paste0(x / 1e9, "B"),
        x >= 1e6 ~ paste0(x / 1e6, "M"),
        TRUE     ~ scales::comma(x)
      )
    ) +
    labs(x = NULL, y = "World population (log scale)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

plot_sir_diagram <- function() {
  bw <- 1.4; bh <- 1.0; ay <- 2.0
  xs <- c(1.0, 4.5, 8.0)
  ggplot() +
    annotate("rect", xmin=xs[1]-bw/2, xmax=xs[1]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[1], y=ay, label="S", size=7, fontface="bold") +
    annotate("rect", xmin=xs[2]-bw/2, xmax=xs[2]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[2], y=ay, label="I", size=7, fontface="bold") +
    annotate("rect", xmin=xs[3]-bw/2, xmax=xs[3]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[3], y=ay, label="R", size=7, fontface="bold") +
    annotate("segment",
             x=xs[1]+bw/2, xend=xs[2]-bw/2, y=ay, yend=ay,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=(xs[1]+xs[2])/2, y=ay+0.42, label="β S I", size=4) +
    annotate("segment",
             x=xs[2]+bw/2, xend=xs[3]-bw/2, y=ay, yend=ay,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=(xs[2]+xs[3])/2, y=ay+0.42, label="γ I", size=4) +
    coord_cartesian(xlim=c(-0.2, 9.2), ylim=c(0.8, 3.2)) +
    theme_void()
}

plot_sir_demography_diagram <- function() {
  bw <- 1.4; bh <- 1.0; ay <- 2.0; dlen <- 0.85
  xs <- c(1.0, 4.5, 8.0)
  ggplot() +
    annotate("segment",
             x=-0.2, xend=xs[1]-bw/2, y=ay, yend=ay,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=-0.1, y=ay+0.42, label="Λ", size=4, hjust=0) +
    annotate("rect", xmin=xs[1]-bw/2, xmax=xs[1]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[1], y=ay, label="S", size=7, fontface="bold") +
    annotate("rect", xmin=xs[2]-bw/2, xmax=xs[2]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[2], y=ay, label="I", size=7, fontface="bold") +
    annotate("rect", xmin=xs[3]-bw/2, xmax=xs[3]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[3], y=ay, label="R", size=7, fontface="bold") +
    annotate("segment",
             x=xs[1]+bw/2, xend=xs[2]-bw/2, y=ay, yend=ay,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=(xs[1]+xs[2])/2, y=ay+0.42, label="β S I", size=4) +
    annotate("segment",
             x=xs[2]+bw/2, xend=xs[3]-bw/2, y=ay, yend=ay,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=(xs[2]+xs[3])/2, y=ay+0.42, label="γ I", size=4) +
    annotate("segment", x=xs[1], xend=xs[1], y=ay-bh/2, yend=ay-bh/2-dlen,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=xs[1]+0.3, y=ay-bh/2-dlen/2, label="μ S", size=3.8, hjust=0) +
    annotate("segment", x=xs[2], xend=xs[2], y=ay-bh/2, yend=ay-bh/2-dlen,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=xs[2]+0.3, y=ay-bh/2-dlen/2, label="μ I", size=3.8, hjust=0) +
    annotate("segment", x=xs[3], xend=xs[3], y=ay-bh/2, yend=ay-bh/2-dlen,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=xs[3]+0.3, y=ay-bh/2-dlen/2, label="μ R", size=3.8, hjust=0) +
    coord_cartesian(xlim=c(-0.5, 9.5), ylim=c(0.0, 3.2)) +
    theme_void()
}

plot_sis_diagram <- function() {
  bw <- 1.6; bh <- 1.0; ay <- 2.0; off <- 0.22
  xs <- c(2.0, 7.0)
  mid <- (xs[1] + xs[2]) / 2
  ggplot() +
    annotate("rect", xmin=xs[1]-bw/2, xmax=xs[1]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[1], y=ay, label="S", size=7, fontface="bold") +
    annotate("rect", xmin=xs[2]-bw/2, xmax=xs[2]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[2], y=ay, label="I", size=7, fontface="bold") +
    annotate("segment",
             x=xs[1]+bw/2, xend=xs[2]-bw/2, y=ay+off, yend=ay+off,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=mid, y=ay+off+0.38, label="β S I", size=4) +
    annotate("segment",
             x=xs[2]-bw/2, xend=xs[1]+bw/2, y=ay-off, yend=ay-off,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=mid, y=ay-off-0.38, label="γ I", size=4) +
    coord_cartesian(xlim=c(0.5, 8.5), ylim=c(0.8, 3.2)) +
    theme_void()
}

plot_seir_diagram <- function() {
  bw <- 1.2; bh <- 1.0; ay <- 1.8
  xs <- c(1.0, 3.5, 6.0, 8.5)
  ggplot() +
    annotate("rect", xmin=xs[1]-bw/2, xmax=xs[1]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[1], y=ay, label="S", size=6, fontface="bold") +
    annotate("rect", xmin=xs[2]-bw/2, xmax=xs[2]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[2], y=ay, label="E", size=6, fontface="bold") +
    annotate("rect", xmin=xs[3]-bw/2, xmax=xs[3]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[3], y=ay, label="I", size=6, fontface="bold") +
    annotate("rect", xmin=xs[4]-bw/2, xmax=xs[4]+bw/2, ymin=ay-bh/2, ymax=ay+bh/2,
             fill="#ecf0f1", color="black", linewidth=0.6) +
    annotate("text", x=xs[4], y=ay, label="R", size=6, fontface="bold") +
    annotate("segment",
             x=xs[1]+bw/2, xend=xs[2]-bw/2, y=ay, yend=ay,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=(xs[1]+xs[2])/2, y=ay+0.4, label="β S I", size=3.5) +
    annotate("segment",
             x=xs[2]+bw/2, xend=xs[3]-bw/2, y=ay, yend=ay,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=(xs[2]+xs[3])/2, y=ay+0.4, label="σ E", size=3.5) +
    annotate("segment",
             x=xs[3]+bw/2, xend=xs[4]-bw/2, y=ay, yend=ay,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=(xs[3]+xs[4])/2, y=ay+0.4, label="γ I", size=3.5) +
    annotate("curve",
             x=xs[4], xend=xs[1], y=ay+bh/2, yend=ay+bh/2,
             curvature=0.4,
             arrow=arrow(length=unit(0.12,"in")), linewidth=0.7) +
    annotate("text", x=(xs[1]+xs[4])/2, y=ay+bh/2+1.0, label="δ R", size=3.5) +
    coord_cartesian(xlim=c(0, 9.5), ylim=c(0.6, 3.8)) +
    theme_void()
}

.sir_dynamics_grid <- function(
    beta = 2, gamma = 1, I0 = 0.01,
    t_max = 20, dt = 0.05, store = 5L,
    n_vf = 13, arr_s = 0.035, arr_i = 0.012
) {
  rk4 <- function(S0) {
    n  <- as.integer(t_max / dt)
    Sv <- Iv <- Rv <- numeric(n + 1L)
    Sv[1] <- S0; Iv[1] <- I0; Rv[1] <- 1 - S0 - I0
    dv <- function(s, i) c(-beta*s*i, beta*s*i - gamma*i, gamma*i)
    for (k in seq_len(n)) {
      y  <- c(Sv[k], Iv[k], Rv[k])
      k1 <- dv(y[1], y[2])
      k2 <- dv((y + dt/2*k1)[1], (y + dt/2*k1)[2])
      k3 <- dv((y + dt/2*k2)[1], (y + dt/2*k2)[2])
      k4 <- dv((y + dt*k3)[1],   (y + dt*k3)[2])
      yn  <- pmax(y + dt/6*(k1 + 2*k2 + 2*k3 + k4), 0)
      Sv[k+1] <- yn[1]; Iv[k+1] <- yn[2]; Rv[k+1] <- yn[3]
    }
    idx <- seq(1L, n + 1L, by = store)
    data.frame(t = seq(0, t_max, by = dt)[idx],
               S = Sv[idx], I = Iv[idx], R = Rv[idx])
  }

  S0_vals <- seq(0.01, 0.99, by = 0.01)
  traj <- do.call(rbind, lapply(seq_along(S0_vals), function(i) {
    cbind(i = i, rk4(S0_vals[i]))
  }))

  # Normalize arrows accounting for the panel's aspect ratio:
  # width=360 px, x in [0,1]; height=290 px, y in [0,0.3].
  # arr_s/arr_i chosen so all arrow directions render ~12 px long.
  vf_S <- seq(0.05, 0.95, length.out = n_vf)
  vf_I <- seq(0.01, 0.27, length.out = n_vf)
  vfield <- do.call(rbind, Filter(Negate(is.null), lapply(vf_S, function(Sv) {
    do.call(rbind, Filter(Negate(is.null), lapply(vf_I, function(Iv) {
      if (Sv + Iv > 0.99) return(NULL)
      dS <- -beta * Sv * Iv
      dI <-  beta * Sv * Iv - gamma * Iv
      len <- sqrt(dS^2 + dI^2)
      data.frame(S = Sv, I = Iv,
                 S2 = Sv + dS/len * arr_s,
                 I2 = Iv + dI/len * arr_i)
    })))
  })))

  list(traj = traj, vfield = vfield)
}

plot_sir_final_size <- function(R0_max = 5) {
  final_z <- function(R0) {
    if (R0 <= 1) return(0)
    uniroot(function(z) z - 1 + exp(-R0 * z), c(1e-8, 1 - 1e-8))$root
  }
  R0_vals <- seq(0.5, R0_max, length.out = 400)
  tibble(R0 = R0_vals,
         Exact = vapply(R0_vals, final_z, numeric(1)),
         `Near threshold` = ifelse(R0_vals > 1, 2 * (R0_vals - 1) / R0_vals^2, NA),
         `Large R0` = ifelse(R0_vals > 1, 1 - exp(-R0_vals), NA)) |>
    pivot_longer(-R0, names_to = "curve", values_to = "z") |>
    mutate(curve = factor(curve, levels = c("Exact", "Near threshold", "Large R0"),
                          labels = c("Exact", "Near threshold", "Large R0"))) |>
    ggplot(aes(R0, z, color = curve, linetype = curve, linewidth = curve)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "#e74c3c",
               linewidth = 0.7) +
    geom_line(na.rm = TRUE) +
    scale_color_manual(values = c(Exact = "#2980b9", `Near threshold` = "#e67e22",
                                  `Large R0` = "#27ae60"), name = NULL) +
    scale_linetype_manual(values = c(Exact = "solid", `Near threshold` = "dashed",
                                     `Large R0` = "dashed"), name = NULL) +
    scale_linewidth_manual(values = c(Exact = 0.9, `Near threshold` = 0.7,
                                      `Large R0` = 0.7), name = NULL) +
    scale_x_continuous(breaks = 1:R0_max) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) +
    labs(x = "Basic reproduction number", y = "Final attack rate") +
    theme(legend.position = "bottom")
}

plot_sir_dynamics_static <- function(
    S0_show = c(0.25, 0.65, 0.95),
    beta = 2, gamma = 1, I0 = 0.01,
    t_max = 20, dt = 0.05
) {
  sir_ode <- function(S0) {
    n  <- as.integer(t_max / dt)
    Sv <- Iv <- Rv <- numeric(n + 1L)
    Sv[1] <- S0; Iv[1] <- I0; Rv[1] <- 1 - S0 - I0
    dv <- function(s, i) c(-beta*s*i, beta*s*i - gamma*i, gamma*i)
    for (k in seq_len(n)) {
      y  <- c(Sv[k], Iv[k], Rv[k])
      k1 <- dv(y[1], y[2])
      k2 <- dv((y + dt/2*k1)[1], (y + dt/2*k1)[2])
      k3 <- dv((y + dt/2*k2)[1], (y + dt/2*k2)[2])
      k4 <- dv((y + dt*k3)[1],   (y + dt*k3)[2])
      yn  <- pmax(y + dt/6*(k1 + 2*k2 + 2*k3 + k4), 0)
      Sv[k+1] <- yn[1]; Iv[k+1] <- yn[2]; Rv[k+1] <- yn[3]
    }
    data.frame(t = seq(0, t_max, by = dt), S = Sv, I = Iv, R = Rv)
  }

  purrr::map_dfr(S0_show, function(S0) {
    sir_ode(S0) |>
      pivot_longer(c(S, I, R), names_to = "compartment", values_to = "value") |>
      mutate(S0_label = paste0("S[0] == ", S0))
  }) |>
    mutate(
      S0_label    = factor(S0_label, levels = paste0("S[0] == ", sort(S0_show))),
      compartment = factor(compartment, levels = c("S", "I", "R"))
    ) |>
    ggplot(aes(t, value, color = compartment)) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~S0_label, nrow = 1, labeller = label_parsed) +
    scale_color_manual(
      values = c(S = "#2980b9", I = "#e74c3c", R = "#27ae60"),
      name = NULL
    ) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = expression(t), y = "Proportion") +
    theme(legend.position = "bottom")
}

plot_births_by_day <- function() {
  holidays <- tribble(
    ~month, ~dom, ~label,
    1,  1,  "New Year's Day",
    7,  4,  "Independence Day",
    12, 25, "Christmas Day",
    12, 31, "New Year's Eve"
  ) |>
    mutate(date = as.Date(sprintf("2001-%02d-%02d", month, dom)),
           doy  = as.integer(format(date, "%j")))

  read_csv("data/US_births_2000-2014_SSA.csv", show_col_types = FALSE) |>
    filter(!(month == 2 & date_of_month == 29)) |>
    group_by(month, date_of_month) |>
    summarise(avg = mean(births), .groups = "drop") |>
    mutate(date = as.Date(sprintf("2001-%02d-%02d", month, date_of_month)),
           doy  = as.integer(format(date, "%j"))) |>
    ggplot(aes(doy, avg)) +
    geom_line(color = "grey60", linewidth = 0.4) +
    geom_point(data = \(d) semi_join(d, holidays, by = "doy"),
               color = "#c0392b", size = 2) +
    geom_text(data = \(d) semi_join(d, holidays, by = "doy") |>
                left_join(holidays |> select(doy, label), by = "doy"),
              aes(label = label), vjust = -0.7, size = 2.8,
              color = "#c0392b", hjust = 0.5) +
    scale_x_continuous(
      breaks = c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335),
      labels = month.abb
    ) +
    labs(x = NULL, y = "Average births per day")
}

plot_us_measles <- function() {
  d <- read_csv("data/us_measles_cases.csv", show_col_types = FALSE)
  events <- tribble(
    ~year, ~label,                ~y,  ~hjust,
    1963, "Vaccine licensed",       12,  0,
    2000, "Elimination declared",   3e6, 1
  )

  ggplot(d, aes(year, cases)) +
    geom_vline(data = events, aes(xintercept = year),
               linetype = "dashed", color = "grey50") +
    geom_text(data = events, aes(x = year, y = y, label = label, hjust = hjust),
              angle = 90, vjust = -0.4, size = 3, color = "grey30",
              inherit.aes = FALSE) +
    geom_line(color = "#2980b9", linewidth = 0.6) +
    geom_point(data = \(x) filter(x, year < 2026), size = 0.8, color = "#2980b9") +
    geom_point(data = \(x) filter(x, year == 2026), shape = 21, size = 2,
               fill = "white", color = "#e74c3c", stroke = 1) +
    scale_y_log10(labels = scales::comma, limits = c(10, 3e6)) +
    labs(x = NULL, y = "Reported measles cases (log scale)")
}

plot_us_kindergarten_mmr <- function() {
  labs_m <- c(mmr = "Kindergartners with MMR (%)",
              any_exemption = "Kindergartners with any exemption (%)")

  read_csv("data/us_kindergarten_mmr.csv", show_col_types = FALSE) |>
    mutate(year = as.integer(substr(school_year, 1, 4)) + 1) |>
    pivot_longer(c(mmr, any_exemption), names_to = "measure", values_to = "pct") |>
    mutate(measure = factor(labs_m[measure], levels = labs_m)) |>
    ggplot(aes(year, pct)) +
    geom_hline(data = tibble(measure = factor(labs_m[["mmr"]], levels = labs_m)),
               aes(yintercept = 95), linetype = "dashed", color = "grey50") +
    geom_line(color = "#2980b9", linewidth = 0.6) +
    geom_point(size = 1.2, color = "#2980b9") +
    facet_wrap(~measure, nrow = 1, scales = "free_y") +
    labs(x = "End of school year", y = NULL)
}

plot_smallpox_cases <- function() {
  events <- tribble(
    ~year, ~label,
    1967,  "Intensified eradication programme",
    1977,  "Last natural case"
  )

  read_csv("data/world_smallpox_cases.csv", show_col_types = FALSE) |>
    ggplot(aes(year, cases)) +
    geom_vline(data = events, aes(xintercept = year),
               linetype = "dashed", color = "grey50") +
    geom_text(data = events, aes(x = year, y = 6.5e5, label = label),
              angle = 90, hjust = 1, vjust = -0.4, size = 3, color = "grey30",
              inherit.aes = FALSE) +
    geom_line(color = "#2980b9", linewidth = 0.6) +
    geom_point(size = 0.8, color = "#2980b9") +
    scale_y_continuous(labels = scales::comma, limits = c(0, 6.5e5)) +
    labs(x = NULL, y = "Reported smallpox cases")
}

plot_wild_polio_cases <- function() {
  read_csv("data/world_wild_polio_cases.csv", show_col_types = FALSE) |>
    ggplot(aes(year, cases)) +
    geom_vline(xintercept = 1988, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1988, y = 1.5, label = "Global eradication resolution",
             angle = 90, hjust = 0, vjust = -0.4, size = 3, color = "grey30") +
    geom_line(color = "#2980b9", linewidth = 0.6) +
    geom_point(size = 0.8, color = "#2980b9") +
    scale_y_log10(labels = scales::comma, limits = c(1, 1e5)) +
    labs(x = NULL, y = "Reported wild poliovirus cases (log scale)")
}

plot_vaccination_final_size <- function(R0_vals = c(2, 5, 15)) {
  final_infected <- function(R0, p) {
    S0 <- 1 - p
    if (R0 * S0 <= 1) return(0)
    S_inf <- uniroot(function(s) s - S0 * exp(-R0 * (S0 - s)),
                     c(1e-9, 1 / R0 - 1e-9))$root
    S0 - S_inf
  }
  grid <- expand.grid(R0 = R0_vals, p = seq(0, 1, by = 0.005))
  grid$z <- mapply(final_infected, grid$R0, grid$p)
  grid$R0 <- factor(grid$R0, levels = R0_vals)
  pc <- tibble(R0 = factor(R0_vals, levels = R0_vals), pc = 1 - 1 / R0_vals)

  ggplot(grid, aes(p, z, color = R0)) +
    geom_vline(data = pc, aes(xintercept = pc, color = R0),
               linetype = "dashed", linewidth = 0.5, show.legend = FALSE) +
    geom_line(linewidth = 0.9) +
    scale_color_manual(values = c("#27ae60", "#e67e22", "#e74c3c"),
                       name = "Basic reproduction number") +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(x = "Fraction of the population immunized before the epidemic",
         y = "Fraction ever infected") +
    theme(legend.position = "bottom")
}

# ---- projection matrices: loggerhead sea turtles ----

# Stage-structured matrix for loggerheads (stages: eggs/hatchlings, small juveniles,
# large juveniles, subadults, adults). Defaults are the baseline; arguments let us
# modify the survival of eggs/hatchlings (g1) and of large juveniles (s3 stay, g3 grow).
loggerhead_matrix <- function(g1 = 0.675, s3 = 0.657, g3 = 0.019) {
  A <- matrix(0, 5, 5)
  A[1, 4] <- 4.665
  A[1, 5] <- 61.896
  A[2, 1] <- g1
  A[2, 2] <- 0.703
  A[3, 2] <- 0.047
  A[3, 3] <- s3
  A[4, 3] <- g3
  A[4, 4] <- 0.682
  A[5, 4] <- 0.061
  A[5, 5] <- 0.8091
  A
}

# dominant eigenvalue (lambda) and normalized right eigenvector (stable distribution)
dominant_eigen <- function(A) {
  e <- eigen(A)
  i <- which.max(Re(e$values))
  v <- Re(e$vectors[, i])
  list(lambda = Re(e$values[i]), w = v / sum(v))
}

plot_loggerhead_policies <- function() {
  tibble(
    scenario = factor(c("Baseline", "Protect nests", "Turtle excluder devices"),
                      levels = c("Baseline", "Protect nests", "Turtle excluder devices")),
    lambda = c(dominant_eigen(loggerhead_matrix())$lambda,
               dominant_eigen(loggerhead_matrix(g1 = 0.975))$lambda,
               dominant_eigen(loggerhead_matrix(s3 = 0.857, g3 = 0.110))$lambda)
  ) |>
    ggplot(aes(scenario, lambda)) +
    geom_col(fill = "#2980b9", width = 0.6) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    geom_text(aes(label = sprintf("%.3f", lambda)), vjust = -0.5) +
    scale_y_continuous(limits = c(0, 1.25)) +
    labs(x = NULL, y = expression(lambda))
}

plot_sad_convergence <- function(n_steps = 40) {
  A <- loggerhead_matrix()
  starts <- list("Mostly eggs/hatchlings" = c(1000, 10, 1, 1, 1),
                 "Mostly adults"          = c(1, 1, 1, 10, 1000))
  stages <- c("Eggs/hatchlings", "Small juv.", "Large juv.", "Subadults", "Adults")
  purrr::imap_dfr(starts, \(n0, nm) {
    n <- n0
    out <- vector("list", n_steps + 1)
    out[[1]] <- tibble(t = 0, stage = stages, p = n / sum(n))
    for (t in 1:n_steps) {
      n <- as.vector(A %*% n)
      out[[t + 1]] <- tibble(t = t, stage = stages, p = n / sum(n))
    }
    bind_rows(out) |> mutate(start = nm)
  }) |>
    mutate(stage = factor(stage, levels = stages)) |>
    ggplot(aes(t, p, color = stage)) +
    geom_line(linewidth = 0.9) +
    facet_wrap(~ start) +
    labs(x = "Year", y = "Proportion of the population", color = NULL)
}

# ---- population pyramids ----

plot_pyramids <- function() {
  read_csv("data/un_wpp2024_pyramids.csv", show_col_types = FALSE) |>
    mutate(country = factor(country, levels = c("Niger", "India", "Japan"))) |>
    group_by(country) |>
    mutate(Male = -male / sum(male + female) * 100,
           Female = female / sum(male + female) * 100) |>
    ungroup() |>
    select(country, age_start, Male, Female) |>
    pivot_longer(c(Male, Female), names_to = "sex", values_to = "pct") |>
    mutate(sex = factor(sex, levels = c("Male", "Female"))) |>
    ggplot(aes(pct, factor(age_start), fill = sex)) +
    geom_col(width = 0.9) +
    facet_wrap(~ country) +
    scale_x_continuous(labels = abs) +
    scale_y_discrete(labels = \(x) paste0(x, "-", as.integer(x) + 4)) +
    scale_fill_manual(values = c(Male = "#2980b9", Female = "#e67e22"), name = NULL) +
    labs(x = "Percentage of the population", y = "Age group (years)")
}

# ---- logistic growth ----

plot_dd_birth_death <- function(b = 1, d = 0.2, a = 0.008, c = 0.002) {
  K <- (b - d) / (a + c)
  tibble(N = seq(0, 1.3 * K, length.out = 200)) |>
    mutate(Births = b - a * N, Deaths = d + c * N) |>
    pivot_longer(c(Births, Deaths), names_to = "rate", values_to = "value") |>
    ggplot(aes(N, value, color = rate)) +
    geom_line(linewidth = 1) +
    geom_vline(xintercept = K, linetype = "dashed") +
    annotate("text", x = K, y = 0, label = "K", hjust = -0.5, vjust = -0.5) +
    scale_color_manual(values = c(Births = "#27ae60", Deaths = "#e74c3c"), name = NULL) +
    labs(x = "Population density N", y = "Per-capita rate")
}

plot_logistic_percapita <- function(r = 1, K = 100) {
  tibble(N = seq(0, 1.2 * K, length.out = 200)) |>
    mutate(logistic = r * (1 - N / K)) |>
    ggplot(aes(N, logistic)) +
    geom_hline(yintercept = r, linetype = "dashed", color = "#95a5a6") +
    geom_hline(yintercept = 0) +
    geom_line(color = "#2980b9", linewidth = 1) +
    geom_vline(xintercept = K, color = "#e74c3c") +
    annotate("text", x = 0.02 * K, y = r, label = "exponential", vjust = -0.6, hjust = 0,
             color = "#7f8c8d") +
    labs(x = "Population density N", y = expression(frac(1, N) ~ frac(dN, dt)))
}

plot_logistic_dndt <- function(r = 1, K = 100) {
  curve <- tibble(N = seq(0, 1.1 * K, length.out = 300)) |>
    mutate(dN = r * N * (1 - N / K))
  arrows <- tibble(x = c(0.12, 0.62, 1.04) * K, xend = c(0.28, 0.82, 0.92) * K)
  ggplot(curve, aes(N, dN)) +
    geom_hline(yintercept = 0) +
    geom_line(color = "#2980b9", linewidth = 1) +
    geom_segment(data = arrows, aes(x = x, xend = xend, y = 0, yend = 0),
                 inherit.aes = FALSE, linewidth = 1,
                 arrow = arrow(length = unit(0.15, "inches"))) +
    geom_point(data = tibble(N = c(0, K), dN = 0, stable = c("unstable", "stable")),
               aes(fill = stable), shape = 21, size = 4, color = "black") +
    scale_fill_manual(values = c(unstable = "white", stable = "black"), name = NULL) +
    labs(x = "Population density N", y = expression(dN / dt))
}

plot_logistic_trajectories <- function(r = 0.5, K = 100, N0 = c(0.1, 150), t_max = 30) {
  purrr::map_dfr(N0, \(n0)
    tibble(t = seq(0, t_max, length.out = 300),
           N = K / (1 + (K - n0) / n0 * exp(-r * t)),
           N0 = factor(n0))
  ) |>
    ggplot(aes(t, N, color = N0)) +
    geom_hline(yintercept = K, linetype = "dashed") +
    geom_line(linewidth = 1) +
    scale_color_manual(values = c("#27ae60", "#e67e22"),
                       labels = paste("N0 =", N0), name = NULL) +
    labs(x = "Time t", y = "Population density N(t)")
}

# ---- predator-prey ----

.rk4_path <- function(f, y0, t_max, dt = 0.01, store = 1L) {
  n <- as.integer(round(t_max / dt))
  y <- matrix(0, n + 1L, length(y0))
  y[1, ] <- y0
  for (k in seq_len(n)) {
    yk <- y[k, ]
    k1 <- f(yk)
    k2 <- f(yk + dt / 2 * k1)
    k3 <- f(yk + dt / 2 * k2)
    k4 <- f(yk + dt * k3)
    y[k + 1L, ] <- pmax(yk + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0)
  }
  idx <- seq(1L, n + 1L, by = store)
  cbind(t = (idx - 1L) * dt, y[idx, , drop = FALSE])
}

.lv_pars <- list(rho = 1, alpha = 0.5, delta = 0.75, beta = 0.25)

.lv_path <- function(x0, t_max, dt = 0.005, store = 4L, p = .lv_pars) {
  f <- function(x) c(p$rho * x[1] - p$alpha * x[1] * x[2],
                     -p$delta * x[2] + p$beta * x[1] * x[2])
  out <- .rk4_path(f, x0, t_max, dt, store)
  colnames(out) <- c("t", "x1", "x2")
  as_tibble(out)
}

.lv_arrows <- function(p = .lv_pars, x1_max = 6, x2_max = 4, n = 12, len = 0.035) {
  expand_grid(x1 = seq(x1_max / n, x1_max, length.out = n),
              x2 = seq(x2_max / n, x2_max, length.out = n)) |>
    mutate(dx1 = p$rho * x1 - p$alpha * x1 * x2,
           dx2 = -p$delta * x2 + p$beta * x1 * x2,
           nrm = sqrt((dx1 / x1_max)^2 + (dx2 / x2_max)^2),
           x1end = x1 + len * x1_max * dx1 / x1_max / nrm,
           x2end = x2 + len * x2_max * dx2 / x2_max / nrm)
}

plot_lv_timeseries <- function(x0 = c(1, 1), t_max = 40, p = .lv_pars) {
  xs <- c(p$delta / p$beta, p$rho / p$alpha)
  .lv_path(x0, t_max, p = p) |>
    pivot_longer(c(x1, x2), names_to = "pop", values_to = "density") |>
    mutate(pop = recode(pop, x1 = "Prey", x2 = "Predator")) |>
    ggplot(aes(t, density, color = pop)) +
    geom_hline(yintercept = xs[1], linetype = "dotted", color = "#e74c3c") +
    geom_hline(yintercept = xs[2], linetype = "dotted", color = "#2980b9") +
    geom_line(linewidth = 0.9) +
    scale_color_manual(values = c(Prey = "#e74c3c", Predator = "#2980b9"), name = NULL) +
    labs(x = "Time t", y = "Population density") +
    theme(legend.position = "bottom")
}

plot_lv_isoclines <- function(p = .lv_pars, x1_max = 6, x2_max = 4) {
  xs <- c(p$delta / p$beta, p$rho / p$alpha)
  ggplot() +
    geom_segment(data = .lv_arrows(p, x1_max, x2_max),
                 aes(x1, x2, xend = x1end, yend = x2end), color = "#95a5a6",
                 arrow = arrow(length = unit(0.07, "inches"))) +
    geom_hline(yintercept = xs[2], color = "#e74c3c", linewidth = 1) +
    geom_vline(xintercept = xs[1], color = "#2980b9", linewidth = 1) +
    annotate("point", x = xs[1], y = xs[2], size = 3) +
    annotate("text", x = x1_max, y = xs[2], hjust = 1, vjust = -0.6, color = "#e74c3c",
             label = "prey isocline") +
    annotate("text", x = xs[1], y = x2_max, hjust = -0.05, vjust = 1, color = "#2980b9",
             label = "predator isocline") +
    coord_cartesian(xlim = c(0, x1_max), ylim = c(0, x2_max)) +
    labs(x = "Prey density x", y = "Predator density y")
}

plot_lv_phase <- function(x0 = list(c(3.5, 2.3), c(2, 1.5), c(1, 1), c(0.5, 0.6)),
                          t_max = 40, p = .lv_pars) {
  xs <- c(p$delta / p$beta, p$rho / p$alpha)
  paths <- purrr::imap_dfr(x0, \(x, i) mutate(.lv_path(x, t_max, p = p), orbit = factor(i)))
  ggplot(paths, aes(x1, x2, group = orbit, linetype = orbit)) +
    geom_hline(yintercept = xs[2], color = "#e74c3c", linewidth = 0.4) +
    geom_vline(xintercept = xs[1], color = "#2980b9", linewidth = 0.4) +
    geom_path(linewidth = 0.8) +
    annotate("point", x = xs[1], y = xs[2], size = 3) +
    scale_linetype_manual(values = c("solid", "dashed", "dotdash", "twodash"), guide = "none") +
    labs(x = "Prey density x", y = "Predator density y")
}

plot_lynx_cycle <- function() {
  tibble(year = 1821:1934, lynx = as.numeric(datasets::lynx)) |>
    ggplot(aes(year, lynx)) +
    geom_line(color = "#2980b9", linewidth = 0.7) +
    labs(x = "Year", y = "Lynx pelts recorded per year")
}

plot_functional_responses <- function(a = 2, h = 0.5, V_max = 5) {
  tibble(V = seq(0, V_max, length.out = 300)) |>
    mutate(`Type I` = a * V, `Type II` = a * V / (1 + a * h * V)) |>
    pivot_longer(-V, names_to = "type", values_to = "rate") |>
    ggplot(aes(V, rate, color = type)) +
    geom_hline(yintercept = 1 / h, linetype = "dashed", color = "#7f8c8d") +
    annotate("segment", x = 1 / (a * h), xend = 1 / (a * h), y = 0, yend = 1 / (2 * h),
             linetype = "dotted", color = "#7f8c8d") +
    annotate("segment", x = 0, xend = 1 / (a * h), y = 1 / (2 * h), yend = 1 / (2 * h),
             linetype = "dotted", color = "#7f8c8d") +
    geom_line(linewidth = 1) +
    annotate("text", x = V_max, y = 1 / h, label = "1/h", vjust = -0.5, hjust = 1) +
    annotate("text", x = 1 / (a * h), y = 0, label = "1/(ah)", vjust = -0.6, hjust = -0.1) +
    scale_color_manual(values = c(`Type I` = "#e67e22", `Type II` = "#2980b9"), name = NULL) +
    coord_cartesian(ylim = c(0, 2.6)) +
    labs(x = "Prey density x", y = "Feeding rate") +
    theme(legend.position = "bottom")
}

.rm_pars <- list(r = 1, a = 5, h = 0.2, e = 0.5, m = 0.25)

.rm_prey_isocline <- function(N, K, p = .rm_pars) p$r * (K - N) * (1 + p$a * p$h * N) / (p$a * K)
.rm_pred_isocline <- function(p = .rm_pars) p$m / (p$a * (p$e - p$h * p$m))

.rm_path <- function(K, y0 = c(0.3, 0.1), t_max = 250, dt = 0.02, store = 5L, p = .rm_pars) {
  f <- function(y) {
    fr <- p$a * y[1] / (1 + p$a * p$h * y[1])
    c(p$r * y[1] * (1 - y[1] / K) - fr * y[2], p$e * fr * y[2] - p$m * y[2])
  }
  out <- .rk4_path(f, y0, t_max, dt, store)
  colnames(out) <- c("t", "N", "P")
  as_tibble(out)
}

.rm_arrows <- function(K, p = .rm_pars, n = 11, P_max = 0.35, len = 0.04) {
  expand_grid(N = seq(K / n, K, length.out = n), P = seq(P_max / n, P_max, length.out = n)) |>
    mutate(fr = p$a * N / (1 + p$a * p$h * N),
           dN = p$r * N * (1 - N / K) - fr * P,
           dP = p$e * fr * P - p$m * P,
           nrm = sqrt((dN / K)^2 + (dP / P_max)^2),
           Nend = N + len * K * (dN / K) / nrm,
           Pend = P + len * P_max * (dP / P_max) / nrm)
}

plot_rm_isoclines <- function(K_vals = c(1, 2), p = .rm_pars, P_max = 0.35) {
  curve <- purrr::map_dfr(K_vals, \(K)
    tibble(N = seq(0, K, length.out = 200), K = K) |>
      mutate(P = .rm_prey_isocline(N, K, p)))
  arrows <- purrr::map_dfr(K_vals, \(K) mutate(.rm_arrows(K, p, P_max = P_max), K = K))
  Nstar <- .rm_pred_isocline(p)
  eq <- tibble(K = K_vals, N = Nstar, P = .rm_prey_isocline(Nstar, K_vals, p))
  lab <- \(k) paste0("K = ", k)
  curve <- mutate(curve, panel = factor(lab(K), levels = lab(K_vals)))
  arrows <- mutate(arrows, panel = factor(lab(K), levels = lab(K_vals)))
  eq <- mutate(eq, panel = factor(lab(K), levels = lab(K_vals)))
  ggplot() +
    geom_segment(data = arrows, aes(N, P, xend = Nend, yend = Pend), color = "#bdc3c7",
                 arrow = arrow(length = unit(0.06, "inches"))) +
    geom_line(data = curve, aes(N, P), color = "#e74c3c", linewidth = 1) +
    geom_vline(xintercept = Nstar, color = "#2980b9", linewidth = 1) +
    geom_point(data = eq, aes(N, P), size = 3) +
    facet_wrap(~panel, scales = "free_x") +
    coord_cartesian(ylim = c(0, P_max)) +
    labs(x = "Prey density x", y = "Predator density y")
}

plot_rm_output <- function(K_vals = c(1, 2), y0 = c(0.3, 0.1), t_max = 250, p = .rm_pars) {
  lab <- \(k) paste0("K = ", k)
  Nstar <- .rm_pred_isocline(p)
  paths <- purrr::map_dfr(K_vals, \(K) mutate(.rm_path(K, y0, t_max, p = p), K = K))
  ts <- paths |>
    pivot_longer(c(N, P), names_to = "pop", values_to = "density") |>
    mutate(pop = recode(pop, N = "Prey", P = "Predator"),
           panel = factor(paste0(lab(K), ": time series"),
                          levels = c(outer(c(": time series", ": phase plane"), lab(K_vals),
                                           \(s, k) paste0(k, s)))))
  curve <- purrr::map_dfr(K_vals, \(K)
    tibble(N = seq(0, K, length.out = 200), K = K) |>
      mutate(P = .rm_prey_isocline(N, K, p)))
  pp_levels <- levels(ts$panel)
  ph <- mutate(paths, panel = factor(paste0(lab(K), ": phase plane"), levels = pp_levels))
  curve <- mutate(curve, panel = factor(paste0(lab(K), ": phase plane"), levels = pp_levels))
  ggplot() +
    geom_line(data = ts, aes(t, density, color = pop), linewidth = 0.6) +
    geom_line(data = curve, aes(N, P), color = "#e74c3c", linewidth = 0.5, linetype = "dashed") +
    geom_vline(data = tibble(panel = factor(paste0(lab(K_vals), ": phase plane"), levels = pp_levels)),
               aes(xintercept = Nstar), color = "#2980b9", linewidth = 0.5, linetype = "dashed") +
    geom_path(data = ph, aes(N, P), linewidth = 0.5) +
    facet_wrap(~panel, scales = "free", ncol = 2) +
    scale_color_manual(values = c(Prey = "#e74c3c", Predator = "#2980b9"), name = NULL) +
    labs(x = NULL, y = NULL) +
    theme(legend.position = "bottom")
}

plot_rm_attractor <- function(K = 2, y0 = list(c(0.3, 0.1), c(1.5, 0.5), c(0.05, 0.3)),
                              t_max = 800, t_discard = 600, p = .rm_pars) {
  purrr::imap_dfr(y0, \(y, i) mutate(.rm_path(K, y, t_max, p = p), start = factor(i))) |>
    filter(t > t_discard) |>
    ggplot(aes(N, P, color = start, linetype = start)) +
    geom_path(linewidth = 0.7) +
    scale_color_manual(values = c("#2980b9", "#e67e22", "#27ae60"), guide = "none") +
    scale_linetype_manual(values = c("solid", "dashed", "dotdash"), guide = "none") +
    labs(x = "Prey density x", y = "Predator density y")
}
