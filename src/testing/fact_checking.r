source(here::here("src", "utils.r"))

library(magrittr)

r <- read.csv(here::here("outputs", "lin_reg_acf.csv"))

report_peaks <- function(peaks, sample_frq, period_ns, result_mat) {
  cbind(
    frq = sample_frq[peaks],
    period_ns = period_ns[peaks],
    amp = result_mat[peaks, "amp"],
    R2 = result_mat[peaks, "r2"]
  ) |>
    head(n = 10)
}

plot_peaks <- \(x, y, peaks, ...) {
  # izbere do 10 vrhov
  min_len <- min(10, length(peaks))
  top_peaks <- peaks[1:min_len]
  # indekse do zadnjega vrha + margin
  inds <- 1:(top_peaks[min_len] + 10)

  plot(
    x[inds], y[inds],
    lwd = 2, type = "o", panel.first = grid(),
    cex.axis = 1.4, cex.lab = 1.4, pch = 19,
    ...
  )
  points(x[inds], y[inds], lwd = 5)
  # prvi lokalni maksimum označi s črto
  abline(v = x[top_peaks[1]], lty = 5)
}

sine_wave <- \(amp_sin, amp_cos, frq, x, phi) amp_sin * sin(2 * pi * frq * x) + amp_cos * cos(2 * pi * frq * x) + phi

best_sinusoids <- function(regression_res, input_signal, peaks, sample_frq, n = 6) {
  x <- 1:length(input_signal)

  peak_sines <- lapply(1:n, \(i) {
    amp_sin <- regression_res[peaks[i], "amp_sin"]
    amp_cos <- regression_res[peaks[i], "amp_cos"]
    phi <- regression_res[peaks[i], "phi"]
    frq <- sample_frq[peaks[i]]
    sine_wave(amp_sin, amp_cos, frq, x, phi)
  }) |>
    as.data.frame()

  names(peak_sines) <- paste0("S", 1:n)
  peak_sines
}

plot_fitted_sin <- function(input_signal, sine, params) {
  plot(
    input_signal - mean(input_signal),
    type = "o", pch = 19, lwd = 2, col = "#505050",
    main = paste(
      names(params),
      sapply(params, round, digits = 3),
      sep = " = ",
      collapse = " | "
    )
  )
  abline(h = 0)
  lines(sine - mean(sine), col = "red", lwd = 3)
}

files <- list.files(paths$dist, pattern = "backbone", full.names = TRUE)
proteins <- sub("_backbone_dist.csv", "", basename(files))
dists <- lapply(files, \(f) read.csv(f) %>% .[, -1])
acfs <- lapply(dists, \(d) {
  apply(d, 2, \(c) {
    a <- acf(c, lag.max = 500, plot = FALSE)
    a <- a$acf
    z <- zeros(a)[1]
    a <- a[z:length(a)]
    lm(a ~ seq_along(a)) |>
      resid()
  })
})
names(acfs) <- proteins

par(mfrow = c(3, 1))
dark_plot()
p <- 10
for (i in 1:3) plot(acfs[[p]][[i]], type = "o", pch = 19)
