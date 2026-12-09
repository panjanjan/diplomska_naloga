source(here::here("src", "utils.r"))

d <- list.files(paths$dist, "1k5n_A_backbone_dist.csv", full.names = TRUE) |>
  read.csv()
d <- d[, -1]
replicates <- names(d)
str(d)

n <- nrow(d)
sampling_rate <- 0.1

sample_frequencies <- function(ts = 0.1, n_out = NA) {
  # ts - sampling rate
  # Nyquist frequency, 1/2dt
  f_nyq <- 0.5
  f_nyq_ghz <- f_nyq / ts
  # smallest detectable frequency, 1 cycle / N frames
  f_max <- 1 / n

  # number of sample frequencies. equal to number of fourier bins
  # n_out <- n / 2
  if (is.na(n_out)) { n_out <- 3000 }
  seq(f_max, f_nyq, length.out = n_out) # cycles/frame
}

scan_frq <- function(input_signal, sample_frq) {
  x <- 1:length(input_signal)
  df <- data.frame(frq = sample_frq)

  result <- lapply(df$frq, \(f) {
    s   <- sin(2 * pi * f * x)
    co  <- cos(2 * pi * f * x)
    fit <- lm(input_signal ~ s + co)
    cf  <- coef(fit)
    c(
      r2 = summary(fit)$r.squared,
      f = summary(fit)$fstatistic[1],
      amp = sqrt(cf[["s"]]^2 + cf[["co"]]^2),
      amp_sin = cf[["s"]],
      amp_cos = cf[["co"]],
      phi = atan2(cf[["co"]], cf[["s"]])
    )
  })

  cbind(df, do.call(rbind, result))
}

local_maxima <- function(s) {
  # vključi najnižjo frekvenco
  s <- c(0, s)
  inner <- 2:(length(s) - 1)
  peaks <- inner[s[inner] > s[inner - 1] & s[inner] > s[inner + 1]]
  inds <- peaks[order(s[peaks], decreasing = TRUE)]
  # map nazaj na indekse od originalnega s
  inds - 1
}

report_peaks <- function(peaks, sample_frq, period_ns, result_mat) {
  cbind(
    frq = sample_frq[peaks],
    period_ns = period_ns[peaks],
    amp = result_mat[peaks, "amp"],
    R2 = result_mat[peaks, "r2"]
  ) |> head(n = 10)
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

best_sinusoids <- function(regression_res, input_signal, peaks, sample_frq, n = 6) {
  x <- 1:length(input_signal)
  peak_sines <- 1:n |>
    lapply(\(i) {
      amp_sin <- regression_res[peaks[i], "amp_sin"]
      amp_cos <- regression_res[peaks[i], "amp_cos"]
      phi <- regression_res[peaks[i], "phi"]
      frq <- sample_frq[peaks[i]]
      amp_sin * sin(2 * pi * frq * x) + amp_cos * cos(2 * pi * frq * x) + phi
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

zeros <- function(x) which(diff(sign(x)) != 0)

# ---------------------------------------------

l <- layout(mat = matrix(c(1:6), byrow = TRUE, nrow = 3), widths = c(8, 1))
for (i in 1:ncol(d)) {
  par(mar = c(5, 6, 5, 1))
  plot(d[, i], panel.first = grid(), type = "o", pch = 19, ylab = "razdalja (Å)", main = paste0("1k5n_A R", i), lwd = 2)
  abline(h = mean(d[, i]), col = "red", lwd = 2)
  par(mar = c(5, 0, 5, 5))
  boxplot(d[, i], yaxt = "no", frame = FALSE)
}

sample_frq <- lapply(d, \(l) sample_frequencies(ts = sampling_rate, n_out = length(l) / 2))
sample_frq_ghz <-  lapply(sample_frq, \(x) x / sampling_rate)
period_ns <- lapply(sample_frq_ghz, \(x) 1 / x)

scans <- lapply(replicates, \(r) scan_frq(d[, r], sample_frq[[r]]) |> as.matrix())
names(scans) <- replicates

peaks <- local_maxima(scans$R3[, "r2"])
top <- head(peaks, n = 10)

report_peaks(
  peaks,
  sample_frq$R3,
  period_ns$R3,
  scans$R3
)

dark_plot()
plot_peaks(
  sample_frq_ghz$R3,
  scans$R3[, "r2"],
  peaks,
  ylab = "R2",
  xlab = "frekvenca (GHz)",
  main = "1k5n_A R3",
  ylim = c(0, 1)
)

peak_sines <- best_sinusoids(
  regression_res = scans$R3,
  input_signal = d$R3,
  peak = peaks,
  sample_frq = sample_frq$R3,
  n = 3
)

dark_plot()
par(mfrow = c(3, 1))
for (i in 1:3) {
  plot_fitted_sin(
    input_signal = d$R3,
    sine = peak_sines[, i],
    params = list(
      "frq (GHz)" = sample_frq_ghz$R3[peaks[i]],
      "period (ns)" = period_ns$R3[peaks[i]],
      amp = scans$R3[peaks[i], "amp"],
      R2 = scans$R3[peaks[i], "r2"]
    )
  )
}

# ---------------------------------------------

# avtokorelacije razdalj, do polovice trajektorije za lag
# odstrani vse pred prvo ničlo, kjer je vedno padec od korelacije 1
acfs <- apply(d, 2, \(r) {
  a <- acf(r, plot = FALSE, lag.max = n / 2)
  a <- a$acf
  z <- zeros(a)[1]
  a[z:length(a)]
})

# odstranjevanje linearnega trenda
acfs_detr <- lapply(acfs, \(l) lm(l ~ seq_along(l)) |> resid())

# vzorčne frekvence glede na velikost vektorja
sample_frq <- lapply(acfs_detr, \(l) sample_frequencies(ts = sampling_rate, n_out = length(l) / 2))
sample_frq_ghz <-  lapply(sample_frq, \(x) x / sampling_rate)
period_ns <- lapply(sample_frq_ghz, \(x) 1 / x)

# linearna regresija vzorčnih frekvenc
acf_reg <- lapply(replicates, \(r) scan_frq(acfs_detr[[r]], sample_frq[[r]]))
names(acf_reg) <- replicates

# lokalni maksimumi amplitud in r2
peaks_amp <- lapply(acf_reg, \(l) local_maxima(l[, "amp"]))
peaks_r2 <- lapply(acf_reg, \(l) local_maxima(l[, "r2"]))

# primerjava vrhov med amp in R2, očitna je korelacija
par(mfrow = c(3, 1))
for (r in c("R1", "R2", "R3")) {
  plot(peaks_amp[[r]], lwd = 3, pch = 19, type = "o", panel.first = grid(),
       ylab = "lokalni maksimum", xlab = "", main = r)
  lines(peaks_r2[[r]], lwd = 3, pch = 19, type = "o", col = "red")
  legend(x = "topleft", legend = c("amp", "R2"), lwd = 3, col = c("black", "red"))
}

lapply(replicates, \(r) report_peaks(peaks_r2[[r]], sample_frq[[r]], period_ns[[r]], acf_reg[[r]]))

dark_plot()
par(mfrow = c(3, 2))
for (r in c("R1", "R2", "R3")) {
  plot_peaks(sample_frq_ghz[[r]], acf_reg[[r]][, "amp"], peaks_amp[[r]], ylab = "amplituda", xlab = "frekvenca (GHz)", main = paste("1k5n_A", r), ylim = c(0, 1))
  plot_peaks(sample_frq_ghz[[r]], acf_reg[[r]][, "r2"], peaks_r2[[r]], ylab = "R2", xlab = "frekvenca (GHz)", main = paste("1k5n_A", r), ylim = c(0, 1))
}

dark_plot()
par(mfrow = c(3, 3))
for (i in 1:3) {
  for (r in paste0("R", 1:3)) {
    peak_sines <- best_sinusoids(
      regression_res = acf_reg[[r]],
      input_signal = acfs_detr[[r]],
      peak = peaks_r2[[r]],
      sample_frq = sample_frq[[r]],
      n = 3
    )
    plot_fitted_sin(
      input_signal = acfs_detr[[r]],
      sine = peak_sines[, i],
      params = list(
        "frq (GHz)" = sample_frq_ghz[[r]][peaks_r2[[r]][i]],
        "period (ns)" = period_ns[[r]][peaks_r2[[r]][i]],
        amp = acf_reg[[r]][peaks_r2[[r]][i], "amp"],
        R2 = acf_reg[[r]][peaks_r2[[r]][i], "r2"]
      )
    )
  }
}
