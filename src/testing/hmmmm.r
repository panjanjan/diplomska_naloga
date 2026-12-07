source(here::here("src", "utils.r"))

d <- list.files(paths$dist, "1k5n_A_backbone_dist.csv", full.names = TRUE) |>
  read.csv()
d <- d[, -1]
replicates <- names(d)
str(d)

plot(d$R3, type = "o", lwd = 2, pch = 19)
x11()
s <- acf(d$R3, plot = F, lag.max = 500)$acf
s <- c(s, rep(0, length(d$R3) - length(s)))
plot(s)
plot(scale_it(d$R3), type = "o", pch = 19, lwd = 2, panel.first = grid())
lines(scale_it(s), type = "o", pch = 19, lwd = 2, col = "red")


n <- nrow(d)

sampling_rate <- 0.1

# par(mfrow = c(1,1))
# l <- layout(mat = matrix(c(1, 2), nrow = 1), widths = c(8, 1))
# par(mar = c(5, 6, 5, 1))
# plot(d$R3, panel.first = grid(), type = "o", pch = 19, ylab = "razdalja (Å)", main = "1k5n_A R3", lwd = 2)
# abline(h = mean(d$R3), col = "red", lwd = 2)
# par(mar = c(5, 0, 5, 5))
# boxplot(d$R3, yaxt = "no", frame = FALSE)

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
  t(vapply(sample_frq, \(f) {
    s   <- sin(2 * pi * f * x)
    co  <- cos(2 * pi * f * x)
    fit <- lm(input_signal ~ s + co)
    cf  <- coef(fit)
    c(
      amp = sqrt(cf[["s"]]^2 + cf[["co"]]^2),
      amp_sin = cf[["s"]],
      amp_cos = cf[["co"]],
      r2 = summary(fit)$r.squared,
      phi = atan2(cf[["co"]], cf[["s"]]),
      fstat = summary(fit)$fstatistic[1]
    )
  }, numeric(6)))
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
    lwd = 2, type = "l", panel.first = grid(),
    cex.axis = 1.4,
    cex.lab = 1.4,
    ...
  )
  # prvi lokalni maksimum označi s črto
  abline(v = x[top_peaks[1]], lty = 5)
  # vse označi z rdečimi pikami + vrednostmi
  points(
    x[top_peaks], y[top_peaks],
    col = "red", lwd = 25, pch = 19
  )
  text(
    x[top_peaks],
    y[top_peaks],
    labels = y[top_peaks] |> round(2)
  )
}

best_sinusoids <- function(y, peaks, sample_frq, n = 6) {
  peak_sines <- 1:n |>
    lapply(\(i) {
      amp_sin <- y[peaks[i], "amp_sin"]
      amp_cos <- y[peaks[i], "amp_cos"]
      phi <- y[peaks[i], "phi"]
      frq <- sample_frq[peaks[i]]
      amp_sin * sin(2 * pi * frq * x) + amp_cos * cos(2 * pi * frq * x) + phi
    }) |>
      as.data.frame()
  names(peak_sines) <- paste0("S", 1:6)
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

# avtokorelacije razdalj, do polovice trajektorije za lag
# odstrani vse pred prvo ničlo, kjer je vedno padec od korelacije 1
acfs <- apply(d, 2, \(r) {
  a <- acf(r, plot = FALSE, lag.max = n / 2)
  a <- a$acf
  z <- zeros(a)[1]
  a[z:length(a)]
})

# odstranjevanje linearnega trenda
acfs_detr <- lapply(acfs, \(x) {
  fit <- lm(x ~ seq_along(x))
  resid(fit)
})

par(mfrow = c(3, 1))
invisible(lapply(acfs_detr, \(l) {
  plot(
    l,
    panel.first = grid(), type = "o",
    pch = 19, lwd = 2, cex.lab = 1.4, cex.axis = 1.4,
    ylab = "ACF"
  )
  abline(h = mean(l), col = "red", lwd = 2)
}))

# plot(acfs$R3$acf, type = "o", lwd = 3, panel.first = grid(), main = "1k5n_A R3", ylab = "ACF")
# abline(h = 0, col = "red", lwd = 2)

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
invisible(lapply(c("R1", "R2", "R3"), \(r) {
  plot(peaks_amp[[r]], lwd = 3, pch = 19, type = "o", panel.first = grid(),
       ylab = "lokalni maksimum", xlab = "", main = r)
  lines(peaks_r2[[r]], lwd = 3, pch = 19, type = "o", col = "red")
  legend(x = "topleft", legend = c("amp", "R2"), lwd = 3, col = c("black", "red"))
}))

lapply(replicates, \(r) report_peaks(peaks_r2[[r]], sample_frq[[r]], period_ns[[r]], acf_reg[[r]]))

dark_plot()
par(mfrow = c(3, 2))
invisible(lapply(c("R1", "R2", "R3"), \(r) {
  plot_peaks(sample_frq_ghz[[r]], acf_reg[[r]][, "amp"], peaks_amp[[r]], col = "gray", ylab = "amplituda", xlab = "frekvenca (GHz)", main = paste("1k5n_A", r))
  plot_peaks(sample_frq_ghz[[r]], acf_reg[[r]][, "r2"], peaks_r2[[r]], col = "gray", ylab = "R2", xlab = "frekvenca (GHz)", main = paste("1k5n_A", r))
}))

r <- "R2"
Y_acf <- acfs_detr[[r]]
Y_amp <- acf_reg[[r]][, "amp"]
Y_r2 <- acf_reg[[r]][, "r2"]
peaks <- peaks_r2[[r]]
peak_sines <- best_sinusoids(Y, peaks, sample_frq[[r]])

par(mfrow = c(3, 2))
for (i in 1:6) {
  params <- list(
    frq_ghz = sample_frq[[r]][peaks[i]],
    period_ns = period_ns[[r]][peaks[i]],
    amp = Y[peaks[i], "amp"],
    R2 = Y[peaks[i], "r2"]
  )
  plot_fitted_sin(Y_acf, peak_sines[, i], params)
}

par(mfrow = c(3,1))
plot(d$R1, type = "o", pch = 19, lwd = 2)
plot(d$R2, type = "o", pch = 19, lwd = 2)
plot(d$R3, type = "o", pch = 19, lwd = 2)
