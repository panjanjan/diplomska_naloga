source(here::here("src", "utils.r"))

d <- here::here("outputs/COM/1dd3_A_backbone_dist.csv") |>
  read.csv()
d <- d[, -1]
n <- nrow(d)
x <- 1:n

run <- function(r) {
  y <- d[, r]

  # ------ regresija ----------------------------------------------------------
  # scan every frequency: for a FIXED f the model
  #
  #     y = a*sin(2*pi*f*x) + b*cos(2*pi*f*x) + c
  #
  # is linear in (a, b, c), so least squares gives the exact best sine at
  # that f. sqrt(a^2 + b^2) is the amplitude of that frequency

  # Nyquist-
  # sampling: 1 frame = 0.1 ns  ->  Nyquist = 0.5 cycles/frame = 5 GHz
  fs <- seq(1 / n, 0.5, length.out = n / 2) # cycles/frame

  amp_scan <- t(vapply(fs, function(f) {
    si <- sin(2 * pi * f * x)
    co <- cos(2 * pi * f * x)
    fit <- lm(y ~ si + co)
    cf <- coef(fit)
    c(
      amp = sqrt(cf[["si"]]^2 + cf[["co"]]^2),
      r2 = summary(fit)$r.squared,
      phi = atan2(cf[["co"]], cf[["si"]])
    )
  }, numeric(3)))

  freq_ghz <- fs * 10 # cycles/frame -> cycles/ns = GHz
  period_ns <- 1 / freq_ghz

  # local maxima of the amplitude scan = frequencies that are "present"
  amp <- amp_scan[, "amp"]
  inner <- 2:(length(amp) - 1)
  peaks <- inner[amp[inner] > amp[inner - 1] & amp[inner] > amp[inner + 1]]
  peaks <- peaks[order(amp[peaks], decreasing = TRUE)]
  top <- head(peaks, 5)

  cat("\ntop 5 frequencies:\n\n")
  peaks_df <- data.frame(
    freq_ghz = round(freq_ghz[top], 3),
    period_ns = round(period_ns[top], 2),
    amp = round(amp[top], 3),
    r2 = round(amp_scan[top, "r2"], 3)
  )
  print(peaks_df)

  # refine the dominant frequency with nls, starting from the scan result
  best <- peaks[1]
  fit <- nls(
    y ~ a * sin(2 * pi * f * x + phi) + c,
    data = data.frame(x = x, y = y),
    start = list(
      a = unname(amp_scan[best, "amp"]),
      f = fs[best],
      phi = unname(amp_scan[best, "phi"]),
      c = mean(y)
    )
  )

  fit
}

rs <- list(
  R1 = run("R1"),
  R2 = run("R2"),
  R3 = run("R3")
)

png(
  filename = here::here("outputs", "1dd3_A_sine_fitting.png"),
  width = 1700,
  height = 1900,
  res = 180
)
par(mfrow = c(3, 1))
for (i in 1:3) {
  plot(
    d[, i] - mean(d[, i]),
    type = "l",
    panel.first = grid(),
    lwd = 2,
    col = "lightgray",
    main = paste0("1dd3_A R", i),
    xlab = "frame",
    ylab = "COM distance (A)"
  )
  lines(
    predict(rs[[paste0("R", i)]]) - mean(predict(rs[[paste0("R", i)]])),
    lwd = 2
  )
}
dev.off()

# ------ regresija ------------------------------------------------------------
n <- nrow(d)
x <- 1:n

# sampling rate, 0.1 ns
ts <- 0.1
# Nyquist frequency, 1/2dt
f_nyq <- 0.5
f_nyq_ghz <- f_nyq / ts
# smallest detectable frequency, 1 cycle / N frames
f_max <- 1 / n

# number of sample frequencies. equal to number of fourier bins
# n_out <- n / 2
n_out <- 3000

fs <- seq(f_max, f_nyq, length.out = n_out) # cycles/frame

scan_frq <- function(y) {
  t(vapply(fs, \(f) {
    s   <- sin(2 * pi * f * x)
    co  <- cos(2 * pi * f * x)
    fit <- lm(y ~ s + co)
    cf  <- coef(fit)
    c(
      amp = sqrt(cf[["s"]]^2 + cf[["co"]]^2),
      r2 = summary(fit)$r.squared,
      phi = atan2(cf[["co"]], cf[["s"]]),
      fstat = summary(fit)$fstatistic[1]
    )
  }, numeric(4)))
}

scans <- list(
  R1 = scan_frq(d$R1),
  R2 = scan_frq(d$R2),
  R3 = scan_frq(d$R3)
)

head(scan_frq(d$R1), n = 5)

# ----------------------

fs_ghz <- fs / ts
period_ns <- 1 / fs_ghz

# TODO: ugotovi kako zdaj ocenit amplitude in R2
plot(fs_ghz[1:100], scans$R1[1:100, "amp"], col = "red", type = "o")

# indeksi lokalnih maksimumov
# preskoči robove
local_maxima <- function(s) {
  inner <- 2:(length(s) - 1)
  peaks <- inner[s[inner] > s[inner - 1] & s[inner] > s[inner + 1]]
  peaks[order(s[peaks], decreasing = TRUE)]
}

amp <- scans$R1[, "amp"]
peaks <- local_maxima(amp)
top <- head(peaks, 5)
plot(amp[2:(length(amp)-1)], type="h", pch = 19, panel.first = grid())

head(order(scans$R1[, "amp"], decreasing = TRUE))
scans$R1[head(order(scans$R1[, "amp"], decreasing = TRUE)), ]
scans$R1[top, ]

min_r2 <- order(scans$R1[, "r2"], decreasing = FALSE)
top_amp <- order(scans$R1[, "amp"], decreasing = TRUE)

peaks_df <- list(
  min_r2 = cbind(
    freq_ghz = fs_ghz[min_r2] |> round(3),
    period_ns = period_ns[min_r2] |> round(3),
    amp = scans$R1[min_r2, "amp"] |> round(3),
    r2 = scans$R1[min_r2, "r2"]
  ),
  top_amp = cbind(
    freq_ghz = fs_ghz[top_amp] |> round(3),
    period_ns = period_ns[top_amp] |> round(3),
    amp = scans$R1[top_amp, "amp"] |> round(3),
    r2 = scans$R1[top_amp, "r2"]
  )
)
peaks_df$min_r2  |> head(n = 10)
peaks_df$top_amp |> head(n = 10)

# refine the dominant frequency with nls, starting from the scan result
best <- peaks[1]
fit <- nls(
  y ~ a * sin(2 * pi * f * x + phi) + c,
  data = data.frame(x = x, y = y),
  start = list(
    a = unname(scan_frq[best, "amp"]),
    f = fs[best],
    phi = unname(scan_frq[best, "phi"]),
    c = mean(y)
  )
)
print(summary(fit)$coefficients)

par(mfrow = c(2, 1))
plot(
  fs_ghz[1:(top[length(top)]+50)],
  amp[1:(top[length(top)]+50)],
  panel.first = grid(),
  type = "l",
  lwd = 2,
  xlab = "frekvenca (GHz)",
  ylab = "amplituda (A)",
  main = "Skeniranje frekvenc s prileganjem sinusov (prikaz najboljših 5)"
)
abline(v = fs_ghz[peaks[1]], col = "red", lty = 2)
points(fs_ghz[top], amp[top], pch = 19, col = "darkorange")
lines(scans$R1[, "r2"], col = "blue")

light_plot()
plot(
  fs_ghz[1:3000],
  scale(amp[1:3000]),
  type = "o",
  lwd = 2,
  panel.first = grid()
)
lines(
  fs_ghz[1:3000], scale(scans$R1[1:3000, "r2"]),
  type = "o", lwd = 2, col = "red"
)
legend(
  x = "topleft",
  legend = c("amp", "R2"),
  lty = 1,
  lwd = 2,
  col = c("black", "red")
)

cor.test(
  scans$R1[1:2900, "r2"], scans$R1[1:2900, "amp"],
  alternative = "two.sided",
  method = "pearson"
)

do.call(rbind, lapply(scans, \(r) {
  result <- cor.test(
    r[1:200, "r2"], r[1:200, "amp"],
    alternative = "two.sided",
    method = "pearson"
  )
  data.frame(pval = result$p.value, cor = result$estimate)
}))

do.call(rbind, lapply(scans, \(r) {
  result <- cor.test(
    r[1:2900, "r2"], r[1:2900, "amp"],
    alternative = "two.sided",
    method = "pearson"
  )
  data.frame(pval = result$p.value, cor = result$estimate)
}))

test_my_shit <- function(i) {
  do.call(rbind, lapply(scans, \(r) {
    result <- cor.test(
    r[1:i, "r2"], r[1:i, "amp"],
    alternative = "two.sided",
    method = "pearson"
    )
    data.frame(pval = result$p.value, cor = result$estimate)
  }))
}

test_my_shit(200)
test_my_shit(2900)

plot(
  scans$R1[1:200, "r2"], scans$R1[1:200, "amp"],
  type = "o", panel.first = grid(), lwd = 2, col = "red"
)

plot(
  x,
  y,
  type = "l",
  panel.first = grid(),
  xlab = "Frame",
  ylab = "COM razdalja (A)",
  # main = sprintf(
  #   "Prileganje sinusa, f = %.3f GHz (T = %.2f ns)",
  #   freq_ghz[best],
  #   period_ns[best]
  # )
)
# points(x, y, pch = 19, col = adjustcolor("darkorange", alpha.f = 0.5))
lines(x, predict(fit), col = "darkorange", lwd = 2)
