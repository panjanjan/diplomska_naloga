source(here::here("src", "utils.r"))

d <- here::here("outputs/COM/1k5n_A_backbone_dist.csv") |>
  read.csv()
d <- d[, -1]

# -----------------------------------------
mplt <- function(sam, title) {
  or <- "orange"
  plot(
    sam,
    type = "l",
    col = "gray",
    plot.first = grid(),
    xlab = "Frame",
    ylab = "COM razdalja (A)",
    main = title
  )
  points(
    sam,
    pch = 19,
    col = adjustcolor(or, alpha.f = 0.6)
  )
  abline(h = mean(sam), col = "red", lwd = 1)
}

dark_plot()
par(mfrow = c(3, 2))
sapply(names(d), \(r) {
  d2 <- d[, r]
  d2 <- d2 - mean(d2)
  s <- d2
  m <- mean(s)
  s[s < m] <- -1
  s[s > m] <- 1
  s[s == m] <- 0
  mplt(d2, paste(r, "raw detrended"))
  mplt(s, paste(r, "raztegnjeno na [-1,1] glede na povprečje"))
})

# smoothed
sapply(names(d), \(r) {
  d2 <- d[, r]
  d2 <- lowess(x = 1:length(d2), y = d2, f = 0.15)$y
  d2 <- d2 - mean(d2)
  s <- d2
  m <- mean(s)
  s[s < m] <- -1
  s[s > m] <- 1
  s[s == m] <- 0
  mplt(d2, paste(r, "raw detrended"))
  mplt(s, paste(r, "raztegnjeno na [-1,1] glede na povprečje"))
})

narisi_sinus_primerjava <- function(f, r = 0.05, end = 1) {
  # Vzorčene točke
  t <- seq(0, end, by = r)
  y <- sin(2 * pi * f * t)

  # Zelo gosta mreža za "pravo" (zvezno) krivuljo
  t_prava <- seq(0, end, length.out = 2000)
  y_prava <- sin(2 * pi * f * t_prava)

  # Prilagodimo y-os, da bo lepo ujela vse vrednosti
  ylim_val <- range(c(y, y_prava, -1, 1))

  plot(t_prava, y_prava,
       type = "l",
       col = "steelblue",
       lwd = 1.5,
       ylim = ylim_val,
       panel.first = grid(),
       xlab = "Čas",
       ylab = "Amplituda",
       main = paste0("f = ", f, ", r = ", r, " (Nyquist f = ", 1/(2*r), ")"))

  # Dodamo vzorčene točke in povezavo med njimi
  points(t, y, pch = 19, col = "firebrick", cex = 1.1)
  lines(t, y, col = "firebrick", lty = 2)
  abline(h = 0, col = "gray50", lty = 3)

  legend("topright",
         legend = c("Pravi sinus (zvezni)", "Vzorčeni signal"),
         col = c("steelblue", "firebrick"),
         lty = c(1, 2),
         pch = c(NA, 19),
         bg = "white")
}

dark_plot()
narisi_sinus_primerjava(f = 2, r = 0.1, end = 1)

# Primer 1: Normalno vzorčenje (f = 2, Nyquist = 10)
narisi_sinus_primerjava(f = 2, r = 0.05, end = 1)
narisi_sinus_primerjava(f = 10, r = 0.05, end = 1)

# Primer 2: Nad Nyquistovo mejo (f = 18, Nyquist = 10) -> opazite aliasing!
narisi_sinus_primerjava(f = 19, r = 0.05, end = 1)

# ------ regresija ------------------------------------------------------------

n <- nrow(d)
x <- 1:n
y <- d$R1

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
  vapply(fs, \(f) {
    s   <- sin(2 * pi * f * x)
    co  <- cos(2 * pi * f * x)
    fit <- lm(y ~ s + co)
    cf  <- coef(fit)
    c(
      amp = sqrt(cf[["s"]]^2 + cf[["co"]]^2),
      r2 = summary(fit)$r.squared,
      phi = atan2(cf[["co"]], cf[["s"]])
    )
  }, numeric(3)) |>
    t()
}

scans <- list(
  R1 = scan_frq(d$R1),
  R2 = scan_frq(d$R2),
  R3 = scan_frq(d$R3)
)

# ----------------------

fs_ghz <- fs / ts
period_ns <- 1 / fs_ghz

scans$R1 |> head()

# TODO: ugotovi kako zdaj ocenit amplitude in R2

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

top_r <- order(scans$R1[, "r2"], decreasing = TRUE) |>
  head(n = 5)
scans$R1[top_r, ]

peaks_df <- data.frame(
  freq_ghz = round(freq_ghz[top], 3),
  period_ns = round(period_ns[top], 2),
  amp = round(amp[top], 3),
  r2 = round(scan_frq[top, "r2"], 3)
)
print(peaks_df)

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
  freq_ghz[1:(top[length(top)]+10)],
  amp[1:(top[length(top)]+10)],
  panel.first = grid(),
  type = "l",
  lwd = 2,
  xlab = "frekvenca (GHz)",
  ylab = "amplituda (A)",
  main = "Skeniranje frekvenc s prileganjem sinusov (prikaz najboljših 5)"
)
abline(v = freq_ghz[best], col = "red", lty = 2)
points(freq_ghz[top], amp[top], pch = 19, col = "darkorange")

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
