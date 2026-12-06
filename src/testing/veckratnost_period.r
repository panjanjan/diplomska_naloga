source(here::here("src", "utils.r"))

d <- list.files(paths$dist, "1k5n_A_backbone_dist.csv", full.names = TRUE) |>
  read.csv()
d <- d[, -1]
str(d)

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
fs_ghz <- fs / ts
period_ns <- 1 / fs_ghz

scan_frq <- function(y) {
  t(vapply(fs, \(f) {
    s   <- sin(2 * pi * f * x)
    co  <- cos(2 * pi * f * x)
    fit <- lm(y ~ s + co)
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
  inner <- 2:(length(s) - 1)
  peaks <- inner[s[inner] > s[inner - 1] & s[inner] > s[inner + 1]]
  peaks[order(s[peaks], decreasing = TRUE)]
}

r <- scan_frq(d$R3)
peaks <- local_maxima(r[, "amp"])
top <- head(peaks, n = 10)
cbind(
  frq = fs[peaks],
  period_ns = period_ns[peaks],
  amp = r[peaks, "amp"],
  R2 = r[peaks, "r2"]
) |> head()

inds <- 1:(max(top) + 10)
dark_plot()
plot(
  fs_ghz[inds],
  r[inds, "amp"],
  type = "l",
  lwd = 2,
  main = "top 10 amplitud",
  panel.first = grid()
)
abline(v = fs_ghz[top[1]], lty = 5)
points(fs_ghz[top], r[top, "amp"], col = "red", pch = 19)

plot(
  period_ns[inds],
  r[inds, "amp"],
  type = "l",
  lwd = 2,
  main = "top 10 amplitud",
  panel.first = grid()
)
abline(v = period_ns[top[1]], lty = 5)
points(period_ns[top], r[top, "amp"], col = "red", pch = 19)

plot(
  fs_ghz,
  period_ns,
  type = "o",
  pch = 19,
  col = "red",
)
abline(h = period_ns[top], lty = 5)
abline(v = fs_ghz[top], lty = 5)

peak_sines <- 1:6 |>
  lapply(\(i) {
    amp_sin <- r[peaks[i], "amp_sin"]
    amp_cos <- r[peaks[i], "amp_cos"]
    phi <- r[peaks[i], "phi"]
    frq <- fs[peaks[i]]
    amp_sin * sin(2 * pi * frq * x) + amp_cos * cos(2 * pi * frq * x) + phi
  }) |>
    as.data.frame()
names(peak_sines) <- paste0("S", 1:6)
str(peak_sines)

x11()
dark_plot()
par(mfrow = c(2, 3))
for (i in 1:6) {
  plot(
    d$R3 - mean(d$R3),
    type = "o",
    pch = 19,
    lwd = 2,
    col = "#505050"
  )
  abline(h = 0)
  lines(
    peak_sines[, i] - mean(peak_sines[, i]),
    col = "red",
    lwd = 3
  )
}
