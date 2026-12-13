#!/bin/Rscript

library(parallel)
library(magrittr)

source(here::here("src", "utils.r"))

# ------------------------------------------------------------------------------
# število jeder za paralelizacijo
n_cores <- min(detectCores() - 1, 8)

sampling_rate <- 0.1
replicates <- paste0("R", 1:3)

data  <- list.files(path = paths$dist, pattern = "backbone", full.names = TRUE)
proteins <- basename(data) |> sapply(sub, pattern = "_backbone_dist.csv", replacement = "")

out <- "lin_reg_acf.csv"
csv <- here::here("outputs", out)

# -----------------------------------------------------------------------------
sample_frequencies <- function(ts = 0.1, n_out = NA) {
  # ts - sampling rate
  # Nyquist frequency, 1/2dt
  f_nyq <- 0.5
  f_nyq_ghz <- f_nyq / ts
  # smallest detectable frequency, 1 cycle / N frames
  # NOTE: n je trenutno nastavljen na dolžino trajektorij, ne dolžine ACF vektorjev
  # rabim se spomnit nekaj drugega(?)
  f_max <- 1 / 1001

  # number of sample frequencies. equal to number of fourier bins
  # n_out <- n / 2
  if (is.na(n_out)) { n_out <- 3000 }
  seq(f_max, f_nyq, length.out = n_out) # cycles/frame
}

scan_frq <- function(input_signal, sample_frq) {
  x <- 1:length(input_signal)
  df <- data.frame(frq = sample_frq)

  lapply(df$frq, \(f) {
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
  }) %>%
    do.call(rbind, .) %>%
    cbind(df, .)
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

zeros <- function(x) which(diff(sign(x)) != 0)

# -----------------------------------------------------------------------------
# :Nxdata.frame(protein, replicate, frq, r2, f.value, amp, amp_sin, amp_cos, phi)
run <- function(protein) {
  cat(protein, "\n")

  d <- grep(protein, data, value = TRUE) |> read.csv()
  d <- d[, -1]
  n <- nrow(d)

  # avtokorelacije razdalj. Odstrani vse pred prvo ničlo, kjer se pri vseh
  # pojavi strm padec. odstrani linearni trend
  acfs <- apply(d, 2, \(r) {
    a <- acf(r, plot = FALSE, lag.max = n / 2)
    a <- a$acf
    z <- zeros(a)[1]
    a <- a[z:length(a)]
    lm(a ~ seq_along(a)) |>
      resid()
  })

  # vzorčne frekvence glede na velikost vektorja
  sample_frq <- lapply(acfs, \(l) sample_frequencies(ts = sampling_rate, n_out = length(l) / 2))
  sample_frq_ghz <-  lapply(sample_frq, \(x) x / sampling_rate)
  period_ns <- lapply(sample_frq_ghz, \(x) 1 / x)

  # linearna regresija vzorčnih frekvenc
  acf_reg <- lapply(replicates, \(r) scan_frq(acfs[[r]], sample_frq[[r]]))
  names(acf_reg) <- replicates

  # lokalni maksimumi r2
  peaks_r2 <- lapply(acf_reg, \(l) local_maxima(l[, "r2"]))

  # shrani samo dobre frekvence
  lapply(replicates, \(r) {
    inds <- acf_reg[[r]][peaks_r2[[r]], "r2"] >= 0.9
    valid_peaks <- peaks_r2[[r]][inds]
    rows <- acf_reg[[r]][valid_peaks, ]
    periods <- period_ns[[r]][valid_peaks]

    data.frame(
      protein = rep(protein, nrow(rows)),
      replicate = rep(r, nrow(rows)),
      period_ns = periods,
      rows
    )
  }) %>%
    do.call(rbind, .)
}

# -----------------------------------------------------------------------------
proteins %>%
  mclapply(run, mc.cores = n_cores) %>%
  do.call(rbind, .) %>%
  write.csv(., csv, quote = FALSE, row.names = FALSE)
