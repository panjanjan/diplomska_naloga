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

# ------------------------------------------------------------------


