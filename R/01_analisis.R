# Menghitung ulang angka Gambar 2-7 dan Tabel 2-4 dari data/mentah. Hanya R dasar.
# Jalankan dari folder utama paket:  Rscript R/01_analisis.R
root <- if (dir.exists("data/mentah")) "." else ".."
raw <- function(f) file.path(root, "data", "mentah", f)
out <- file.path(root, "data", "turunan_R"); dir.create(out, showWarnings = FALSE)
save_csv <- function(d, f) write.csv(d, file.path(out, f), row.names = FALSE)
SEASONS <- c("DJF", "MAM", "JJA", "SON"); S <- c("DJF","DJF","MAM","MAM","MAM","JJA","JJA","JJA","SON","SON","SON","DJF")

# ---- data bulanan: kolom y, m, v
idx <- function(f) { d <- read.csv(raw(f)); names(d) <- c("d", "v"); d$d <- as.Date(trimws(d$d)); d <- d[d$v > -90 & d$d >= as.Date("1994-01-01") & d$d <= as.Date("2024-12-31"), ]
  data.frame(y = as.integer(format(d$d, "%Y")), m = as.integer(format(d$d, "%m")), v = d$v) }
nino <- idx("nino34_anomali_NOAA_PSL.csv"); dmi <- idx("dmi_NOAA_PSL.csv")
h <- read.csv(raw("hujan_bulanan_BMKG_Betoambari_mm.csv")); rain <- data.frame(y = rep(h$year, each = 12), m = rep(1:12, nrow(h)), v = as.vector(t(as.matrix(h[, -1]))))
w <- read.csv(raw("gelombang_harian_ERA5_m.csv")); w$y <- as.integer(substr(w$date, 1, 4)); w$m <- as.integer(substr(w$date, 6, 7))
monthly <- function(x, f) { a <- aggregate(x, list(y = w$y, m = w$m), f); names(a)[3] <- "v"; a[order(a$y, a$m), ] }
Hs_m <- list(east = monthly(w$Hs_mean_east, mean), south = monthly(w$Hs_mean_south, mean))
RD_m <- list(east = monthly(w$Hs_max_east >= 1, sum), south = monthly(w$Hs_max_south >= 1, sum))
a <- read.csv(raw("angin10m_NCEP_DOE_R2.csv")); d <- as.Date(a[, 1]); speed <- data.frame(y = as.integer(format(d, "%Y")), m = as.integer(format(d, "%m")), v = sqrt(a$uwnd^2 + a$vwnd^2))
a <- read.csv(raw("sst_OISST_C.csv")); d <- as.Date(a$date); sst <- data.frame(y = as.integer(format(d, "%Y")), m = as.integer(format(d, "%m")), v = a$sst_C)

# ---- fungsi: musim (DJF diberi tahun Januari, harus lengkap), korelasi parsial, uji
seas <- function(x, f = mean) { x$sy <- x$y + (x$m == 12); x$s <- S[x$m]; r <- tapply(x$v, list(factor(x$sy, 1995:2024), factor(x$s, SEASONS)), function(v) if (length(v) == 3) f(v) else NA); as.data.frame(r) }
pcor <- function(y, x, z) { a <- cor(y, x); b <- cor(y, z); c <- cor(x, z); r <- (a - b * c) / sqrt((1 - b^2) * (1 - c^2)); t <- r * sqrt((length(y) - 3) / (1 - r^2)); c(r, 2 * pt(-abs(t), length(y) - 3)) }
detr <- function(v) { yr <- seq_along(v); r <- v; k <- !is.na(v); r[k] <- resid(lm(v[k] ~ yr[k])); r }

# ---- Gambar 2
clim <- function(x, lab) { x <- x[x$y >= 1995, ]; data.frame(variable = lab, month = 1:12, mean = as.vector(tapply(x$v, x$m, mean)), sd = as.vector(tapply(x$v, x$m, sd))) }
save_csv(rbind(clim(rain, "rain_mm"), clim(RD_m$east, "rough_east"), clim(RD_m$south, "rough_south")), "gambar2_klimatologi.csv")

# ---- Gambar 3
an <- tapply(rain$v, rain$y, sum); n <- length(an); sg <- sign(outer(an, an, function(i, j) j - i)); Sm <- sum(sg[upper.tri(sg)])
Z <- (Sm - sign(Sm)) / sqrt(n * (n - 1) * (2 * n + 5) / 18); K <- max(sapply(1:(n - 1), function(t) abs(sum(sg[1:t, (t + 1):n]))))
cat(sprintf("Hujan tahunan %.0f +/- %.0f mm; Mann-Kendall Z = %.2f, p = %.2f; Pettitt p = %.2f\n", mean(an), sd(an), Z, 2 * pnorm(-abs(Z)), min(1, 2 * exp(-6 * K^2 / (n^3 + n^2)))))
save_csv(data.frame(year = as.integer(names(an)), rain_mm = as.vector(an)), "gambar3a_hujan_tahunan.csv")
anom <- function(v, m) v - ave(v, m); y <- anom(sqrt(rain$v), rain$m); L <- NULL
for (nm in c("ENSO", "IOD")) { x <- if (nm == "ENSO") nino else dmi; x <- x[x$y >= 1995, ]; x <- anom(x$v, x$m); N <- length(x)
  for (k in 0:12) { p <- y[(k + 1):N]; q <- x[1:(N - k)]; r <- cor(p, q); M <- length(p); r1 <- cor(p[-M], p[-1]) * cor(q[-M], q[-1]); ne <- M * (1 - r1) / (1 + r1); t <- r * sqrt((ne - 2) / (1 - r^2)); L <- rbind(L, data.frame(index = nm, lag = k, r = r, n_eff = ne, p = 2 * pt(-abs(t), ne - 2))) } }
L$q <- p.adjust(L$p, "BH"); save_csv(L, "gambar3b_lag_bulanan.csv")
RR <- seas(rain, sum); E <- seas(nino); D <- seas(dmi); I95 <- list(ENSO = seas(nino[nino$y >= 1995, ]), IOD = seas(dmi[dmi$y >= 1995, ])); M <- NULL
for (nm in names(I95)) for (i in 1:4) for (j in 1:4) { x <- I95[[nm]][, j]; if (j > i) x <- c(NA, x[-30]); t <- cor.test(RR[, i], x); M <- rbind(M, data.frame(index = nm, rain_season = SEASONS[i], index_season = SEASONS[j], lag_months = 3 * ((i - j) %% 4), n = sum(complete.cases(RR[, i], x)), r = unname(t$estimate), p = t$p.value)) }
M$q <- p.adjust(M$p, "BH"); save_csv(M, "gambar3cd_lag_musiman.csv")

# ---- Gambar 4 dan Tabel 3
Hs <- lapply(Hs_m, seas); TT <- list("Rainfall" = RR, "Wind speed" = seas(speed), "Wave height, east" = Hs$east, "Wave height, south" = Hs$south, "SST" = seas(sst)); F <- NULL
for (v in names(TT)) for (s in SEASONS) { q <- TT[[v]][, s]; if (v == "SST") q <- detr(q); z <- na.omit(data.frame(y = q, e = E[, s], d = D[, s])); a <- cor.test(z$y, z$e); b <- cor.test(z$y, z$d); p <- pcor(z$y, z$e, z$d); r <- pcor(z$y, z$d, z$e)
  F <- rbind(F, data.frame(variable = v, season = s, n = nrow(z), r_enso = unname(a$estimate), p_enso = a$p.value, r_iod = unname(b$estimate), p_iod = b$p.value, enso_given_iod = p[1], p_enso_given_iod = p[2], iod_given_enso = r[1], p_iod_given_enso = r[2])) }
sea <- F$variable != "Rainfall"; k <- sum(sea); q <- p.adjust(c(F$p_enso_given_iod[sea], F$p_iod_given_enso[sea]), "BH"); F$q_enso_given_iod <- NA; F$q_iod_given_enso <- NA; F$q_enso_given_iod[sea] <- q[1:k]; F$q_iod_given_enso[sea] <- q[-(1:k)]
q <- p.adjust(c(F$p_enso_given_iod[!sea], F$p_iod_given_enso[!sea]), "BH"); F$q_enso_given_iod[!sea] <- q[1:4]; F$q_iod_given_enso[!sea] <- q[5:8]   # hujan: kelompok uji sendiri (8 uji)
save_csv(F, "gambar4_tabel3_korelasi_parsial.csv")

# ---- Gambar 5
save_csv(data.frame(year = 1995:2024, nino34_SON = E$SON, nino34_DJF = E$DJF, dmi_SON = D$SON, rain_SON_mm = RR$SON, Hs_east_SON_m = Hs$east$SON, Hs_south_DJF_m = Hs$south$DJF), "gambar5_titik_musiman.csv")

# ---- Tabel 2
RD <- lapply(RD_m, seas, f = sum); C <- NULL
for (s in c("JJA", "SON", "DJF")) for (v in c("Rainfall (mm)", "Rough-sea days, east", "Rough-sea days, south")) { X <- list(RR, RD$east, RD$south)[[match(v, c("Rainfall (mm)", "Rough-sea days, east", "Rough-sea days, south"))]][, s]; g <- c()
  for (j in 1:2) { I <- list(E, D)[[j]][, s]; th <- c(.5, .4)[j]; k <- !is.na(X) & !is.na(I); for (m in list(I >= th, abs(I) < th, I <= -th)) g <- c(g, mean(X[k & m]), sum(k & m)) }
  C <- rbind(C, data.frame(season = s, variable = v, t(g))) }
names(C)[-(1:2)] <- as.vector(outer(c("mean", "n"), c("ElNino", "ENSOneutral", "LaNina", "IODpos", "IODneutral", "IODneg"), function(b, a) paste(a, b, sep = "_"))); save_csv(C, "tabel2_komposit.csv")

# ---- Gambar 6 dan Tabel 4 (interval bootstrap memakai pembangkit acak R, jadi bisa berbeda sekitar 0,01-0,02 dari naskah)
three <- function(ix, mo, prev) { x <- ix[ix$m %in% mo, ]; g <- tapply(x$v, x$y, mean); as.vector(g[as.character(1995:2024 - prev)]) }
skill <- function(X, ix, mo, prev, B = 5000) { z <- na.omit(data.frame(y = X, x = three(ix, mo, prev))); n <- nrow(z); p <- cl <- numeric(n)
  for (i in 1:n) { b <- coef(lm(y ~ x, z[-i, ])); p[i] <- b[1] + b[2] * z$x[i]; cl[i] <- mean(z$y[-i]) }
  ms <- function(i) 1 - sum((p[i] - z$y[i])^2) / sum((cl[i] - z$y[i])^2); set.seed(1); b <- replicate(B, ms(sample.int(n, n, TRUE))); ci <- quantile(b, c(.025, .975), names = FALSE)
  data.frame(n = n, MSSS = ms(1:n), lo = ci[1], hi = ci[2], RMSE = sqrt(mean((p - z$y)^2)), RMSE_clim = sqrt(mean((cl - z$y)^2))) }
SPEC <- list(list("JJA", "1 Jun", 3:5, 0), list("SON", "1 Jun", 3:5, 0), list("SON", "1 Aug", 5:7, 0), list("SON", "1 Sep", 6:8, 0), list("DJF", "1 Sep", 6:8, 1), list("DJF", "1 Dec", 9:11, 1)); K <- NULL
for (v in c("Rainfall", "Wave height, east", "Wave height, south")) for (q in SPEC) for (nm in c("ENSO", "IOD")) K <- rbind(K, cbind(data.frame(variable = v, season = q[[1]], issue = q[[2]], predictor = nm), skill(TT[[v]][, q[[1]]], if (nm == "ENSO") nino else dmi, q[[3]], q[[4]])))
save_csv(K, "gambar6_tabel4_skill.csv"); cat("Selesai:", out, "\n")
