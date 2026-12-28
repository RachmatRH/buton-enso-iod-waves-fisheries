# Menggambar Gambar 2-7 dengan ggplot2 dari data/turunan_R. Isi sama dengan naskah; huruf dan tata letak sedikit berbeda dari versi Python.
# Paket: install.packages(c("ggplot2", "patchwork")).  Jalankan:  Rscript R/02_gambar.R
library(ggplot2); library(patchwork)
root <- if (dir.exists("data/mentah")) "." else ".."
der <- function(f) read.csv(file.path(root, "data", "turunan_R", f)); raw <- function(f) read.csv(file.path(root, "data", "mentah", f))
out <- file.path(root, "gambar_R"); dir.create(out, showWarnings = FALSE)
BLUE <- "#2166AC"; ORANGE <- "#C4511A"; GREY <- "#6B6B6B"; LIGHT <- "#92B8DB"; PURPLE <- "#5B4B8A"; SEASONS <- c("DJF", "MAM", "JJA", "SON")
theme_set(theme_classic(base_size = 9) + theme(plot.title = element_text(size = 9), plot.tag = element_text(face = "bold", size = 10), axis.text = element_text(size = 7, colour = "black"), legend.title = element_blank(), legend.text = element_text(size = 8), axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3)))
simpan <- function(p, nama, w, h) { ggsave(file.path(out, paste0(nama, ".png")), p, width = w, height = h, dpi = 400, bg = "white"); ggsave(file.path(out, paste0(nama, ".pdf")), p, width = w, height = h, device = cairo_pdf); cat(nama, "\n") }
minus <- function(x) gsub("-", "\u2212", sprintf("%+.2f", x))
heat <- function(d, x, y, r, star, lim, white, judul) { d$lab <- paste0(minus(d[[r]]), ifelse(d[[star]], "*", "")); ggplot(d, aes(.data[[x]], .data[[y]], fill = .data[[r]])) + geom_tile() +
  geom_text(aes(label = lab, colour = abs(.data[[r]]) > white, fontface = ifelse(.data[[star]], "bold", "plain")), size = 2.8, show.legend = FALSE) + scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white")) +
  scale_fill_distiller(palette = "RdBu", limits = c(-lim, lim), breaks = c(-.8, -.4, 0, .4, .8)) + coord_cartesian(expand = FALSE) + labs(title = judul, x = NULL, y = NULL) + theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.title = element_text(size = 8)) }
bulan <- scale_x_continuous(breaks = 1:12, labels = strsplit("JFMAMJJASOND", "")[[1]], limits = c(.4, 12.6), expand = c(0, 0))

# Gambar 2
c2 <- der("gambar2_klimatologi.csv"); c2$lo <- pmax(c2$mean - c2$sd, 0); c2$hi <- c2$mean + c2$sd; g <- subset(c2, variable == "rain_mm"); s <- subset(c2, variable != "rain_mm"); s$sel <- ifelse(s$variable == "rough_east", "Banda Sea cell (east)", "Flores Sea cell (south)"); s$x <- s$month + ifelse(s$variable == "rough_east", -.1, .1)
a <- ggplot(g, aes(month, mean)) + geom_col(fill = LIGHT, colour = BLUE, width = .7, linewidth = .3) + geom_errorbar(aes(ymin = lo, ymax = hi), width = .15, colour = GREY, linewidth = .3) + bulan + labs(title = "Land: monthly rainfall, mean \u00b1 SD", x = NULL, y = expression("Rainfall (mm month"^-1 * ")"))
b <- ggplot(s, aes(x, mean, colour = sel, shape = sel)) + geom_errorbar(aes(ymin = lo, ymax = hi), width = .15, linewidth = .3, show.legend = FALSE) + geom_line(linewidth = .6) + geom_point(size = 1.6) + scale_colour_manual(values = c(ORANGE, BLUE)) + scale_shape_manual(values = c(16, 15)) + bulan + ylim(0, 28) + labs(title = "Sea: days with maximum significant wave height \u2265 1.0 m, mean \u00b1 SD", x = NULL, y = "Rough-sea days\nper month") + theme(legend.position = "inside", legend.position.inside = c(.3, .95), legend.direction = "horizontal", legend.background = element_blank())
m <- raw("bulan_laporan_masyarakat.csv"); lv <- unique(m$source); m$source <- factor(m$source, rev(lv)); lb <- setNames("Interviews: too rough\nto fish (east season)", lv)
k <- ggplot(m, aes(month, source)) + geom_tile(height = .55, colour = "white", fill = "#DF9F80") + scale_y_discrete(labels = lb) + bulan + labs(title = "Community: months reported as limiting fishing", x = NULL, y = NULL)
simpan(a / b / k + plot_layout(heights = c(1.15, 1.15, .28)) + plot_annotation(tag_levels = "a"), "Figure_2", 6.6, 5.0)

# Gambar 3
h <- der("gambar3a_hujan_tahunan.csv"); L <- der("gambar3b_lag_bulanan.csv"); M <- der("gambar3cd_lag_musiman.csv"); M$star <- M$q < .05; M$index_season <- factor(M$index_season, SEASONS); M$rain_season <- factor(M$rain_season, rev(SEASONS))
a <- ggplot(h, aes(year, rain_mm)) + geom_col(fill = LIGHT, colour = BLUE, width = .75, linewidth = .25) + geom_hline(yintercept = mean(h$rain_mm), linetype = 2, colour = GREY, linewidth = .4) + scale_y_continuous(expand = expansion(c(0, .08))) + labs(title = sprintf("No trend (dashed: mean %s mm)", format(round(mean(h$rain_mm)), big.mark = ",")), x = NULL, y = "Annual rainfall (mm)")
b <- ggplot(L, aes(lag, r, colour = index)) + geom_hline(yintercept = 0, colour = GREY, linewidth = .3) + geom_line(linewidth = .55) + geom_point(aes(shape = index, fill = ifelse(q < .05, index, "ns")), size = 1.9) + scale_shape_manual(values = c(ENSO = 22, IOD = 21)) + scale_colour_manual(values = c(ENSO = BLUE, IOD = ORANGE)) + scale_fill_manual(values = c(ENSO = BLUE, IOD = ORANGE, ns = "white"), guide = "none") + scale_x_continuous(breaks = seq(0, 12, 2)) + labs(title = "Monthly lag (filled: q < 0.05)", x = "Months by which the index leads", y = "Correlation with rainfall") + theme(legend.position = "inside", legend.position.inside = c(.85, .2))
p <- lapply(c("ENSO", "IOD"), function(i) heat(M[M$index == i, ], "index_season", "rain_season", "r", "star", .85, .55, paste("Seasonal lag:", i)) + labs(x = "Season of the index", fill = "Correlation"))
simpan((a | b) / (p[[1]] + labs(y = "Season of rainfall") + theme(legend.position = "none") | p[[2]]) + plot_annotation(tag_levels = "a"), "Figure_3", 6.6, 5.2)

# Gambar 4
F <- der("gambar4_tabel3_korelasi_parsial.csv"); V <- c("Rainfall", "Wind speed", "Wave height, east", "Wave height, south", "SST"); F$season <- factor(F$season, SEASONS); F$variable <- factor(F$variable, rev(V))
F$s1 <- F$q_enso_given_iod < .05; F$s2 <- F$q_iod_given_enso < .05
g <- geom_hline(yintercept = 4.5, linewidth = .5)
simpan((heat(F, "season", "variable", "enso_given_iod", "s1", .8, .5, "ENSO, holding the IOD fixed") + g + theme(legend.position = "none") | heat(F, "season", "variable", "iod_given_enso", "s2", .8, .5, "IOD, holding ENSO fixed") + g + labs(fill = "Partial\ncorrelation") + theme(axis.text.y = element_blank())) + plot_annotation(tag_levels = "a"), "Figure_4", 6.6, 2.9)

# Gambar 5
z <- der("gambar5_titik_musiman.csv")
sc <- function(x, y, xl, yl, t, yr) { d <- na.omit(z[, c("year", x, y)]); names(d) <- c("year", "x", "y"); ggplot(d, aes(x, y)) + geom_smooth(method = "lm", formula = y ~ x, colour = ORANGE, fill = ORANGE, alpha = .18, linewidth = .6) + geom_point(colour = BLUE, alpha = .75, size = 1.3) + geom_text(data = d[d$year %in% yr, ], aes(label = year), size = 2.3, colour = GREY, vjust = ifelse(d$year[d$year %in% yr] == 1997, 1.9, -.8)) + labs(title = t, x = xl, y = yl) + scale_y_continuous(expand = expansion(.09)) + scale_x_continuous(expand = expansion(.09)) }
simpan(sc("nino34_SON", "rain_SON_mm", "Ni\u00f1o-3.4, SON (\u00b0C)", "Rainfall, SON (mm)", "SON rainfall: ENSO", c(1997, 2015, 2022)) | sc("dmi_SON", "Hs_east_SON_m", "Dipole Mode Index, SON (\u00b0C)", "Wave height, SON (m)", "SON waves: IOD", c(1997, 2019)) | sc("nino34_DJF", "Hs_south_DJF_m", "Ni\u00f1o-3.4, DJF (\u00b0C)", "Wave height, DJF (m)", "DJF waves: ENSO", c(1998, 2016)) + plot_annotation(tag_levels = "a"), "Figure_5", 6.9, 2.7)

# Gambar 6
K <- der("gambar6_tabel4_skill.csv"); P <- data.frame(variable = c("Rainfall", "Wave height, east", "Wave height, south", "Wave height, east", "Wave height, south"), season = c("SON", "SON", "SON", "DJF", "DJF"), predictor = c("ENSO", "IOD", "IOD", "ENSO", "ENSO"), lab = c("SON rainfall\n(ENSO)", "SON waves,\neast (IOD)", "SON waves,\nsouth (IOD)", "DJF waves,\neast (ENSO)", "DJF waves,\nsouth (ENSO)"), col = c(BLUE, ORANGE, ORANGE, PURPLE, PURPLE), sh = c(22, 21, 24, 21, 24))
d <- merge(K, P); d$lab <- factor(d$lab, P$lab); d$issue <- factor(d$issue, c("1 Jun", "1 Aug", "1 Sep", "1 Dec")); d$fill <- ifelse(d$lo > 0, d$col, "white")
simpan(ggplot(d, aes(issue, MSSS)) + geom_hline(yintercept = 0, linetype = 2, colour = GREY, linewidth = .3) + geom_errorbar(aes(ymin = lo, ymax = hi, colour = col), width = .2, linewidth = .5) + geom_point(aes(colour = col, fill = fill, shape = sh), size = 2.2, stroke = .6) + scale_colour_identity() + scale_fill_identity() + scale_shape_identity() + facet_grid(~lab, scales = "free_x", space = "free_x") + ylim(-.5, 1) + labs(x = "Forecast issue date", y = "Skill score (MSSS)\n0 = climatology") + theme(strip.background = element_blank(), strip.text = element_text(size = 8)), "Figure_6", 6.5, 3)

# Gambar 7
v <- raw("survei_60_nelayan_jumlah_jawaban.csv"); J <- c("No / rarely", "Sometimes", "Yes / often"); d <- data.frame(item = factor(rep(v$item, 3), rev(v$item)), jawab = factor(rep(J, each = nrow(v)), J), n = c(v$no_rarely, v$sometimes, v$yes_often)); stopifnot(all(tapply(d$n, d$item, sum) == 60))
simpan(ggplot(d, aes(n / 60 * 100, item, fill = jawab)) + geom_col(position = position_stack(reverse = TRUE), width = .72, colour = "white") + geom_text(aes(label = ifelse(n >= 6, n, ""), colour = jawab == "Yes / often"), position = position_stack(vjust = .5, reverse = TRUE), size = 2.4, show.legend = FALSE) + geom_hline(yintercept = 5.5, linetype = 3, linewidth = .3) + scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white")) + scale_fill_manual(values = c("#D9D9D9", LIGHT, BLUE)) + scale_x_continuous(expand = c(0, 0)) + labs(x = "Fishers (%), n = 60; counts in bars", y = NULL) + theme(legend.position = "top", axis.ticks.y = element_blank(), plot.margin = margin(5, 10, 5, 5)), "Figure_7", 6.8, 3.5)
