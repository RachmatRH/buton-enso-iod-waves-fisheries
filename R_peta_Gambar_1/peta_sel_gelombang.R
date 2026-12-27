# Peta dua sel gelombang ERA5: "Banda Sea cell" dan "Flores Sea cell"
# Cara menjalankan di RStudio: buka folder ini, lalu Session > Set Working Directory > To Source File Location, lalu Source.
# Paket: ggplot2, patchwork, ragg
library(ggplot2); library(patchwork)

pantai  <- read.csv("data/garis_pantai_buton_GSHHG.csv")
wilayah <- subset(read.csv("data/garis_pantai_sulawesi_GSHHG.csv"), type == 1)   # type 2 = danau

# Sel grid 0.5 derajat: pusat +/- 0.25 derajat
sel <- data.frame(nama = c("Banda Sea cell", "Flores Sea cell"), lon = c(123.5, 123.0), lat = c(-5.5, -6.0))
warna <- c("Banda Sea cell" = "#D55E00", "Flores Sea cell" = "#0072B2")
teks  <- c("Banda Sea cell" = "#A34700", "Flores Sea cell" = "#005A8C")
stasiun <- data.frame(lon = 122 + 34/60 + 8/3600, lat = -(5 + 29/60 + 13/3600))

xl <- c(122.05, 124.05); yl <- c(-6.55, -4.45)          # batas panel kiri
derajat_lon <- function(x) paste0(format(x, nsmall = 1, trim = TRUE), "°E")
derajat_lat <- function(x) paste0(format(abs(x), nsmall = 1, trim = TRUE), ifelse(x < 0, "°S", ifelse(x > 0, "°N", "°")))
km <- 1 / (111.32 * cos(6.4 * pi / 180))                # 1 km dalam derajat bujur di dekat skala

tema <- theme_bw(base_size = 9) +
  theme(panel.background = element_rect(fill = "#EAF3F8"), panel.grid = element_blank(),
        axis.title = element_blank(), axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 9), plot.title.position = "panel", legend.position = "none",
        plot.tag = element_text(size = 10, face = "bold"))

a <- ggplot() +
  geom_vline(xintercept = seq(121.75, 124.25, .5), colour = "grey80", linewidth = .25) +
  geom_hline(yintercept = seq(-6.75, -4.25, .5), colour = "grey80", linewidth = .25) +
  geom_rect(data = sel, aes(xmin = lon - .25, xmax = lon + .25, ymin = lat - .25, ymax = lat + .25, fill = nama), alpha = .25) +
  geom_polygon(data = pantai, aes(lon, lat, group = id), fill = "#D9D4C7", colour = "grey35", linewidth = .2) +
  geom_rect(data = sel, aes(xmin = lon - .25, xmax = lon + .25, ymin = lat - .25, ymax = lat + .25, colour = nama), fill = NA, linewidth = .9) +
  geom_point(data = sel, aes(lon, lat, colour = nama), shape = 3, size = 2.2, stroke = .9) +
  geom_text(data = sel, aes(lon, lat - .06, colour = nama, label = c("5.5°S, 123.5°E", "6.0°S, 123.0°E")), size = 2.5, vjust = 1) +
  annotate("text", 123.25, -5.20, label = "Banda Sea cell (east)", hjust = 0, size = 2.9, fontface = "bold", colour = teks[1], lineheight = .95) +
  annotate("text", 122.75, -6.31, label = "Flores Sea cell (south)", hjust = 0, size = 2.9, fontface = "bold", colour = teks[2], lineheight = .95) +
  geom_point(data = stasiun, aes(lon, lat), shape = 24, fill = "black", size = 1.9) +
  annotate("text", stasiun$lon - .13, stasiun$lat, label = "Rainfall\nstation", hjust = 1, size = 2.5, lineheight = .95) +
  annotate("text", 122.95, -5.33, label = "Buton Island", size = 2.7, fontface = "bold") +
  annotate("text", 123.65, -4.62, label = "Banda Sea", size = 3, fontface = "italic", colour = "#33607A") +
  annotate("text", 122.38, -6.06, label = "Flores Sea", size = 3, fontface = "italic", colour = "#33607A") +
  annotate("segment", x = 123.45, xend = 123.45 + 50 * km, y = -6.45, yend = -6.45, linewidth = 1) +
  annotate("text", 123.45 + 25 * km, -6.40, label = "50 km", size = 2.5) +
  annotate("segment", x = 122.15, xend = 122.15, y = -4.72, yend = -4.56, arrow = arrow(length = unit(.08, "in"), type = "closed")) +
  annotate("text", 122.15, -4.77, label = "N", size = 2.8) +
  scale_colour_manual(values = teks) + scale_fill_manual(values = warna) +
  scale_x_continuous(breaks = seq(122.5, 124, .5), labels = derajat_lon) + scale_y_continuous(breaks = seq(-6.5, -4.5, .5), labels = derajat_lat) +
  coord_fixed(ratio = 1 / cos(5.5 * pi / 180), xlim = xl, ylim = yl, expand = FALSE) +
  labs(title = "ERA5 wave cells used in the study", tag = "a") + tema

b <- ggplot() +
  geom_polygon(data = wilayah, aes(lon, lat, group = id), fill = "#D9D4C7", colour = "grey45", linewidth = .15) +
  geom_rect(data = sel, aes(xmin = lon - .25, xmax = lon + .25, ymin = lat - .25, ymax = lat + .25, fill = nama), colour = NA) +
  annotate("rect", xmin = xl[1], xmax = xl[2], ymin = yl[1], ymax = yl[2], fill = NA, colour = "black", linewidth = .5) +
  annotate("text", 120.22, -2.2, label = "Sulawesi", size = 2.5) +
  annotate("text", 125.3, -4.0, label = "Banda\nSea", size = 2.6, fontface = "italic", colour = "#33607A", lineheight = .95) +
  annotate("text", 119.0, -7.0, label = "Flores Sea", size = 2.6, fontface = "italic", colour = "#33607A") +
  scale_fill_manual(values = warna) +
  scale_x_continuous(breaks = c(118, 120, 122, 124, 126), labels = function(x) paste0(x, "°E")) +
  scale_y_continuous(breaks = seq(-8, 2, 2), labels = function(x) paste0(abs(x), ifelse(x < 0, "°S", ifelse(x > 0, "°N", "°")))) +
  coord_fixed(ratio = 1 / cos(3 * pi / 180), xlim = c(117.5, 126.5), ylim = c(-8.4, 2.3), expand = FALSE) +
  labs(title = "Regional setting", tag = "b") + tema

g <- a + b + plot_layout(widths = c(1.45, 1))
ggsave("Peta_sel_gelombang_ERA5.png", g, width = 7.2, height = 4.4, dpi = 400, device = ragg::agg_png, bg = "white")
