"""Menggambar Gambar 2-7 naskah v38 dari data/turunan dan data/mentah. Hasil: gambar_python/*.png (400 dpi) dan *.pdf (vektor)."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.patches as mp
from scipy import stats
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT / "data" / "mentah"; DER = ROOT / "data" / "turunan"; OUT = ROOT / "gambar_python"; OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": .6, "patch.linewidth": .6, "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": .6, "ytick.major.width": .6,
    "axes.spines.right": False, "axes.spines.top": False, "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
BLUE, ORANGE, GREY, LIGHT, PURPLE = "#2166AC", "#C4511A", "#6B6B6B", "#92B8DB", "#5B4B8A"
SEASONS = ["DJF", "MAM", "JJA", "SON"]
def letter(a, l, dx): a.text(dx, 1.02, l, transform=a.transAxes, fontweight="bold", fontsize=10, ha="left", va="bottom")
def save(f, name): f.savefig(OUT / f"{name}.png"); f.savefig(OUT / f"{name}.pdf"); plt.close(f); print(name)
def heat(a, A, star, lim, white):
    im = a.imshow(A, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    for i in range(A.shape[0]):
        for j in range(A.shape[1]):
            a.text(j, i, f"{A[i, j]:+.2f}".replace("-", "\u2212") + ("*" if star[i, j] else ""), ha="center", va="center", fontsize=8,
                   color="white" if abs(A[i, j]) > white else "black", fontweight="bold" if star[i, j] and white == .5 else "normal")
    a.set_xticks(range(4), SEASONS); a.tick_params(length=0)
    for s in a.spines.values(): s.set_visible(False)
    return im

# ---------- Gambar 2
c = pd.read_csv(DER / "gambar2_klimatologi.csv"); x = np.arange(12)
f, ax = plt.subplots(3, 1, figsize=(6.6, 5.6), layout="constrained", sharex=True, gridspec_kw=dict(height_ratios=[1.15, 1.15, .75]))
g = c[c.variable == "rain_mm"]; ax[0].bar(x, g["mean"], color=LIGHT, edgecolor=BLUE, lw=.8, width=.7)
ax[0].errorbar(x, g["mean"], yerr=np.minimum(g.sd, g["mean"]), fmt="none", ecolor=GREY, lw=.8, capsize=2)
ax[0].set_ylabel("Rainfall (mm month$^{-1}$)"); ax[0].set_title("Land: monthly rainfall, mean \u00b1 SD")
for v, col, m, off, lab in (("rough_east", ORANGE, "o", -.1, "Banda Sea cell (east)"), ("rough_south", BLUE, "s", .1, "Flores Sea cell (south)")):
    g = c[c.variable == v]; ax[1].errorbar(x + off, g["mean"], yerr=[np.minimum(g.sd, g["mean"]), g.sd], color=col, marker=m, ms=4, lw=1.5, elinewidth=.7, capsize=2, label=lab)
ax[1].set_ylabel("Rough-sea days\nper month"); ax[1].set_ylim(0, 28); ax[1].legend(loc="upper left", ncols=2)
ax[1].set_title("Sea: days with maximum significant wave height \u2265 1.0 m, mean \u00b1 SD")
m = pd.read_csv(RAW / "bulan_laporan_masyarakat.csv"); src = list(dict.fromkeys(m.source))
for _, r in m.iterrows():
    i = src.index(r.source); ax[2].barh(i, 1, left=r.month - 1.5, color=GREY if i == 2 else ORANGE, alpha=.45 if i == 2 else .55, height=.55, edgecolor="white")
ax[2].set_yticks(range(3), ["Interviews: too rough\nto fish (east season)", "Access-area plan:\nhigh waves", "Access-area plan:\nstorms more frequent"]); ax[2].invert_yaxis()
ax[2].set_title("Community: months reported as limiting fishing"); ax[2].tick_params(axis="y", length=0); ax[2].set_xticks(x, list("JFMAMJJASOND")); ax[2].set_xlim(-.6, 11.6)
for a, l in zip(ax, "abc"): letter(a, l, -.13)
save(f, "Figure_2")

# ---------- Gambar 3
a_ = pd.read_csv(DER / "gambar3a_hujan_tahunan.csv"); L = pd.read_csv(DER / "gambar3b_lag_bulanan.csv"); M = pd.read_csv(DER / "gambar3cd_lag_musiman.csv")
f, ax = plt.subplots(2, 2, figsize=(6.6, 5.2), layout="constrained"); b = ax[0, 0]
b.bar(a_.year, a_.rain_mm, color=LIGHT, edgecolor=BLUE, lw=.6, width=.75); b.axhline(a_.rain_mm.mean(), color=GREY, ls="--", lw=1); b.set_ylabel("Annual rainfall (mm)")
b.set_title(f"No trend (dashed: mean {a_.rain_mm.mean():,.0f} mm)"); b.set_ylim(0, a_.rain_mm.max() * 1.08); b = ax[0, 1]
for nm, col, mk in (("ENSO", BLUE, "s"), ("IOD", ORANGE, "o")):
    k = L[L["index"] == nm]; b.plot(k.lag, k.r, color=col, lw=1.4)
    for _, w in k.iterrows(): b.plot(w.lag, w.r, mk, ms=5, mfc=col if w.q < .05 else "white", mec=col)
    b.plot([], [], color=col, marker=mk, ms=5, label=nm)
b.axhline(0, color=GREY, lw=.8); b.set_xticks(range(0, 13, 2)); b.set_xlabel("Months by which the index leads"); b.set_ylabel("Correlation with rainfall"); b.set_title("Monthly lag (filled: q < 0.05)"); b.legend(loc="lower right"); b.margins(.06)
for b, i in ((ax[1, 0], "ENSO"), (ax[1, 1], "IOD")):
    k = M[M["index"] == i]; P = lambda v: k.pivot(index="rain_season", columns="index_season", values=v).loc[SEASONS, SEASONS].values
    im = heat(b, P("r"), P("q") < .05, .85, .55); b.set_yticks(range(4), SEASONS); b.set_xlabel("Season of the index"); b.set_title(f"Seasonal lag: {i}")
ax[1, 0].set_ylabel("Season of rainfall"); f.colorbar(im, ax=ax[1, :], ticks=[-.8, -.4, 0, .4, .8]).set_label("Correlation")
for b, l in zip(ax.ravel(), "abcd"): letter(b, l, -.2)
save(f, "Figure_3")

# ---------- Gambar 4
F = pd.read_csv(DER / "gambar4_tabel3_korelasi_parsial.csv"); V = ["Rainfall", "Wind speed", "Wave height, east", "Wave height, south", "SST"]
f, ax = plt.subplots(1, 2, figsize=(6.6, 2.9), layout="constrained", sharey=True)
for b, k, t in ((ax[0], "enso_given_iod", "ENSO, holding the IOD fixed"), (ax[1], "iod_given_enso", "IOD, holding ENSO fixed")):
    P = lambda v: F.pivot(index="variable", columns="season", values=v).loc[V, SEASONS].values
    sig = P("q_" + k) < .05          # q untuk hujan (8 uji) dan laut (32 uji)
    im = heat(b, P(k), sig, .8, .5); b.set_yticks(range(5), V); b.set_title(t); b.axhline(.5, color="black", lw=1.2)
f.colorbar(im, ax=ax, ticks=[-.8, -.4, 0, .4, .8], shrink=.9).set_label("Partial correlation"); letter(ax[0], "a", -.5); letter(ax[1], "b", -.06)
save(f, "Figure_4")

# ---------- Gambar 5
z = pd.read_csv(DER / "gambar5_titik_musiman.csv", index_col=0); f, ax = plt.subplots(1, 3, figsize=(6.9, 2.7), layout="constrained")
def scatter(a, xc, yc, xl, yl, t, ann):
    d = z[[xc, yc]].dropna(); u, v = d[xc], d[yc]; a.scatter(u, v, s=16, color=BLUE, alpha=.75, lw=0); n = len(d)
    p = np.polyfit(u, v, 1); g = np.linspace(u.min(), u.max(), 60); e = v - np.polyval(p, u)
    se = np.sqrt((e ** 2).sum() / (n - 2) * (1 / n + (g - u.mean()) ** 2 / ((u - u.mean()) ** 2).sum())); h = stats.t.ppf(.975, n - 2) * se
    a.plot(g, np.polyval(p, g), color=ORANGE, lw=1.6); a.fill_between(g, np.polyval(p, g) - h, np.polyval(p, g) + h, color=ORANGE, alpha=.18, lw=0)
    for yr, o in ann.items(): a.annotate(str(yr), (u[yr], v[yr]), xytext=o, textcoords="offset points", fontsize=7, color=GREY, ha="center", va="center", arrowprops=dict(arrowstyle="-", lw=.5, color=GREY))
    a.set_xlabel(xl); a.set_ylabel(yl); a.set_title(t); a.margins(.07)
scatter(ax[0], "nino34_SON", "rain_SON_mm", "Ni\u00f1o-3.4, SON (\u00b0C)", "Rainfall, SON (mm)", "SON rainfall: ENSO", {1997: (-24, -12), 2015: (-4, 22), 2022: (18, 4)}); ax[0].set_ylim(-180, 620)
scatter(ax[1], "dmi_SON", "Hs_east_SON_m", "Dipole Mode Index, SON (\u00b0C)", "Wave height, SON (m)", "SON waves: IOD", {1997: (-4, -14), 2019: (-18, 8)})
scatter(ax[2], "nino34_DJF", "Hs_south_DJF_m", "Ni\u00f1o-3.4, DJF (\u00b0C)", "Wave height, DJF (m)", "DJF waves: ENSO", {1998: (-12, 14), 2016: (-2, 18)})
for a, l in zip(ax, "abc"): letter(a, l, -.3)
save(f, "Figure_5")

# ---------- Gambar 6
K = pd.read_csv(DER / "gambar6_tabel4_skill.csv")
SEL = [("SON rainfall\n(ENSO)", "Rainfall", "SON", "ENSO", BLUE, "s"), ("SON waves,\neast (IOD)", "Wave height, east", "SON", "IOD", ORANGE, "o"), ("SON waves,\nsouth (IOD)", "Wave height, south", "SON", "IOD", ORANGE, "^"),
       ("DJF waves,\neast (ENSO)", "Wave height, east", "DJF", "ENSO", PURPLE, "o"), ("DJF waves,\nsouth (ENSO)", "Wave height, south", "DJF", "ENSO", PURPLE, "^")]
f, a = plt.subplots(figsize=(6.5, 3.0), layout="constrained"); x0 = 0; tk = []; tl = []
for lab, v, s, p, col, mk in SEL:
    k = K[(K.variable == v) & (K.season == s) & (K.predictor == p)]; xs = x0 + np.arange(len(k)) * (1.0 if len(k) == 3 else 1.4)
    a.errorbar(xs, k.MSSS, yerr=[k.MSSS - k.lo, k.hi - k.MSSS], fmt="none", ecolor=col, lw=1.2, capsize=3)
    for q, w, lo in zip(xs, k.MSSS, k.lo): a.plot(q, w, mk, ms=6, mfc=col if lo > 0 else "white", mec=col, mew=1.3)
    a.text(xs.mean(), .87, lab, ha="center", va="center", fontsize=8, color=col); tk += list(xs); tl += [i.replace(" ", "\n") for i in k.issue]; x0 = xs[-1] + 1.7
a.axhline(0, color=GREY, lw=.8, ls="--"); a.set_xticks(tk, tl); a.set_ylim(-.5, 1); a.set_xlim(-.7, x0 - .9); a.set_ylabel("Skill score (MSSS)\n0 = climatology"); a.set_xlabel("Forecast issue date")
save(f, "Figure_6")

# ---------- Gambar 7
v = pd.read_csv(RAW / "survei_60_nelayan_jumlah_jawaban.csv"); f, a = plt.subplots(figsize=(6.8, 3.5), layout="constrained"); cs = ["#D9D9D9", LIGHT, BLUE]
for i, r in v.iterrows():
    w = r[["no_rarely", "sometimes", "yes_often"]].astype(int).values; assert w.sum() == 60; l = 0
    for j in range(3):
        q = w[j] / 60 * 100; a.barh(i, q, left=l, color=cs[j], edgecolor="white", height=.72)
        if w[j] >= 6: a.text(l + q / 2, i, str(w[j]), ha="center", va="center", fontsize=7, color="white" if j == 2 else "black")
        l += q
a.set_yticks(range(len(v)), v.item); a.invert_yaxis(); a.set_xlabel("Fishers (%), n = 60; counts in bars"); a.set_xlim(0, 100); a.tick_params(axis="y", length=0); a.axhline(4.5, color="black", lw=.6, ls=":")
f.legend(handles=[mp.Patch(color=c, label=l) for c, l in zip(cs, ["No / rarely", "Sometimes", "Yes / often"])], loc="outside upper center", ncols=3)
save(f, "Figure_7")
