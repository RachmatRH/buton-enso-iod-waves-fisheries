"""Menghitung semua angka untuk Gambar 2-7 dan Tabel 2-4 dari data/mentah ke data/turunan."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT / "data" / "mentah"; OUT = ROOT / "data" / "turunan"; OUT.mkdir(exist_ok=True)
SEASONS = ["DJF", "MAM", "JJA", "SON"]
S = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}

# ---------- data mentah
def index(f):
    d = pd.read_csv(RAW / f); d.columns = ["d", "v"]; d.d = pd.to_datetime(d.d.astype(str).str.strip())
    s = d.set_index("d").v.astype(float); return s[s > -90]["1994":"2024"]
nino, dmi = index("nino34_anomali_NOAA_PSL.csv"), index("dmi_NOAA_PSL.csv")
r = pd.read_csv(RAW / "hujan_bulanan_BMKG_Betoambari_mm.csv").set_index("year"); r.columns = range(1, 13)
rain = r.stack(); rain.index = pd.to_datetime([f"{y}-{m:02d}-01" for y, m in rain.index]); rain = rain.astype(float)
wave = pd.read_csv(RAW / "gelombang_harian_ERA5_m.csv", index_col=0, parse_dates=True)
wind = pd.read_csv(RAW / "angin10m_NCEP_DOE_R2.csv", index_col=0, parse_dates=True); speed = np.hypot(wind.uwnd, wind.vwnd)
sst = pd.read_csv(RAW / "sst_OISST_C.csv", index_col=0, parse_dates=True).sst_C

# ---------- fungsi
def seas(m, how="mean"):
    """Nilai musiman; DJF diberi tahun Januari; musim harus lengkap 3 bulan."""
    d = pd.DataFrame({"v": m}); d["y"] = d.index.year + (d.index.month == 12); d["s"] = d.index.month.map(S)
    t = d.groupby(["y", "s"]).v.agg([how, "count"]); return t[how].where(t["count"] == 3).unstack().loc[1995:2024]
def detrend(s): s = s.dropna(); return s - np.polyval(np.polyfit(s.index, s.values, 1), s.index)
def pcorr(y, x, z):
    """Korelasi parsial y-x dengan z tetap (Pers. 1); uji t dengan df = n - 3."""
    a, b, c = np.corrcoef(y, x)[0, 1], np.corrcoef(y, z)[0, 1], np.corrcoef(x, z)[0, 1]
    q = (a - b * c) / np.sqrt((1 - b * b) * (1 - c * c)); t = q * np.sqrt((len(y) - 3) / (1 - q * q)); return q, 2 * stats.t.sf(abs(t), len(y) - 3)
def bh(p):
    """Benjamini-Hochberg."""
    p = np.asarray(p); o = np.argsort(p); m = len(p); q = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]; z = np.empty(m); z[o] = q; return z

# ---------- Gambar 2: klimatologi
rough = {n: (wave[f"Hs_max_{n}"] >= 1.0).resample("MS").sum() for n in ("east", "south")}
rows = []
for lab, x in (("rain_mm", rain), ("rough_east", rough["east"]["1995":]), ("rough_south", rough["south"]["1995":])):
    g = x.groupby(x.index.month); rows += [(lab, m, g.mean()[m], g.std()[m]) for m in range(1, 13)]
pd.DataFrame(rows, columns=["variable", "month", "mean", "sd"]).to_csv(OUT / "gambar2_klimatologi.csv", index=False)

# ---------- Gambar 3: tren, lag bulanan, lag musiman
a = rain.groupby(rain.index.year).sum(); n = len(a); sg = np.sign(a.values[None, :] - a.values[:, None])
Sm = np.triu(sg, 1).sum(); Z = (Sm - np.sign(Sm)) / np.sqrt(n * (n - 1) * (2 * n + 5) / 18)
K = max(abs(sg[:t, t:].sum()) for t in range(1, n))
print(f"Hujan tahunan {a.mean():.0f} +/- {a.std():.0f} mm; Mann-Kendall Z={Z:.2f} p={2*stats.norm.sf(abs(Z)):.2f}; Pettitt p={min(1, 2*np.exp(-6*K**2/(n**3+n**2))):.2f}")
a.rename_axis("year").rename("rain_mm").to_csv(OUT / "gambar3a_hujan_tahunan.csv")
def anom(x): return x - x.groupby(x.index.month).transform("mean")
y = anom(np.sqrt(rain)); rows = []
for nm, ix in (("ENSO", nino), ("IOD", dmi)):
    x = anom(ix["1995":])
    for k in range(13):
        z = pd.concat([y, x.shift(k)], axis=1).dropna().values; q = np.corrcoef(z.T)[0, 1]
        r1 = np.corrcoef(z[:-1, 0], z[1:, 0])[0, 1] * np.corrcoef(z[:-1, 1], z[1:, 1])[0, 1]
        ne = len(z) * (1 - r1) / (1 + r1); t = q * np.sqrt((ne - 2) / (1 - q * q)); rows.append((nm, k, q, ne, 2 * stats.t.sf(abs(t), ne - 2)))
L = pd.DataFrame(rows, columns=["index", "lag", "r", "n_eff", "p"]); L["q"] = bh(L.p); L.to_csv(OUT / "gambar3b_lag_bulanan.csv", index=False)
RR = seas(rain, "sum"); E, D = seas(nino), seas(dmi); E95, D95 = seas(nino["1995":]), seas(dmi["1995":]); rows = []
for nm, I in (("ENSO", E95), ("IOD", D95)):
    for i, s in enumerate(SEASONS):
        for j, u in enumerate(SEASONS):
            x = I[u].copy()
            if j > i: x.index = x.index + 1          # musim indeks tahun sebelumnya
            z = pd.concat([RR[s], x], axis=1).dropna().values; q, p = stats.pearsonr(z[:, 0], z[:, 1]); rows.append((nm, s, u, 3 * ((i - j) % 4), len(z), q, p))
M = pd.DataFrame(rows, columns=["index", "rain_season", "index_season", "lag_months", "n", "r", "p"]); M["q"] = bh(M.p); M.to_csv(OUT / "gambar3cd_lag_musiman.csv", index=False)

# ---------- Gambar 4 dan Tabel 3: korelasi parsial
Hs = {n: seas(wave[f"Hs_mean_{n}"].resample("MS").mean()) for n in ("east", "south")}
T = {"Rainfall": RR, "Wind speed": seas(speed), "Wave height, east": Hs["east"], "Wave height, south": Hs["south"], "SST": seas(sst)}
rows = []
for v, X in T.items():
    for s in SEASONS:
        q = detrend(X[s]) if v == "SST" else X[s]; z = pd.concat([q, E[s], D[s]], axis=1, keys=["y", "e", "d"]).dropna()
        re, pe = stats.pearsonr(z.y, z.e); rd, pd_ = stats.pearsonr(z.y, z.d); eg, peg = pcorr(z.y, z.e, z.d); dg, pdg = pcorr(z.y, z.d, z.e)
        rows.append((v, s, len(z), re, pe, rd, pd_, eg, peg, dg, pdg))
F = pd.DataFrame(rows, columns=["variable", "season", "n", "r_enso", "p_enso", "r_iod", "p_iod", "enso_given_iod", "p_enso_given_iod", "iod_given_enso", "p_iod_given_enso"])
sea = F.variable != "Rainfall"; k = sea.sum(); q = bh(np.r_[F.p_enso_given_iod[sea], F.p_iod_given_enso[sea]])
F.loc[sea, "q_enso_given_iod"] = q[:k]; F.loc[sea, "q_iod_given_enso"] = q[k:];
q = bh(np.r_[F.p_enso_given_iod[~sea], F.p_iod_given_enso[~sea]]); F.loc[~sea, "q_enso_given_iod"] = q[:4]; F.loc[~sea, "q_iod_given_enso"] = q[4:]   # hujan: kelompok uji sendiri (8 uji)
F.to_csv(OUT / "gambar4_tabel3_korelasi_parsial.csv", index=False)

# ---------- Gambar 5: titik musiman
pd.DataFrame({"nino34_SON": E.SON, "nino34_DJF": E.DJF, "dmi_SON": D.SON, "rain_SON_mm": RR.SON, "Hs_east_SON_m": Hs["east"].SON, "Hs_south_DJF_m": Hs["south"].DJF}).rename_axis("year").to_csv(OUT / "gambar5_titik_musiman.csv")

# ---------- Tabel 2: komposit
RD = {n: seas(rough[n], "sum") for n in rough}; rows = []
for s in ("JJA", "SON", "DJF"):
    for lab, X in (("Rainfall (mm)", RR), ("Rough-sea days, east", RD["east"]), ("Rough-sea days, south", RD["south"])):
        w = [s, lab]
        for I, th in ((E, .5), (D, .4)):
            z = pd.concat([X[s], I[s]], axis=1, keys=["y", "x"]).dropna()
            for m in (z.x >= th, abs(z.x) < th, z.x <= -th): w += [z.y[m].mean(), int(m.sum())]
        rows.append(w)
pd.DataFrame(rows, columns=["season", "variable"] + [f"{a}_{b}" for a in ("ElNino", "ENSOneutral", "LaNina", "IODpos", "IODneutral", "IODneg") for b in ("mean", "n")]).to_csv(OUT / "tabel2_komposit.csv", index=False)

# ---------- Gambar 6 dan Tabel 4: kemampuan prediksi leave-one-year-out
def three(ix, months, prev):
    d = ix[ix.index.month.isin(months)]; g = d.groupby(d.index.year).mean()
    if prev: g.index = g.index + 1
    return g
def skill(X, s, ix, months, prev, B=5000):
    z = pd.concat([X[s], three(ix, months, prev)], axis=1, keys=["y", "x"]).dropna(); y, x = z.y.values, z.x.values; n = len(y); p = np.empty(n); c = np.empty(n)
    for i in range(n):
        k = np.arange(n) != i; p[i] = np.polyval(np.polyfit(x[k], y[k], 1), x[i]); c[i] = y[k].mean()
    ms = lambda i: 1 - ((p[i] - y[i]) ** 2).sum() / ((c[i] - y[i]) ** 2).sum()
    rng = np.random.default_rng(1); b = [ms(rng.integers(0, n, n)) for _ in range(B)]
    return n, ms(np.arange(n)), np.percentile(b, 2.5), np.percentile(b, 97.5), np.sqrt(((p - y) ** 2).mean()), np.sqrt(((c - y) ** 2).mean())
SPEC = [("JJA", "1 Jun", [3, 4, 5], 0), ("SON", "1 Jun", [3, 4, 5], 0), ("SON", "1 Aug", [5, 6, 7], 0), ("SON", "1 Sep", [6, 7, 8], 0), ("DJF", "1 Sep", [6, 7, 8], 1), ("DJF", "1 Dec", [9, 10, 11], 1)]
rows = [(v, s, i, nm, *skill(T[v], s, ix, m, pv)) for v in ("Rainfall", "Wave height, east", "Wave height, south") for s, i, m, pv in SPEC for nm, ix in (("ENSO", nino), ("IOD", dmi))]
pd.DataFrame(rows, columns=["variable", "season", "issue", "predictor", "n", "MSSS", "lo", "hi", "RMSE", "RMSE_clim"]).to_csv(OUT / "gambar6_tabel4_skill.csv", index=False)
print("Selesai:", OUT)
