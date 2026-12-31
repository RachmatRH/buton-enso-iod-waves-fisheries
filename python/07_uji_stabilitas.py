"""Uji ketahanan hasil (Bagian 2.3, 2.5, 3.2, 3.3 naskah):
A. korelasi parsial pada dua paruh catatan (1995-2009 dan 2010-2024);
B. uji permutasi untuk 36 skor Tabel 4, lalu koreksi Benjamini-Hochberg;
C. model dilatih pada satu paruh dan diuji pada paruh lainnya;
D. pengaruh indeks terhadap jumlah hari laut kasar pada ambang 0,75; 1,0; dan 1,25 m.
Keluaran: data/turunan/uji_stabilitas.csv. Data hujan BMKG tidak ada di GitHub (lihat README)."""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT / "data" / "mentah"; OUT = ROOT / "data" / "turunan"; OUT.mkdir(exist_ok=True)
YEARS = np.arange(1995, 2025); M = {"DJF": [-1, 1, 2], "MAM": [3, 4, 5], "JJA": [6, 7, 8], "SON": [9, 10, 11]}

def index(f):
    d = pd.read_csv(RAW / f); d.columns = ["d", "v"]; d.d = pd.to_datetime(d.d.astype(str).str.strip())
    s = d.set_index("d").v.astype(float); return s[s > -90]["1994":"2024"]
IDX = {"ENSO": index("nino34_anomali_NOAA_PSL.csv"), "IOD": index("dmi_NOAA_PSL.csv")}
r = pd.read_csv(RAW / "hujan_bulanan_BMKG_Betoambari_mm.csv").set_index("year")
rain = pd.Series(r.values.ravel().astype(float), index=pd.to_datetime([f"{y}-{m:02d}-01" for y in r.index for m in range(1, 13)]))
wave = pd.read_csv(RAW / "gelombang_harian_ERA5_m.csv", index_col=0, parse_dates=True)
HS = {c: wave[f"Hs_mean_{c}"].resample("MS").mean() for c in ("east", "south")}

def month(s, y, m): return s.get(pd.Timestamp(y, m, 1), np.nan)
def seas(s, k, how="mean"):
    """Nilai musiman; DJF memakai Desember tahun sebelumnya; musim harus lengkap."""
    v = np.array([[month(s, y - 1, 12) if m == -1 else month(s, y, m) for m in M[k]] for y in YEARS], float)
    return v.sum(1) if how == "sum" else v.mean(1)
def window(s, months, prev): return np.array([np.mean([month(s, y - prev, m) for m in months]) for y in YEARS])
def bh(p):
    p = np.asarray(p); o = np.argsort(p); n = len(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]; return q.clip(max=1)
def partial(y, x, z):
    a, b, c = np.corrcoef(y, x)[0, 1], np.corrcoef(y, z)[0, 1], np.corrcoef(x, z)[0, 1]
    return (a - b * c) / np.sqrt((1 - b * b) * (1 - c * c))
def msss(y, x):
    """Skor leave-one-year-out terhadap klimatologi yang juga dihitung tanpa tahun itu."""
    n = len(y); xb, yb = (x.sum() - x) / (n - 1), (y.sum() - y) / (n - 1)
    sxy = (x * y).sum() - x * y - (n - 1) * xb * yb; sxx = (x * x).sum() - x * x - (n - 1) * xb ** 2
    f = yb + sxy / sxx * (x - xb); return 1 - ((y - f) ** 2).sum() / ((y - yb) ** 2).sum()
def split(y, x, train, test):
    b = np.polyfit(x[train], y[train], 1); return 1 - ((y[test] - np.polyval(b, x[test])) ** 2).sum() / ((y[test] - y[train].mean()) ** 2).sum()

V = {"Rainfall": lambda k: seas(rain, k, "sum"), "Wave height, east": lambda k: seas(HS["east"], k), "Wave height, south": lambda k: seas(HS["south"], k)}
first = YEARS <= 2009; rows = []

# A. korelasi parsial per paruh
for v, k, i in (("Rainfall", "JJA", "ENSO"), ("Rainfall", "SON", "ENSO"), ("Wave height, east", "JJA", "IOD"), ("Wave height, south", "JJA", "IOD"), ("Wave height, east", "SON", "IOD"),
                ("Wave height, south", "SON", "IOD"), ("Wave height, east", "DJF", "ENSO"), ("Wave height, south", "DJF", "ENSO")):
    y, x, z = V[v](k), seas(IDX[i], k), seas(IDX["IOD" if i == "ENSO" else "ENSO"], k)
    rows.append(dict(uji="A_korelasi_parsial", variabel=v, musim=k, indeks=i, semua=partial(y, x, z), paruh_1=partial(y[first], x[first], z[first]), paruh_2=partial(y[~first], x[~first], z[~first])))

# B dan C. 36 skor Tabel 4
SPEC = [("JJA", "1 Jun", [3, 4, 5], 0), ("SON", "1 Jun", [3, 4, 5], 0), ("SON", "1 Aug", [5, 6, 7], 0), ("SON", "1 Sep", [6, 7, 8], 0), ("DJF", "1 Sep", [6, 7, 8], 1), ("DJF", "1 Dec", [9, 10, 11], 1)]
rng = np.random.default_rng(7); S = []
for v in V:
    for k, t, months, prev in SPEC:
        for i in IDX:
            y, x = V[v](k), window(IDX[i], months, prev); ok = ~(np.isnan(y) | np.isnan(x)); y, x, f = y[ok], x[ok], first[ok]; o = msss(y, x)
            p = (sum(msss(y, rng.permutation(x)) >= o for _ in range(5000)) + 1) / 5001
            S.append(dict(uji="B_C_skor", variabel=v, musim=k, tanggal=t, indeks=i, semua=o, p_permutasi=p, latih_paruh1_uji_paruh2=split(y, x, f, ~f), latih_paruh2_uji_paruh1=split(y, x, ~f, f)))
for s, q in zip(S, bh([s["p_permutasi"] for s in S])): s["q_BH"] = q
rows += S

# D. ambang hari laut kasar
z = lambda a: (a - a.mean()) / a.std(ddof=1)
for th in (0.75, 1.0, 1.25):
    for k in ("DJF", "JJA", "SON"):
        for c in ("east", "south"):
            y = seas((wave[f"Hs_max_{c}"] >= th).astype(int).resample("MS").sum(), k, "sum"); A = np.c_[np.ones(30), z(seas(IDX["ENSO"], k)), z(seas(IDX["IOD"], k))]
            e = np.linalg.lstsq(A, y, rcond=None)[0]; g = np.random.default_rng(1)
            b = np.array([np.linalg.lstsq(A[j], y[j], rcond=None)[0] for j in g.integers(0, 30, (5000, 30))]); lo, hi = np.percentile(b, [2.5, 97.5], axis=0)
            for n, i in enumerate(IDX, 1): rows.append(dict(uji="D_ambang", variabel=f"Rough-sea days, {c}", musim=k, indeks=i, ambang_m=th, semua=e[n], lo=lo[n], hi=hi[n]))
T = pd.DataFrame(rows); T.round(4).to_csv(OUT / "uji_stabilitas.csv", index=False)
for u, g in T.groupby("uji"): print(f"\n{u}\n", g.dropna(axis=1, how="all").drop(columns="uji").round(3).to_string(index=False))
b = T[T.uji == "B_C_skor"]; print("\nq < 0,05:", int((b.q_BH < 0.05).sum()), "dari", len(b))
