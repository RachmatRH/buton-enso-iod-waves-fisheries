"""Uji tambahan yang dikutip di naskah v42 (Bagian 3.1-3.3 dan 4.2). Berdiri sendiri; hanya perlu NumPy dan pandas.
1. Kestabilan musim laut kasar antartahun.  2. Perubahan jumlah hari laut kasar per 1 SD indeks (indeks lain dibuat tetap).
3. Korelasi hujan dan gelombang pada musim yang sama.  4. Kemampuan prediksi bila data indeks terlambat satu bulan."""
from pathlib import Path
import numpy as np, pandas as pd
A = Path(__file__).resolve().parents[1] / "data"; RAW = A / "mentah"; OUT = A / "turunan"; OUT.mkdir(exist_ok=True)
YR = range(1995, 2025); P = lambda y, m: pd.Period(f"{y}-{m:02d}", freq="M"); rows = []
def indeks(f):
    d = pd.read_csv(RAW / f); d.columns = ["d", "v"]; d["d"] = pd.to_datetime(d.d.astype(str).str.strip()); d = d[(d.v > -90) & (d.d >= "1994-01-01") & (d.d <= "2024-12-31")]
    return pd.Series(d.v.values, index=pd.PeriodIndex(d.d, freq="M"))
X = {"ENSO": indeks("nino34_anomali_NOAA_PSL.csv"), "IOD": indeks("dmi_NOAA_PSL.csv")}
h = pd.read_csv(RAW / "hujan_bulanan_BMKG_Betoambari_mm.csv")
hujan = pd.Series(h.iloc[:, 1:13].values.ravel().astype(float), index=pd.PeriodIndex([f"{y}-{m:02d}" for y in h.iloc[:, 0].astype(int) for m in range(1, 13)], freq="M"))
w = pd.read_csv(RAW / "gelombang_harian_ERA5_m.csv"); b = pd.PeriodIndex(pd.to_datetime(w.date), freq="M")
HS = {c: w[f"Hs_mean_{c}"].groupby(b).mean() for c in ("east", "south")}
RD = {c: (w[f"Hs_max_{c}"] >= 1).astype(int).groupby(b).sum() for c in ("east", "south")}
MO = {"DJF": [-1, 1, 2], "JJA": [6, 7, 8], "SON": [9, 10, 11]}      # -1 = Desember tahun sebelumnya
def musim(s, ms, f="mean"):
    v = [s.reindex([P(y - 1, 12) if m == -1 else P(y, m) for m in ms]) for y in YR]
    return np.array([np.nan if q.isna().any() else getattr(q, f)() for q in v], float)
z = lambda a: (a - a.mean()) / a.std(ddof=1)
def add(uji, sel, ket, nilai, lo=np.nan, hi=np.nan): rows.append((uji, sel, ket, nilai, lo, hi))
# 1
for c in RD:
    T = pd.DataFrame({m: [RD[c][P(y, m)] for y in YR] for m in range(1, 13)}); s = T[[5, 6, 7, 8, 9]].sum(axis=1) / T.sum(axis=1); j = T[[6, 7, 8]].sum(axis=1)
    add("1 pangsa Mei-Sep per tahun (median, min, maks)", c, "", s.median(), s.min(), s.max()); add("1 hari JJA (rata-rata, min, maks)", c, "", j.mean(), j.min(), j.max()); add("1 hari Okt+Nov, maks", c, "", T[[10, 11]].sum(axis=1).max())
# 2
for s in MO:
    E, D = [z(musim(X[i], MO[s])) for i in ("ENSO", "IOD")]; M = np.c_[np.ones(30), E, D]
    for c in RD:
        Y = musim(RD[c], MO[s], "sum"); g = np.random.default_rng(1); fit = lambda i: np.linalg.lstsq(M[i], Y[i], rcond=None)[0][1:]
        B = [fit(g.integers(0, 30, 30)) for _ in range(5000)]; lo, hi = np.percentile(B, [2.5, 97.5], axis=0); o = fit(np.arange(30))
        for k, n in enumerate(("ENSO", "IOD")): add(f"2 hari laut kasar per 1 SD {n}, indeks lain tetap", c, s, o[k], lo[k], hi[k])
# 3 (kolom lo = p permutasi, 5.000 kali)
def kor(a, y):
    k = ~np.isnan(a) & ~np.isnan(y); a, y = a[k], y[k]; r = np.corrcoef(a, y)[0, 1]; g = np.random.default_rng(1)
    return r, (sum(abs(np.corrcoef(g.permutation(a), y)[0, 1]) >= abs(r) for _ in range(5000)) + 1) / 5001
for s in MO:
    for c in HS: add("3 r hujan vs tinggi gelombang", c, s, *kor(musim(hujan, MO[s], "sum"), musim(HS[c], MO[s]))); add("3 r hujan vs hari laut kasar", c, s, *kor(musim(hujan, MO[s], "sum"), musim(RD[c], MO[s], "sum")))
# 4
def msss(Y, x, B=5000):
    k = ~np.isnan(Y) & ~np.isnan(x); Y, x = Y[k], x[k]; n = len(Y); F, C = [], []
    for i in range(n): j = np.arange(n) != i; F.append(np.polyval(np.polyfit(x[j], Y[j], 1), x[i])); C.append(Y[j].mean())
    e, q = (np.array(F) - Y) ** 2, (np.array(C) - Y) ** 2; I = np.random.default_rng(1).integers(0, n, (B, n)); bs = 1 - e[I].sum(1) / q[I].sum(1)
    return (1 - e.sum() / q.sum(), *np.percentile(bs, [2.5, 97.5]))
jendela = lambda s, ms, lalu: np.array([s.reindex([P(y - lalu, m) for m in ms]).mean() for y in YR])
UJI = [("hujan SON, 1 Agu", "stasiun", musim(hujan, MO["SON"], "sum"), "ENSO", [5, 6, 7], 0), ("hujan SON, 1 Sep", "stasiun", musim(hujan, MO["SON"], "sum"), "ENSO", [6, 7, 8], 0)]
for c in HS:
    for i in X: UJI += [("tinggi gelombang DJF, 1 Des", c, musim(HS[c], MO["DJF"]), i, [9, 10, 11], 1), ("hari laut kasar DJF, 1 Des", c, musim(RD[c], MO["DJF"], "sum"), i, [9, 10, 11], 1)]
for n, c, Y, i, ms, lalu in UJI:
    add(f"4 MSSS {n}", c, f"{i}, jendela naskah", *msss(Y, jendela(X[i], ms, lalu))); add(f"4 MSSS {n}", c, f"{i}, satu bulan lebih awal", *msss(Y, jendela(X[i], [m - 1 for m in ms], lalu)))
t = pd.DataFrame(rows, columns=["uji", "sel", "keterangan", "nilai", "lo", "hi"]).round(3); t.to_csv(OUT / "uji_hari_dan_jeda.csv", index=False); print(t.to_string())
