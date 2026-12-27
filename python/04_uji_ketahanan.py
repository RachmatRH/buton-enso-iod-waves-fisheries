"""Uji tambahan yang dikutip di naskah v38 (Bagian 2.3, 3.1-3.3, 4.1) dan dokumen telaah. Berdiri sendiri; memanggil 02_analisis.py."""
import io, contextlib, runpy
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("02_analisis.py")))
RR, E, D, Hs, wave, nino, dmi, seas, pcorr, OUT = (g[k] for k in ("RR", "E", "D", "Hs", "wave", "nino", "dmi", "seas", "pcorr", "OUT"))
pc = lambda y, x, z: pcorr(y, x, z)[0]; rows = []
# 1. Pangsa hari laut kasar Mei-September per sel dan ambang
for n in ("east", "south"):
    w = wave[f"Hs_max_{n}"]["1995":]
    for th in (.75, 1.0, 1.25):
        k = w >= th; rows.append(("1 pangsa hari kasar Mei-Sep", n, f"ambang {th} m", k[w.index.month.isin(range(5, 10))].sum() / k.sum(), np.nan, np.nan))
# 2. Bootstrap (5.000 sampel tahun) atas selisih kekuatan hubungan hujan vs gelombang
rng = np.random.default_rng(1)
for s in ("JJA", "SON"):
    for n in ("east", "south"):
        z = pd.concat([RR[s], Hs[n][s], E[s], D[s]], axis=1).dropna().values.astype(float)
        def st(q):
            r, h, e, d = q.T; a = abs(pc(r, e, d)), abs(pc(h, e, d)), abs(pc(r, d, e)), abs(pc(h, d, e)); return a[0] - a[1], a[3] - a[2]
        b = np.array([st(z[rng.integers(0, len(z), len(z))]) for _ in range(5000)]); o = st(z); lo, hi = np.percentile(b, [2.5, 97.5], axis=0)
        rows += [("2a |ENSO parsial| hujan - gelombang", n, s, o[0], lo[0], hi[0]), ("2b |IOD parsial| gelombang - hujan", n, s, o[1], lo[1], hi[1])]
# 3. Ukuran efek: perubahan Hs (m) per 1 SD indeks
for n in ("east", "south"):
    for s, I, l in (("JJA", D, "IOD"), ("SON", D, "IOD"), ("DJF", E, "ENSO")):
        rows.append((f"3 perubahan Hs (m) per 1 SD {l}", n, s, np.polyfit(I[s], Hs[n][s], 1)[0] * I[s].std(), Hs[n][s].mean(), np.nan))   # kolom lo = rata-rata Hs
# 4. Gelombang DJF vs IOD SON sebelumnya, dengan ENSO DJF tetap
d = dmi[dmi.index.month.isin([9, 10, 11])]; p = d.groupby(d.index.year).mean(); p.index += 1
for n in ("east", "south"):
    z = pd.concat([Hs[n].DJF, p, E.DJF], axis=1, keys=["y", "x", "z"]).dropna(); r, pv = pcorr(z.y, z.x, z.z); rows.append(("4 parsial Hs DJF - IOD SON sebelumnya | ENSO DJF (kolom lo = p)", n, "DJF", r, pv, np.nan))
    r, pv = pcorr(z.y, z.z, z.x); rows.append(("4b parsial Hs DJF - ENSO DJF | IOD SON sebelumnya (kolom lo = p)", n, "DJF", r, pv, np.nan)); rows.append(("4c r IOD SON sebelumnya vs ENSO DJF", n, "DJF", z.x.corr(z.z), np.nan, np.nan))
# 4d. Rentang siklus musiman: rata-rata Hs bulanan tertinggi dan terendah
for n in ("east", "south"):
    c = wave[f"Hs_mean_{n}"]["1995":]; c = c.groupby(c.index.month).mean(); rows.append(("4d Hs bulanan: selisih maks-min (lo = min, hi = maks)", n, f"bulan maks {c.idxmax()}, min {c.idxmin()}", c.max() - c.min(), c.min(), c.max()))
# 5. Interval Wilson 95% untuk proporsi survei
for k, l in ((46, "musim berubah"), (44, "rugi finansial; juga tanpa dana bersama"), (45, "pengalaman tidak dicatat")):
    c = stats.binomtest(k, 60).proportion_ci(method="wilson"); rows.append(("5 proporsi survei n=60", l, "", k / 60, c.low, c.high))
T = pd.DataFrame(rows, columns=["uji", "sel_atau_butir", "musim_atau_ambang", "nilai", "lo", "hi"]); T.to_csv(OUT / "uji_ketahanan.csv", index=False); print(T.round(3).to_string())

# Tambahan v33: ukuran sampel efektif pasangan musiman (autokorelasi lag-1 kedua deret)
r1 = lambda x: np.corrcoef(x[:-1], x[1:])[0, 1]; ne = []
for v, X in g["T"].items():
    for s in g["SEASONS"]:
        y = g["detrend"](X[s]) if v == "SST" else X[s]
        for nm, I in (("ENSO", E), ("IOD", D)):
            z = pd.concat([y, I[s]], axis=1).dropna().values; r = r1(z[:, 0]) * r1(z[:, 1]); ne.append((v, s, nm, len(z), len(z) * (1 - r) / (1 + r)))
ne = pd.DataFrame(ne, columns=["variable", "season", "index", "n", "n_eff"]); ne.to_csv(OUT / "n_efektif_musiman.csv", index=False)
print(f"n efektif musiman: {ne.n_eff.min():.1f}-{ne.n_eff.max():.1f}")
