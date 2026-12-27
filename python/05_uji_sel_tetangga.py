"""Alasan pemilihan sel gelombang (Bagian 2.2) dan uji dengan sel tetangga. Berdiri sendiri: hanya memakai data publik di repositori ini.
Bagian A: proporsi daratan setiap sel 0.5 derajat di sekitar Buton. Bagian B: analisis gelombang diulang pada tiga sel laut tetangga."""
from pathlib import Path
import numpy as np, pandas as pd
from matplotlib.path import Path as Poligon
from scipy import stats
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT / "data" / "mentah"; OUT = ROOT / "data" / "turunan"; OUT.mkdir(exist_ok=True)

# ---------- A. Proporsi daratan (garis pantai GSHHG, titik uji setiap 0.005 derajat)
pantai = pd.read_csv(ROOT / "R_peta_Gambar_1" / "data" / "garis_pantai_buton_GSHHG.csv")
poli = [Poligon(d[["lon", "lat"]].values) for _, d in pantai.groupby("id")]
buton = next(p for p in poli if p.contains_point((122.95, -5.33))); B = buton.vertices; h = .005; rows = []
for la in (-4.5, -5.0, -5.5, -6.0):
    for lo in (122.5, 123.0, 123.5):
        x, y = np.meshgrid(np.arange(lo - .25 + h / 2, lo + .25, h), np.arange(la - .25 + h / 2, la + .25, h)); P = np.c_[x.ravel(), y.ravel()]
        darat = np.any([p.contains_points(P) for p in poli], axis=0)
        dx = (B[:, 0] - np.clip(B[:, 0], lo - .25, lo + .25)) * 111.32 * np.cos(np.radians(la)); dy = (B[:, 1] - np.clip(B[:, 1], la - .25, la + .25)) * 110.57
        rows.append((la, lo, 100 * darat.mean(), 100 * buton.contains_points(P).mean(), np.hypot(dx, dy).min()))
L = pd.DataFrame(rows, columns=["lat", "lon", "daratan_persen", "pulau_buton_persen", "jarak_tepi_sel_ke_pantai_buton_km"])
L.round(1).to_csv(OUT / "proporsi_daratan_sel.csv", index=False); print(L.round(1).to_string(index=False), "\n")

# ---------- B. Uji sel tetangga (metode sama dengan 02_analisis.py)
SEL = {"east": "5.5S 123.5E (dipakai)", "south": "6.0S 123.0E (dipakai)", "ne": "5.0S 123.5E", "sw": "6.0S 122.5E", "se": "6.0S 123.5E"}
S = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}
W = pd.concat([pd.read_csv(RAW / f, index_col=0, parse_dates=True) for f in ("gelombang_harian_ERA5_m.csv", "gelombang_harian_ERA5_sel_tetangga_m.csv")], axis=1)
def index(f):
    d = pd.read_csv(RAW / f); d.columns = ["d", "v"]; s = d.set_index(pd.to_datetime(d.d.astype(str).str.strip())).v.astype(float); return s[s > -90]["1994":"2024"]
nino, dmi = index("nino34_anomali_NOAA_PSL.csv"), index("dmi_NOAA_PSL.csv")
def seas(m, how="mean"):
    d = pd.DataFrame({"v": m}); d["y"] = d.index.year + (d.index.month == 12); d["s"] = d.index.month.map(S)
    t = d.groupby(["y", "s"]).v.agg([how, "count"]); return t[how].where(t["count"] == 3).unstack().loc[1995:2024]
def pcorr(y, x, z):
    a, b, c = np.corrcoef(y, x)[0, 1], np.corrcoef(y, z)[0, 1], np.corrcoef(x, z)[0, 1]
    q = (a - b * c) / np.sqrt((1 - b * b) * (1 - c * c)); t = q * np.sqrt((len(y) - 3) / (1 - q * q)); return q, 2 * stats.t.sf(abs(t), len(y) - 3)
def skill(Y, ix, months, prev, B=5000):
    g = ix[ix.index.month.isin(months)]; g = g.groupby(g.index.year).mean(); g.index = g.index + prev
    z = pd.concat([Y, g], axis=1, keys=["y", "x"]).dropna(); y, x = z.y.values, z.x.values; n = len(y); p = np.empty(n); c = np.empty(n)
    for i in range(n):
        k = np.arange(n) != i; p[i] = np.polyval(np.polyfit(x[k], y[k], 1), x[i]); c[i] = y[k].mean()
    ms = lambda i: 1 - ((p[i] - y[i]) ** 2).sum() / ((c[i] - y[i]) ** 2).sum()
    rng = np.random.default_rng(1); b = [ms(rng.integers(0, n, n)) for _ in range(B)]; return ms(np.arange(n)), *np.percentile(b, [2.5, 97.5])
E, D = seas(nino), seas(dmi); rows = []
for n, nama in SEL.items():
    hs = seas(W[f"Hs_mean_{n}"].resample("MS").mean()); k = W[f"Hs_max_{n}"]["1995":] >= 1.0; bl = k.groupby(k.index.month).sum() / 30
    r = {"sel": nama, "hari_kasar_per_tahun": k.sum() / 30, "persen_Mei_Sep": 100 * k[k.index.month.isin(range(5, 10))].sum() / k.sum(), "persen_Des_Feb": 100 * k[k.index.month.isin((12, 1, 2))].sum() / k.sum(), "bulan_puncak": bl.idxmax()}
    for s in ("DJF", "MAM", "JJA", "SON"):
        z = pd.concat([hs[s], E[s], D[s]], axis=1, keys=["y", "e", "d"]).dropna()
        r[f"{s}_ENSO|IOD"], r[f"{s}_ENSO|IOD_p"] = pcorr(z.y, z.e, z.d); r[f"{s}_IOD|ENSO"], r[f"{s}_IOD|ENSO_p"] = pcorr(z.y, z.d, z.e)
        if s in ("JJA", "SON"): r[f"{s}_m_per_SD_DMI"] = np.polyfit(z.d, z.y, 1)[0] * z.d.std()
    for lab, s, ix, m, pv in (("JJA_1Jun_ENSO", "JJA", nino, [3, 4, 5], 0), ("JJA_1Jun_IOD", "JJA", dmi, [3, 4, 5], 0), ("SON_1Aug_IOD", "SON", dmi, [5, 6, 7], 0), ("SON_1Sep_IOD", "SON", dmi, [6, 7, 8], 0), ("SON_1Sep_ENSO", "SON", nino, [6, 7, 8], 0), ("DJF_1Dec_ENSO", "DJF", nino, [9, 10, 11], 1), ("DJF_1Dec_IOD", "DJF", dmi, [9, 10, 11], 1)):
        r[f"MSSS_{lab}"], r[f"MSSS_{lab}_lo"], r[f"MSSS_{lab}_hi"] = skill(hs[s], ix, m, pv)
    rows.append(r)
T = pd.DataFrame(rows).set_index("sel").T.rename_axis("ukuran"); T.to_csv(OUT / "uji_sel_tetangga.csv"); print(T.astype(float).round(3).to_string())
