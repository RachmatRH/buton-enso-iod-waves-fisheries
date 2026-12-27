"""Mengunduh ulang data publik (perlu internet). TIDAK perlu dijalankan untuk membuat gambar:
hasil unduhan 27 Des 2026 sudah ada di data/mentah. Hasil disimpan di data/unduhan_baru agar data lama aman.
Data BMKG, survei, dan dokumen desa tidak bisa diunduh dari sini."""
import json, time, urllib.parse, urllib.request
from pathlib import Path
import pandas as pd, xarray as xr
OUT = Path(__file__).resolve().parents[1] / "data" / "unduhan_baru"; OUT.mkdir(parents=True, exist_ok=True)

# 1. Gelombang ERA5 (Open-Meteo marine archive), per jam -> rata-rata dan maksimum harian
def wave(la, lo):
    out = []
    for a, b in [(1994, 2001), (2002, 2009), (2010, 2017), (2018, 2024)]:
        q = urllib.parse.urlencode(dict(latitude=la, longitude=lo, start_date=f"{a}-01-01", end_date=f"{b}-12-31",
                                        hourly="wave_height", models="era5_ocean", timezone="Asia/Makassar"), safe=",")
        r = json.loads(urllib.request.urlopen("https://marine-api.open-meteo.com/v1/marine?" + q, timeout=120).read())
        h = pd.Series(r["hourly"]["wave_height"], index=pd.to_datetime(r["hourly"]["time"]), dtype=float)
        out.append(h.resample("D").agg(["mean", "max"])); time.sleep(1)
    return pd.concat(out)
W = pd.concat([wave(*p).rename(columns=lambda c: f"Hs_{c}_{n}") for n, p in {"east": (-5.5, 123.5), "south": (-6.0, 123.0)}.items()], axis=1)
W.rename_axis("date").to_csv(OUT / "gelombang_harian_ERA5_m.csv")

# 2. Angin 10 m NCEP-DOE Reanalysis 2 (rata-rata bulanan)
w = {}
for v in ("uwnd", "vwnd"):
    f = OUT / f"{v}.nc"
    urllib.request.urlretrieve(f"https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis2.derived/gaussian_grid/{v}.10m.mon.mean.nc", f)
    w[v] = xr.open_dataset(f)[v].squeeze().sel(lat=-5.5, lon=123.5, method="nearest").to_series()
pd.DataFrame(w).to_csv(OUT / "angin10m_NCEP_DOE_R2.csv")

# 3. SST NOAA OISST v2.1 (berkas besar)
f = OUT / "oisst.nc"
urllib.request.urlretrieve("https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres/sst.mon.mean.nc", f)
s = xr.open_dataset(f).sst.sel(lat=slice(-6.25, -5.0), lon=slice(123.0, 124.0), time=slice("1994", "2024")).load()
s.mean(("lat", "lon")).to_series().rename_axis("date").rename("sst_C").to_csv(OUT / "sst_OISST_C.csv")
