# Owner-authorised (29 Nov 2026, accelerated-revision brief s.4) acquisition of the CURRENT BCC-CSM2-MR historical r1i1p1f1 Amon pr/tasmax/tasmin
# (v20181126, current and non-retracted at the publishing node; D-009 assessment B2) as OPeNDAP spatial-temporal subsets ONLY:
#   1980-01..2014-12, the 6 x 4 native cells used by the WP01-A4 monthly inputs (lon 87.75-93.375, lat 25.234-28.598) = all bilinear neighbours.
# Hard cap 5 MB in total (checked after every file). No full global files. Bounded retries over the published replicas.
# Records: per-file source URL, index ranges, dataset/file metadata, tracking_id, SHA-256 of the written subset, bytes.
# Usage: python -I 01_bcc_amon_acquisition.py <out_data_dir> <results_dir>
import json, sys, os, time, hashlib, urllib.request, urllib.parse, csv
import numpy as np, netCDF4
DATA, RES = sys.argv[1:3]; os.makedirs(DATA, exist_ok=True); os.makedirs(RES, exist_ok=True)
BRIDGE = "https://esgf-node.ornl.gov/esgf-1-5-bridge"; UA = {"User-Agent": "cmip6-limited-acquisition"}
CAP = 5 * 1024 * 1024; BOX = (87.70, 93.45, 25.20, 28.65)  # lon/lat bounds enclosing the 24 WP01-A4 native cell centres
LOG = open(os.path.join(RES, "acquisition_log.txt"), "a", encoding="utf-8")
def log(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(map(str, a)); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
def search(params):
    p = dict(project="CMIP6", format="application/solr+json", limit=200); p.update(params)
    err = None
    for a in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(BRIDGE + "?" + urllib.parse.urlencode(p), headers=UA), timeout=120) as r: return json.loads(r.read())["response"]["docs"]
        except Exception as e: err = e; time.sleep(5 * (a + 1))
    raise err
def sha256(p):
    h = hashlib.sha256(); h.update(open(p, "rb").read()); return h.hexdigest()
total = 0; rows = []
for var in ["pr", "tasmax", "tasmin"]:
    files = search(dict(type="File", source_id="BCC-CSM2-MR", experiment_id="historical", variant_label="r1i1p1f1", table_id="Amon", variable_id=var, latest="true"))
    files = [f for f in files if not f.get("retracted", False) and ".v20181126" in f.get("dataset_id", "")]
    json.dump(files, open(os.path.join(RES, f"file_records_{var}.json"), "w"), indent=1)
    urls = []
    for f in files:
        for u in f.get("url", []):
            if u.endswith("|OPENDAP"): urls.append((u.split("|")[0].replace(".html", ""), f))
    log(var, len(files), "file records;", len(urls), "OPeNDAP endpoints")
    done = False
    for u, frec in urls:
        if done: break
        for attempt in range(2):
            try:
                ds = netCDF4.Dataset(u)
                lat = ds["lat"][:]; lon = ds["lon"][:]
                ix = np.where((lon >= BOX[0]) & (lon <= BOX[1]))[0]; iy = np.where((lat >= BOX[2]) & (lat <= BOX[3]))[0]
                t = ds["time"]; dates = netCDF4.num2date(t[:], t.units, getattr(t, "calendar", "standard"))
                it = np.where([(1980 <= d.year <= 2014) for d in dates])[0]
                if len(ix) != 6 or len(iy) != 4 or len(it) != 420: raise ValueError(f"unexpected subset sizes lon {len(ix)} lat {len(iy)} time {len(it)}")
                x0, x1, y0, y1, t0, t1 = ix.min(), ix.max() + 1, iy.min(), iy.max() + 1, it.min(), it.max() + 1
                data = ds[var][t0:t1, y0:y1, x0:x1]
                dest = os.path.join(DATA, f"{var}_Amon_BCC-CSM2-MR_historical_r1i1p1f1_gn_v20181126_198001-201412_bhutan24.nc")
                out = netCDF4.Dataset(dest + ".part", "w", format="NETCDF4")
                for k in ds.ncattrs(): out.setncattr(k, ds.getncattr(k))
                out.setncattr("subset_source_opendap", u); out.setncattr("subset_index", f"time[{t0}:{t1}] lat[{y0}:{y1}] lon[{x0}:{x1}]")
                out.setncattr("subset_dataset_id", frec.get("dataset_id", "")); out.setncattr("subset_file_checksum_published", ";".join(frec.get("checksum", [])))
                out.createDimension("time", None); out.createDimension("lat", y1 - y0); out.createDimension("lon", x1 - x0); out.createDimension("bnds", 2)
                tv = out.createVariable("time", "f8", ("time",)); tv[:] = t[t0:t1]; [tv.setncattr(k, t.getncattr(k)) for k in t.ncattrs() if k != "_FillValue"]
                if "time_bnds" in ds.variables:
                    tb = out.createVariable("time_bnds", "f8", ("time", "bnds")); tb[:] = ds["time_bnds"][t0:t1, :]
                a = out.createVariable("lat", "f8", ("lat",)); a[:] = lat[y0:y1]; [a.setncattr(k, ds["lat"].getncattr(k)) for k in ds["lat"].ncattrs() if k != "_FillValue"]
                o = out.createVariable("lon", "f8", ("lon",)); o[:] = lon[x0:x1]; [o.setncattr(k, ds["lon"].getncattr(k)) for k in ds["lon"].ncattrs() if k != "_FillValue"]
                v = out.createVariable(var, ds[var].dtype, ("time", "lat", "lon"), fill_value=getattr(ds[var], "_FillValue", None), zlib=True)
                v[:] = data; [v.setncattr(k, ds[var].getncattr(k)) for k in ds[var].ncattrs() if k != "_FillValue"]
                out.close(); ds.close(); os.replace(dest + ".part", dest)
                b = os.path.getsize(dest); total += b
                rows.append(dict(variable=var, file=os.path.basename(dest), bytes=b, sha256=sha256(dest), source=u, dataset_id=frec.get("dataset_id", ""),
                                 tracking_id=";".join(frec.get("tracking_id", [])), published_file_checksum=";".join(frec.get("checksum", [])), data_node=frec.get("data_node", ""),
                                 index=f"time[{t0}:{t1}] lat[{y0}:{y1}] lon[{x0}:{x1}]"))
                log("  OK", var, b, "bytes from", u[:120]); done = True; break
            except Exception as e:
                log("  failed", u[:120], type(e).__name__, str(e)[:160]); time.sleep(3)
        if total > CAP: log("CAP EXCEEDED - stopping"); break
    if not done: log("NO SUBSET OBTAINED for", var)
    if total > CAP: break
with open(os.path.join(RES, "A1_acquisition_record.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["variable", "file", "bytes", "sha256", "source", "dataset_id", "tracking_id", "published_file_checksum", "data_node", "index"]); w.writeheader(); [w.writerow(r) for r in rows]
log("TOTAL bytes written", total, "(cap", CAP, ")")
