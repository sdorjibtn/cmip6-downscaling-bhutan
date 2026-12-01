# D-012 production v0.2 - persistent-process INT16 encoder for the final monthly files (WP08, approved 29 Nov 2026).
# One Python/GDAL process encodes a whole batch (jobs CSV: var,src,dst), removing the per-file interpreter start-up cost.
#
# Encoding (WP08):  pr      INT16  stored = R(x * 1)    scale 1    offset 0  unit "mm/month"
#                   tasmax  INT16  stored = R(x * 10)   scale 0.1  offset 0  unit "degC"
#                   tasmin  INT16  stored = R(x * 10)   scale 0.1  offset 0  unit "degC"
#                   vp      INT16  stored = R(x * 10)   scale 0.1  offset 0  unit "hPa"
#   NoData -32768 (never a valid stored value); decoded = stored * scale + offset.
#   R = round half away from zero of the exact float64 product (float32 source value promoted to float64). This is the rounding of the
#   existing reduce_file_size.R (terra round), so pr/tasmax/tasmin stored integers are identical to the v1 deposit (tests T12/T13).
#   Exact half-way cases DO occur (e.g. 19.25 x 10 = 192.5 exactly; float32 values ending in .25/.75, or .5 for pr). One rule is used for all
#   four variables (WP08/T24b resolution, 29 Nov 2026): half away from zero. For vp this replaces the half-to-even rule of the D-003 candidate
#   encoder; it changes stored integers only at exact ties, where both rules have the same decoded error (exactly half a step = 0.05 hPa).
#   The number of exact ties per file is reported (n_exact_ties).
# Hard failures (status FAIL, no output left): destination exists, non-finite value inside the source mask, finite-cell mask differing between bands,
#   negative pr/vp, overflow (stored outside [-32767, 32767]), read-back mismatch (stored integers, metadata, mask, decoded error > half step + 1e-6).
# Writes <dst>.part then renames. Never overwrites an existing <dst>.
# Run: python-qgis-ltr.bat encode_int16_batch.py <jobs.csv>      -> one JSON line per job on stdout
import sys, os, json, csv
import numpy as np
from osgeo import gdal
gdal.UseExceptions()

SPEC = {
    "pr":     dict(mult=1.0,  scale=1.0, unit="mm/month", long_name="monthly total precipitation", opts=["COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES", "BIGTIFF=IF_SAFER"], nonneg=True),
    "tasmax": dict(mult=10.0, scale=0.1, unit="degC", long_name="monthly mean of daily maximum near-surface air temperature", opts=["COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES", "BIGTIFF=IF_SAFER"], nonneg=False),
    "tasmin": dict(mult=10.0, scale=0.1, unit="degC", long_name="monthly mean of daily minimum near-surface air temperature", opts=["COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES", "BIGTIFF=IF_SAFER"], nonneg=False),
    "vp":     dict(mult=10.0, scale=0.1, unit="hPa", long_name="monthly mean actual vapour pressure", opts=["COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=6"], nonneg=True),
}
NODATA = -32768

def round_half_away(y):
    r = np.round(y)                                   # half to even
    t = np.abs(y - np.trunc(y)) == 0.5                # exact ties only
    r[t] = np.trunc(y[t]) + np.sign(y[t])
    return r

class Fail(Exception):
    pass

def encode(var, src_path, dst_path):
    sp = SPEC[var]
    if os.path.exists(dst_path):
        raise Fail("destination exists (refusing to overwrite)")
    src = gdal.Open(src_path)
    ny, nx, nb = src.RasterYSize, src.RasterXSize, src.RasterCount
    X = np.stack([src.GetRasterBand(b + 1).ReadAsArray().astype("float64") for b in range(nb)])
    nd = src.GetRasterBand(1).GetNoDataValue()
    if nd is not None and not np.isnan(nd):
        X[X == nd] = np.nan
    fin = np.isfinite(X)
    if not np.all(fin == fin[0]):
        raise Fail("finite-cell mask differs between bands")
    if np.any(np.isinf(X)):
        raise Fail("infinite source value")
    if sp["nonneg"] and np.any(X[fin] < 0):
        raise Fail("negative source value")
    y = np.where(fin, X * sp["mult"], 0.0)
    enc = round_half_away(y)
    yt = y[fin]; n_ties = int(np.sum(np.abs(yt - np.trunc(yt)) == 0.5))
    if np.any(enc[fin] > 32767) or np.any(enc[fin] < -32767):
        raise Fail("INT16 overflow or NoData collision")
    stored = np.where(fin, enc, NODATA).astype("int16")
    part = dst_path + ".part"
    if os.path.exists(part):
        os.remove(part)
    os.makedirs(os.path.dirname(dst_path), exist_ok=True)
    ds = gdal.GetDriverByName("GTiff").Create(part, nx, ny, nb, gdal.GDT_Int16, options=sp["opts"])
    ds.SetGeoTransform(src.GetGeoTransform()); ds.SetProjection(src.GetProjection())
    ds.SetMetadata({"variable": var, "long_name": sp["long_name"], "units": sp["unit"], "scale_factor": repr(sp["scale"]), "add_offset": "0",
                    "_FillValue": str(NODATA),
                    "encoding": "stored = round_half_away_from_zero(value / scale_factor) (exact ties away from zero); decoded = stored * scale_factor + add_offset",
                    "decoding_note": "terra, QGIS and gdal_translate -unscale apply scale_factor automatically (do not rescale again); rasterio read() and GDAL ReadAsArray() return stored integers: multiply once by the band scale (src.scales / GetScale())",
                    "source_float_sha256_note": "provenance in the production ledger", "production": "Bhutan 250 m CMIP6 revision, D-012 consolidated production v0.2"})
    for b in range(nb):
        band = ds.GetRasterBand(b + 1)
        band.WriteArray(stored[b]); band.SetNoDataValue(NODATA); band.SetScale(sp["scale"]); band.SetOffset(0.0); band.SetUnitType(sp["unit"])
        band.SetDescription(src.GetRasterBand(b + 1).GetDescription())
        band.SetMetadata({"units": sp["unit"], "scale_factor": repr(sp["scale"]), "add_offset": "0", "_FillValue": str(NODATA)})
    ds.FlushCache(); ds = None
    r = gdal.Open(part)
    try:
        raw = np.stack([r.GetRasterBand(b + 1).ReadAsArray() for b in range(nb)])
        for b in range(nb):
            bb = r.GetRasterBand(b + 1)
            # GDAL stores band scale/offset only when they differ from the defaults (1, 0); explicit values are also kept as metadata items
            sc = bb.GetScale(); of = bb.GetOffset(); sc = 1.0 if sc is None else sc; of = 0.0 if of is None else of
            md = bb.GetMetadata(); dmd = r.GetMetadata()
            if md.get("scale_factor") != repr(sp["scale"]) or md.get("add_offset") != "0" or md.get("units") != sp["unit"] or dmd.get("scale_factor") != repr(sp["scale"]):
                raise Fail("explicit scale/offset/unit metadata items missing (band %d)" % (b + 1))
            if sc != sp["scale"] or of != 0.0 or bb.GetNoDataValue() != NODATA or bb.GetUnitType() != sp["unit"] or bb.DataType != gdal.GDT_Int16:
                raise Fail("band metadata read-back failed (band %d)" % (b + 1))
            if bb.GetDescription() != src.GetRasterBand(b + 1).GetDescription():
                raise Fail("band description lost (band %d)" % (b + 1))
        if not np.array_equal(raw != NODATA, fin):
            raise Fail("mask changed on read-back")
        if not np.array_equal(raw[fin], stored[fin]):
            raise Fail("stored integers changed on read-back")
        dec = raw.astype("float64") * sp["scale"]
        err = float(np.max(np.abs(dec[fin] - X[fin]))) if fin.any() else 0.0
        if err > 0.5 * sp["scale"] + 1e-6:
            raise Fail("decoded error %.6g exceeds half a step" % err)
        out = {"bands": nb, "finite_cells_per_band": int(fin[0].sum()), "max_decoded_error": err,
               "stored_min": int(raw[fin].min()) if fin.any() else None, "stored_max": int(raw[fin].max()) if fin.any() else None, "n_exact_ties": n_ties}
    except Exception:
        r = None
        if os.path.exists(part):
            os.remove(part)
        raise
    r = None
    os.replace(part, dst_path)
    return out

def main(jobs_csv):
    with open(jobs_csv, newline="", encoding="utf-8") as fh:
        jobs = list(csv.DictReader(fh))
    nfail = 0
    for j in jobs:
        rec = {"var": j["var"], "src": j["src"], "dst": j["dst"]}
        try:
            rec.update(encode(j["var"], j["src"], j["dst"])); rec["status"] = "PASS"
        except Exception as e:
            rec["status"] = "FAIL"; rec["reason"] = str(e); nfail += 1
            p = j["dst"] + ".part"
            if os.path.exists(p):
                os.remove(p)
        print(json.dumps(rec)); sys.stdout.flush()
    sys.exit(0 if nfail == 0 else 2)

if __name__ == "__main__":
    main(sys.argv[1])
