#!/usr/bin/env python3
"""
Download CMIP6 near-surface specific humidity (huss) for the 16 Bhutan GCMs
from ESGF, for deriving vapour pressure change factors.

Why huss only: in the modified delta change method vapour pressure enters only
as a ratio, e(t) / e_clim. With e = q p / (eps + (1 - eps) q) and surface
pressure almost constant at a grid cell, that ratio equals q(t) / q_clim, so
surface pressure (ps) is not needed (check with check_vp_without_ps.R).

Table choice: monthly huss (Amon) is tried first because the delta method works
on monthly values and Amon files are small. If a model/experiment has no Amon
huss, daily huss (day) is used instead (convert with prepare_huss_monthly.R).

Two download modes
  default   : whole global files over HTTP. Interrupted downloads RESUME from
              where they stopped (just run the same command again).
  --subset  : only the box around Bhutan, through OPeNDAP. Files are a few
              hundred KB instead of hundreds of MB - use this when the
              connection keeps dropping. Needs: pip install xarray netCDF4

Usage (from the repository folder)
  set CLIM_ROOT=C:\\path\\to\\project          (Windows; Linux/macOS: export CLIM_ROOT=...)
  python vapour_pressure/01_download_huss_cmip6.py --check
  python vapour_pressure/01_download_huss_cmip6.py --subset
  python vapour_pressure/01_download_huss_cmip6.py --models MIROC6 --experiments ssp245

Outputs (default folder: CLIM_ROOT/data/huss_raw, or --out)
  huss_availability.csv    what ESGF holds for each model/experiment
  huss_manifest.csv        every file used: ESGF version, checksum, source,
                           download mode and date (keep this with the data)
  download_log.txt         command, date and software versions
  host_failures.json       servers that failed (used to order mirrors)
  huss/<table>/<model>/<experiment>/<file>.nc

Re-running the same command skips finished files, resumes partial ones and
rewrites the manifest, so it can also be used to document an earlier download.

Requires: Python 3.8+, requests; for --subset also xarray and netCDF4
  pip install -r vapour_pressure/requirements.txt
"""

import argparse
import csv
import hashlib
import json
import os
import re
import sys
import time
from contextlib import contextmanager
from pathlib import Path

import requests

__version__ = "2026-11-05.2"

# --------------------------------------------------------------------------
# 1. SETTINGS
# --------------------------------------------------------------------------

# Use the SAME ensemble member (variant) you used for pr, tasmax and tasmin.
# CNRM models only publish f2 members. Edit if your downloads used others.
MODELS = {
    "ACCESS-CM2":       "r1i1p1f1",
    "BCC-CSM2-MR":      "r1i1p1f1",
    "CMCC-ESM2":        "r1i1p1f1",
    "CNRM-CM6-1":       "r1i1p1f2",
    "CNRM-ESM2-1":      "r1i1p1f2",
    "CanESM5":          "r1i1p1f1",
    "EC-Earth3-Veg-LR": "r1i1p1f1",
    "GFDL-ESM4":        "r1i1p1f1",
    "INM-CM4-8":        "r1i1p1f1",
    "INM-CM5-0":        "r1i1p1f1",
    "IPSL-CM6A-LR":     "r1i1p1f1",
    "MIROC6":           "r1i1p1f1",
    "MPI-ESM1-2-HR":    "r1i1p1f1",
    "MPI-ESM1-2-LR":    "r1i1p1f1",
    "MRI-ESM2-0":       "r1i1p1f1",
    "NorESM2-MM":       "r1i1p1f1",
}

EXPERIMENTS = ["historical", "ssp126", "ssp245", "ssp370", "ssp585"]

# Years needed (matches the downscaling periods)
YEARS = {"historical": (1980, 2014), "future": (2015, 2100)}

TABLES = ["Amon", "day"]          # tried in this order (change with --tables)

# Box for --subset. Deliberately wider than the downscaling domain
# (24.96-29.78 N, 86.84-94.44 E) so every GCM cell touching the domain is
# kept; prepare_huss_monthly.R crops to the exact domain afterwards.
SUBSET_BOX = {"lon_min": 82.0, "lon_max": 99.0, "lat_min": 20.0, "lat_max": 34.0}

# ESGF index nodes, tried in order until one answers. Federated search
# (distrib=true) returns copies held anywhere in ESGF.
INDEX_NODES = [
    "https://esgf-data.dkrz.de/esg-search/search",
    "https://esgf-node.ornl.gov/esgf-1-5-bridge",
    "https://esgf.ceda.ac.uk/esg-search/search",
    "https://esgf-node.ipsl.upmc.fr/esg-search/search",
]

SEARCH_TIMEOUT = 120              # seconds
TIMEOUT = (30, 300)               # (connect, read) seconds for downloads
SEARCH_RETRIES = 3
ROUNDS = 3                        # passes over all mirrors before giving up on a file
STALL_STRIKES = 2                 # attempts without new bytes before moving to next mirror

# Where each file came from, for the manifest: title -> (host, mode)
SOURCE = {}

# Servers that failed are tried last, in this run and later runs.
HOST_FAILS = {}
HOST_FILE = None


def host_of(url):
    return url.split("/")[2]


def by_reliability(urls):
    """Order addresses so servers with fewer past failures come first."""
    return sorted(urls, key=lambda u: HOST_FAILS.get(host_of(u), 0))


def record_failure(url):
    h = host_of(url)
    HOST_FAILS[h] = HOST_FAILS.get(h, 0) + 1
    if HOST_FILE is not None:
        try:
            HOST_FILE.write_text(json.dumps(HOST_FAILS, indent=1))
        except OSError:
            pass


@contextmanager
def quiet_c_stderr():
    """Hide messages the NetCDF C library prints directly (curl errors)."""
    try:
        fd = sys.stderr.fileno()
    except Exception:              # e.g. some IDE consoles
        yield
        return
    sys.stderr.flush()
    saved, devnull = os.dup(fd), os.open(os.devnull, os.O_WRONLY)
    os.dup2(devnull, fd)
    try:
        yield
    finally:
        sys.stderr.flush()
        os.dup2(saved, fd)
        os.close(saved)
        os.close(devnull)


# --------------------------------------------------------------------------
# 2. SEARCH
# --------------------------------------------------------------------------

def esgf_search(params):
    """Run a file-level search; return the list of documents."""
    base = {
        "project": "CMIP6",
        "type": "File",
        "latest": "true",
        "distrib": "true",
        "format": "application/solr+json",
        "limit": 10000,
    }
    base.update(params)
    last_err = None
    for node in INDEX_NODES:
        for attempt in range(SEARCH_RETRIES):
            try:
                r = requests.get(node, params=base, timeout=SEARCH_TIMEOUT)
                r.raise_for_status()
                docs = r.json()["response"]["docs"]
                if docs:
                    return docs
                break                      # node answered with nothing: try next node
            except Exception as e:         # network / JSON / HTTP errors
                last_err = e
                time.sleep(3 * (attempt + 1))
    if last_err is not None:
        print(f"    search warning: {last_err}", file=sys.stderr)
    return []


def first(x):
    return x[0] if isinstance(x, list) and x else x


def doc_version(d):
    """
    Dataset version (vYYYYMMDD) of an ESGF file record. Taken from the dataset
    or instance identifier, which every server reports the same way; the
    'version' field is not reliable (some servers report '1' for the same
    data another reports as '20230616').
    """
    for key in ("dataset_id", "instance_id", "id", "master_id"):
        m = re.search(r"\.v(\d{8})(?:\.|\||$)", str(first(d.get(key, "")) or ""))
        if m:
            return m.group(1)
    v = str(first(d.get("version", "")) or "")
    return v if re.fullmatch(r"\d{8}", v) else "0"


def file_years(title):
    """Start/end year from a CMIP6 filename like ..._185001-201412.nc"""
    m = re.search(r"_(\d{4})\d{0,4}-(\d{4})\d{0,4}\.nc$", title)
    return (int(m.group(1)), int(m.group(2))) if m else (None, None)


def select_files(docs, y0, y1):
    """
    Group replicas by filename, keep the newest version, keep files that
    overlap y0..y1, and collect every HTTP and OPeNDAP address for each file.
    """
    files = {}
    for d in docs:
        title = first(d.get("title"))
        if not title:
            continue
        version = doc_version(d)
        urls = [u.split("|")[0] for u in d.get("url", []) if u.endswith("|HTTPServer")]
        dap = [re.sub(r"\.html$", "", u.split("|")[0])
               for u in d.get("url", []) if u.endswith("|OPENDAP")]
        entry = files.get(title)
        if entry is None or version > entry["version"]:
            files[title] = {
                "title": title,
                "version": version,
                "urls": urls,
                "dap": dap,
                "size": int(first(d.get("size", 0)) or 0),
                "checksum": first(d.get("checksum")),
                "checksum_type": (first(d.get("checksum_type")) or "").lower(),
            }
        elif version == entry["version"]:
            entry["urls"].extend(u for u in urls if u not in entry["urls"])
            entry["dap"].extend(u for u in dap if u not in entry["dap"])

    keep = []
    for f in files.values():
        a, b = file_years(f["title"])
        if a is None or (a <= y1 and b >= y0):
            keep.append(f)
    return sorted(keep, key=lambda f: f["title"])


def find_huss(model, variant, experiment):
    """Return (table, files) for the first table that has data, else (None, [])."""
    y0, y1 = YEARS["historical" if experiment == "historical" else "future"]
    for table in TABLES:
        docs = esgf_search({
            "source_id": model,
            "experiment_id": experiment,
            "variable_id": "huss",
            "table_id": table,
            "variant_label": variant,
        })
        files = select_files(docs, y0, y1)
        if files:
            return table, files
    return None, []


def older_versions(f, model, variant, experiment, table):
    """
    Other ESGF versions of the same file (same name), newest first. Used only
    when no server can deliver the newest version; the manifest records which
    version was used and which was newest.
    """
    docs = esgf_search({"source_id": model, "experiment_id": experiment,
                        "variable_id": "huss", "table_id": table,
                        "variant_label": variant, "latest": "false"})
    docs = [d for d in docs if first(d.get("title")) == f["title"]]
    by_version = {}
    for d in docs:
        v = doc_version(d)
        if v != f["version"]:          # "0" = unknown version, tried last
            by_version.setdefault(v, []).append(d)
    alts = []
    for v in sorted(by_version, reverse=True):
        sel = select_files(by_version[v], 0, 9999)
        if sel:
            alts.append(sel[0])
    return alts


def list_holdings(models, experiments):
    """Print every version of every huss file and the servers holding it."""
    for model in models:
        for ex in experiments:
            for table in TABLES:
                docs = esgf_search({"source_id": model, "experiment_id": ex,
                                    "variable_id": "huss", "table_id": table,
                                    "variant_label": MODELS[model], "latest": "false"})
                print(f"\n{model} | {ex} | {table} | {MODELS[model]}: "
                      f"{len(docs)} file record(s) on ESGF")
                rows = {}
                for d in docs:
                    t = first(d.get("title")); v = doc_version(d)
                    hosts = rows.setdefault((t, v), {"http": set(), "dap": set()})
                    for u in d.get("url", []):
                        if u.endswith("|HTTPServer"):
                            hosts["http"].add(host_of(u))
                        elif u.endswith("|OPENDAP"):
                            hosts["dap"].add(host_of(u))
                for (t, v) in sorted(rows):
                    h = rows[(t, v)]
                    print(f"  v{v}  {t}")
                    print(f"      download: {', '.join(sorted(h['http'])) or '-'}")
                    print(f"      subset  : {', '.join(sorted(h['dap'])) or '-'}")


def other_variants(model, experiment):
    """Variants that do have huss, to help when the requested one is missing."""
    found = set()
    for table in TABLES:
        for d in esgf_search({"source_id": model, "experiment_id": experiment,
                              "variable_id": "huss", "table_id": table}):
            v = first(d.get("variant_label")) or first(d.get("member_id"))
            if v:
                found.add(f"{v} ({table})")
    return sorted(found)


# --------------------------------------------------------------------------
# 3. DOWNLOAD: WHOLE FILE, RESUMABLE
# --------------------------------------------------------------------------

def checksum_ok(path, f):
    if not f["checksum"] or f["checksum_type"] not in ("sha256", "md5"):
        return True
    h = hashlib.sha256() if f["checksum_type"] == "sha256" else hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest().lower() == str(f["checksum"]).lower()


def fetch_resumable(url, part, total):
    """
    Download url into part, continuing from part's current size.
    Returns True when the file is complete. Raises on network errors
    (the bytes already received are kept for the next attempt).
    """
    have = part.stat().st_size if part.exists() else 0
    if total and have >= total:
        return True
    headers = {"Range": f"bytes={have}-"} if have else {}
    with requests.get(url, stream=True, timeout=TIMEOUT, headers=headers) as r:
        if r.status_code == 416:            # nothing left to send
            return True
        r.raise_for_status()
        if have and r.status_code != 206:   # server ignored the Range: start over
            have = 0
        with open(part, "ab" if have else "wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    return not total or part.stat().st_size >= total


def download(f, dest_dir):
    dest = dest_dir / f["title"]
    # A file only gets its final name when complete (downloads go to .part
    # first), so any existing file is finished - full or --subset.
    if dest.exists():
        print(f"      exists: {f['title']}")
        small = f["size"] and dest.stat().st_size < f["size"]
        SOURCE[f["title"]] = ("", "existing (subset)" if small else "existing (full)")
        return True
    dest_dir.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(".nc.part")
    size = lambda: part.stat().st_size if part.exists() else 0

    # Mirrors hold identical files, so a partial download can be continued
    # from any of them. Keep resuming while bytes arrive; after STALL_STRIKES
    # attempts with no progress, move to the next mirror.
    refused = set()            # servers that answered 403/404: never retry them
    for rnd in range(ROUNDS):
        todo = [u for u in by_reliability(f["urls"]) if u not in refused]
        if not todo:
            break
        for url in todo:
            host, strikes = host_of(url), 0
            while strikes < STALL_STRIKES:
                before = size()
                try:
                    if fetch_resumable(url, part, f["size"]):
                        if not checksum_ok(part, f):
                            print(f"      checksum mismatch from {host}; restarting", file=sys.stderr)
                            part.unlink()
                            record_failure(url)
                            break
                        part.replace(dest)
                        print(f"      downloaded: {f['title']} (from {host})")
                        SOURCE[f["title"]] = (host, "full")
                        return True
                except Exception as e:
                    why = type(e).__name__
                    code = (e.response.status_code if isinstance(e, requests.HTTPError)
                            and e.response is not None else None)
                    if code is not None:
                        why = f"HTTP {code}"
                    if code in (401, 403, 404, 410):
                        print(f"      {host} refused this file ({why}); trying next mirror",
                              file=sys.stderr)
                        refused.add(url)
                        record_failure(url)
                        break
                    print(f"      interrupted at {size() / 1e6:.1f} MB ({why}) "
                          f"from {host}", file=sys.stderr)
                    if size() <= before:
                        strikes += 1
                        record_failure(url)
                    time.sleep(5)
            if strikes >= STALL_STRIKES:
                print(f"      {host} not responding; trying next mirror", file=sys.stderr)
        if rnd < ROUNDS - 1 and any(u not in refused for u in f["urls"]):
            time.sleep(30)

    print(f"      could not get version {f['version']} of {f['title']} from any server",
          file=sys.stderr)
    return False


# --------------------------------------------------------------------------
# 4. DOWNLOAD: BHUTAN BOX ONLY, VIA OPeNDAP (--subset)
# --------------------------------------------------------------------------

def subset_one(source, dest, box=SUBSET_BOX):
    """
    Open a NetCDF file or OPeNDAP address, keep only huss inside box (all
    times), and write it to dest. Times are left as stored (units and
    calendar kept) so the R preparation script reads them unchanged.
    """
    import numpy as np
    import xarray as xr

    with quiet_c_stderr():
        _subset(source, dest, box, np, xr)


def _subset(source, dest, box, np, xr):
    ds = xr.open_dataset(source, decode_times=False, mask_and_scale=False)
    try:
        lon_name = next(n for n in ("lon", "longitude") if n in ds.dims)
        lat_name = next(n for n in ("lat", "latitude") if n in ds.dims)
        lon = ds[lon_name].values
        lon180 = np.where(lon > 180, lon - 360, lon)
        ix = np.where((lon180 >= box["lon_min"]) & (lon180 <= box["lon_max"]))[0]
        lat = ds[lat_name].values
        iy = np.where((lat >= box["lat_min"]) & (lat <= box["lat_max"]))[0]
        if len(ix) == 0 or len(iy) == 0:
            raise ValueError("no grid cells inside the subset box")
        sub = ds[["huss"]].isel({lon_name: slice(ix.min(), ix.max() + 1),
                                 lat_name: slice(iy.min(), iy.max() + 1)})
        sub = sub.drop_vars([v for v in sub.coords if v.endswith("_bnds")], errors="ignore")
        tmp = dest.with_suffix(".nc.part")
        sub.load().to_netcdf(tmp)
        tmp.replace(dest)
    finally:
        ds.close()


def download_subset(f, dest_dir):
    dest = dest_dir / f["title"]
    if dest.exists():
        print(f"      exists: {f['title']}")
        SOURCE[f["title"]] = ("", "existing (subset)" if f["size"] and dest.stat().st_size < f["size"] else "existing")
        return True
    dest_dir.mkdir(parents=True, exist_ok=True)
    if not f["dap"]:
        print("      no OPeNDAP address for this file; falling back to full download")
        return download(f, dest_dir)
    # One try per mirror per round: a slow server costs one timeout, then the
    # next mirror is tried; failed servers move to the back of the queue.
    for rnd in range(ROUNDS):
        for url in by_reliability(f["dap"]):
            host = host_of(url)
            try:
                subset_one(url, dest)
                kb = dest.stat().st_size / 1e3
                print(f"      subset downloaded: {f['title']} ({kb:.0f} KB, from {host})")
                SOURCE[f["title"]] = (host, "subset")
                return True
            except Exception as e:
                record_failure(url)
                print(f"      {host} failed ({type(e).__name__}); trying next mirror",
                      file=sys.stderr)
        if rnd < ROUNDS - 1:
            time.sleep(30)
    print(f"      could not get a subset of version {f['version']} of {f['title']}",
          file=sys.stderr)
    return False


def write_log(out, args):
    """Record the command, date and software versions for reproducibility."""
    import platform
    lines = [f"date: {time.strftime('%Y-%m-%d %H:%M:%S')}",
             f"command: {' '.join(sys.argv)}",
             f"script version: {__version__}",
             f"python: {platform.python_version()} ({platform.system()})",
             f"requests: {requests.__version__}"]
    for mod in ("xarray", "netCDF4", "numpy"):
        try:
            lines.append(f"{mod}: {__import__(mod).__version__}")
        except ImportError:
            pass
    lines.append(f"models: {', '.join(args.models)}")
    lines.append(f"experiments: {', '.join(args.experiments)}")
    with open(out / "download_log.txt", "a") as fh:
        fh.write("\n".join(lines) + "\n\n")


# --------------------------------------------------------------------------
# 5. MAIN
# --------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    default_out = (Path(os.environ["CLIM_ROOT"]) / "data" / "huss_raw"
                   if os.environ.get("CLIM_ROOT") else Path("huss_raw"))
    ap.add_argument("--version", action="version",
                    version=f"01_download_huss_cmip6.py version {__version__}")
    ap.add_argument("--out", default=str(default_out),
                    help="output folder (default: CLIM_ROOT/data/huss_raw)")
    ap.add_argument("--check", action="store_true", help="availability report only")
    ap.add_argument("--tables", nargs="*", default=list(TABLES),
                    help="CMIP6 tables to try, in order (default: Amon day). "
                         "Use --tables day to fetch daily huss, e.g. to fill months "
                         "whose monthly files cannot be downloaded")
    ap.add_argument("--list", action="store_true",
                    help="show every ESGF version of each file and the servers "
                         "holding it, then stop (for diagnosing failures)")
    ap.add_argument("--subset", action="store_true",
                    help="download only the Bhutan box via OPeNDAP")
    ap.add_argument("--models", nargs="*", default=list(MODELS))
    ap.add_argument("--experiments", nargs="*", default=EXPERIMENTS)
    args = ap.parse_args()
    print(f"01_download_huss_cmip6.py version {__version__}")

    TABLES[:] = args.tables
    if args.list:
        list_holdings(args.models, args.experiments)
        return

    if args.subset and not args.check:
        try:
            import xarray, netCDF4  # noqa: F401
        except ImportError:
            sys.exit("--subset needs two extra packages:  pip install xarray netCDF4")

    out = Path(args.out).expanduser()
    out.mkdir(parents=True, exist_ok=True)

    global HOST_FILE
    HOST_FILE = out / "host_failures.json"
    if HOST_FILE.exists():
        try:
            HOST_FAILS.update(json.loads(HOST_FILE.read_text()))
        except (OSError, ValueError):
            pass

    report, manifest = [], []
    write_log(out, args)

    for model in args.models:
        variant = MODELS[model]
        for ex in args.experiments:
            print(f"\n{model} | {ex} | {variant}")
            table, files = find_huss(model, variant, ex)
            row = {"model": model, "experiment": ex, "variant": variant,
                   "table": table or "", "n_files": len(files),
                   "size_MB": round(sum(f["size"] for f in files) / 1e6, 1),
                   "downloaded": "", "other_variants_with_huss": ""}
            if not files:
                print("    no huss found for this variant")
                row["other_variants_with_huss"] = "; ".join(other_variants(model, ex))
            else:
                print(f"    {table}: {len(files)} file(s), {row['size_MB']} MB (global)")
                if not args.check:
                    dest = out / "huss" / table / model / ex
                    get = download_subset if args.subset else download
                    ok = []
                    for f in files:
                        f["latest_version"] = f["version"]
                        good = get(f, dest)
                        if not good:
                            for alt in older_versions(f, model, variant, ex, table):
                                print(f"      trying ESGF version {alt['version']} "
                                      f"(newest {f['version']} not retrievable)")
                                if get(alt, dest):
                                    for k in ("version", "size", "checksum", "checksum_type"):
                                        f[k] = alt[k]
                                    good = True
                                    break
                        ok.append(good)
                    row["downloaded"] = f"{sum(ok)}/{len(ok)}"
                    for f, good in zip(files, ok):
                        host, mode = SOURCE.get(f["title"], ("", ""))
                        manifest.append({
                            "model": model, "experiment": ex, "variant": variant,
                            "table": table, "file": f["title"],
                            "esgf_version": f["version"],
                            "newest_version_on_esgf": f["latest_version"],
                            "original_size_bytes": f["size"],
                            "checksum_type": f["checksum_type"],
                            "checksum": f["checksum"] or "",
                            "mode": mode, "source_host": host,
                            "status": "ok" if good else "not finished",
                            "recorded": time.strftime("%Y-%m-%d"),
                        })
            report.append(row)

    if manifest:
        with open(out / "huss_manifest.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
            w.writeheader()
            w.writerows(manifest)
        print(f"Manifest: {out / 'huss_manifest.csv'}")

    rep_file = out / "huss_availability.csv"
    with open(rep_file, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(report[0]))
        w.writeheader()
        w.writerows(report)

    missing = [f"{r['model']}/{r['experiment']}" for r in report if r["n_files"] == 0]
    unfinished = [f"{r['model']}/{r['experiment']}" for r in report
                  if r["downloaded"] and r["downloaded"].split("/")[0] != r["downloaded"].split("/")[1]]
    print(f"\nReport: {rep_file}")
    print("All model/experiment combinations found." if not missing
          else "No huss on ESGF for: " + ", ".join(missing))
    if unfinished:
        print("Not finished (run the same command again to resume): " + ", ".join(unfinished))


if __name__ == "__main__":
    main()
