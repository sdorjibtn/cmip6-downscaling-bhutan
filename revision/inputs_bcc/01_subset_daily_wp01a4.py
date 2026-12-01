"""
WP01-A4 Part C - temporal and spatial subsetting of the ESGF BCC-CSM2-MR historical r1i1p1f1 files.

* Spatial: the exact 4 x 6 native cells of the existing local BCC-CSM2-MR inputs (data/gcm),
  located by EXACT floating-point equality of lat/lon centres (no tolerance, no interpolation,
  no reprojection). Latitude order (S->N) and longitude convention (0..360) are unchanged.
* Temporal: 1980-01-01 .. 2014-12-31 in the native 365_day calendar, concatenating the
  19750101-19991231 and 20000101-20141231 segments.
* Values: float32 copied bit-for-bit; physical units (kg m-2 s-1, K) unchanged; _FillValue 1e20 kept.
* Time encoding (documented change of encoding, not of instants): the ESGF segments use
  'days since 1975-01-01' / 'days since 2000-01-01' with midday values (x.5). The subset is
  written as integer 'days since 1850-01-01T12:00:00' (calendar 365_day), the convention of the
  existing local inputs, because the original parse_nc_time() in scripts/final_6/02 cannot parse
  fractional day values. time_bnds are converted to the same units (x - 0.5, x + 0.5).
* Layout: standard CMIP (time, lat, lon). No member_id dimension; the member is carried in the
  variant_label attribute and the filename.
Never overwrites: aborts if an output already exists.
Usage: python -I 02_subset_daily.py
"""
import sys, os, glob, datetime, hashlib, platform
import numpy as np
import netCDF4 as nc
import cftime

SRC = '<DATA_ROOT>/data/gcm_additional'
REF = '<DATA_ROOT>/data/gcm/{v}_day_BCC-CSM2-MR_ssp245_2015-2100.nc'
OUT = os.path.join(SRC, 'subset')
os.makedirs(OUT, exist_ok=True)
T0, T1_EXCL = cftime.DatetimeNoLeap(1980, 1, 1), cftime.DatetimeNoLeap(2015, 1, 1)  # [T0, T1_EXCL): whole days 1980-01-01..2014-12-31
OUT_UNITS, CAL = 'days since 1850-01-01T12:00:00', '365_day'
SCRIPT = '05_Code/Revision/WP01A4_BCC_Input_Preparation/02_subset_daily.py'

for var in ('pr', 'tasmax', 'tasmin'):
    out = os.path.join(OUT, f'{var}_day_BCC-CSM2-MR_historical_r1i1p1f1_gn_1980-2014.nc')
    if os.path.exists(out):
        sys.exit('refusing to overwrite ' + out)
    segs = sorted(glob.glob(f'{SRC}/{var}_day_BCC-CSM2-MR_historical_r1i1p1f1_gn_*.nc'))
    assert len(segs) == 2, segs
    r = nc.Dataset(REF.format(v=var))
    rlat, rlon = np.asarray(r['lat'][:], 'f8'), np.asarray(r['lon'][:], 'f8'); r.close()

    data, tvals, srcmeta = [], [], []
    for s in segs:
        d = nc.Dataset(s)
        assert (d.source_id, d.experiment_id, d.variant_label, d.variable_id, d.table_id, d.grid_label) == \
               ('BCC-CSM2-MR', 'historical', 'r1i1p1f1', var, 'day', 'gn')
        assert d['time'].calendar == CAL
        lat, lon = np.asarray(d['lat'][:], 'f8'), np.asarray(d['lon'][:], 'f8')
        ji = np.array([np.flatnonzero(lat == v)[0] for v in rlat]); ii = np.array([np.flatnonzero(lon == v)[0] for v in rlon])
        assert np.all(np.diff(ji) == 1) and np.all(np.diff(ii) == 1)
        dates = cftime.num2date(d['time'][:], d['time'].units, CAL)
        k = np.flatnonzero([(T0 <= x < T1_EXCL) for x in dates])
        V = d[var]; V.set_auto_maskandscale(False)
        data.append(V[k[0]:k[-1] + 1, ji[0]:ji[-1] + 1, ii[0]:ii[-1] + 1])
        tvals.append(nc.date2num(dates[k], OUT_UNITS, CAL))
        srcmeta.append(dict(file=os.path.basename(s), tracking_id=d.tracking_id, creation_date=d.creation_date,
                            idx=f'time[{k[0]}:{k[-1] + 1}] lat[{ji[0]}:{ji[-1] + 1}] lon[{ii[0]}:{ii[-1] + 1}]'))
        if s == segs[0]:
            gatt = {a: d.getncattr(a) for a in d.ncattrs()}
            vatt = {a: V.getncattr(a) for a in V.ncattrs() if a not in ('_FillValue',)}
            fill = V.getncattr('_FillValue'); vdtype = V.dtype
            latatt = {a: d['lat'].getncattr(a) for a in d['lat'].ncattrs()}
            lonatt = {a: d['lon'].getncattr(a) for a in d['lon'].ncattrs()}
            latb = np.asarray(d['lat_bnds'][ji[0]:ji[-1] + 1]); lonb = np.asarray(d['lon_bnds'][ii[0]:ii[-1] + 1])
            olat, olon = lat[ji], lon[ii]
        d.close()
    arr = np.concatenate(data, axis=0)
    t = np.concatenate(tvals)
    assert len(t) == 12775 and np.all(np.diff(t) == 1) and np.allclose(t, np.round(t))
    t = np.round(t).astype('i8')

    o = nc.Dataset(out, 'w', format='NETCDF4')
    o.createDimension('time', None); o.createDimension('lat', len(olat)); o.createDimension('lon', len(olon)); o.createDimension('bnds', 2)
    vt = o.createVariable('time', 'i8', ('time',))
    vt.setncatts(dict(units=OUT_UNITS, calendar=CAL, axis='T', standard_name='time', long_name='time', bounds='time_bnds')); vt[:] = t
    vtb = o.createVariable('time_bnds', 'f8', ('time', 'bnds')); vtb[:] = np.column_stack([t - 0.5, t + 0.5])
    vla = o.createVariable('lat', 'f8', ('lat',)); vla.setncatts(latatt); vla[:] = olat
    vlo = o.createVariable('lon', 'f8', ('lon',)); vlo.setncatts(lonatt); vlo[:] = olon
    o.createVariable('lat_bnds', 'f8', ('lat', 'bnds'))[:] = latb
    o.createVariable('lon_bnds', 'f8', ('lon', 'bnds'))[:] = lonb
    vv = o.createVariable(var, vdtype, ('time', 'lat', 'lon'), fill_value=fill, zlib=True, complevel=4, shuffle=True)
    vv.set_auto_maskandscale(False)
    vv.setncatts(vatt); vv[:] = arr
    src_hist = str(gatt.get('history', '')).replace('\n', ' ')
    # source CMOR attributes kept; tracking_id/history are file-specific and are replaced
    o.setncatts({k: v for k, v in gatt.items() if k not in ('history', 'tracking_id')})
    o.setncattr('history',
                f"{datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}: WP01-A4 subset ({SCRIPT}); "
                f"exact-index spatial subset to the native BCC-CSM2-MR cells of the existing local inputs; "
                f"time 1980-01-01..2014-12-31 (365_day) re-encoded to integer '{OUT_UNITS}'; data values unchanged. "
                f"Source history (first segment): {src_hist}")
    o.setncattr('wp01a4_source_files', '; '.join(m['file'] for m in srcmeta))
    o.setncattr('wp01a4_source_tracking_ids', '; '.join(m['tracking_id'] for m in srcmeta))
    o.setncattr('wp01a4_source_creation_dates', '; '.join(m['creation_date'] for m in srcmeta))
    import json
    hrec = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '06_Results',
                        'WP01A4_BCC_Input_Preparation', 'handle_records', srcmeta[0]['file'] + '.dataset_handle.json'))
    hv = {x['type']: x['data']['value'] for x in json.load(open(hrec))['values']}
    o.setncattr('wp01a4_source_dataset', f"{hv['DRS_ID']}.v{hv['VERSION_NUMBER']} (version from PID handle record)")
    o.setncattr('wp01a4_source_indices_0based', '; '.join(m['idx'] for m in srcmeta))
    o.setncattr('wp01a4_software', f'python {platform.python_version()}; netCDF4 {nc.__version__}; '
                                    f'libnetcdf {nc.__netcdf4libversion__}; cftime {cftime.__version__}; numpy {np.__version__}')
    o.close()
    print('written', out, arr.shape, t[0], t[-1])
