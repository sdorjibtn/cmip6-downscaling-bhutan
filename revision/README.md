# Revision code (dataset version 2)

This folder contains the code that produced version 2 of the Bhutan 250 m CMIP6 dataset. Version 2 was prepared in response to peer review. The version 1 scripts in the repository root are unchanged, except that a personal path in a comment of `delta_downscaling.R` (line 120) was replaced by `C:/path/to/...`. Version 2 reuses their methods: the modified delta change of `delta_downscaling.R`, the daily-to-monthly conventions, and the BIO1–BIO19 definitions.

Comments in the code refer to internal decision and work-package identifiers such as D-015 or WP08. The table below gives the meaning of the ones that affect results.

| Identifier | Meaning |
|---|---|
| Frozen member manifest | `config/member_selection_manifest.csv`: one CMIP6 ensemble member per GCM, variable and experiment, 240 rows (SHA-256 `bc11d818…`). The code refuses to run if its checksum differs. |
| D-013 | GCM reference climatology 1986–2014 from the historical run of the same model and variable; observed normals 1986–2015 (CSIRO 3DS). |
| D-015 | Temperature consistency: where tasmax − tasmin < 0.2 °C, both are reset symmetrically about their midpoint to a separation of 0.2 °C. This is applied once, to the floating-point monthly pairs. |
| D-016 | Climatology windows: historical 1980–2014; future 2021–2040, 2041–2060, 2061–2080 and 2081–2100. |
| D-019 | Precipitation change factor max(P, 0.1) / max(P_ref, 0.1) at native GCM resolution. |
| D-003 | Vapour pressure: the downscaled product of `vapour_pressure/` is reused and encoded. |
| WP08 / D-020 | 16-bit encoding (see below). |
| C-1 | BCC-CSM2-MR historical input from the current CMIP6 Amon r1i1p1f1 files (v20181126). |

## Layout

| Folder | Contents |
|---|---|
| `R/prod_lib.R`, `R/run_production.R` | Production library and command-line runner: input staging, reference climatologies, downscaling, D-015, encoding, climatologies, BIO1–BIO19, per-file QC |
| `R/parse_nc_time.R` | Calendar-aware NetCDF time parser, taken verbatim from the original daily-to-monthly converter |
| `R/bioclims_production.R` | The BIO1–BIO19 script used in production. Only its `extract_quarter()` and `make_bioclim()` definitions are loaded; the rest of the script is not run. These two functions differ from `bioclim.R` in the repository root only in `return(NA)` vs `NA_real_` and an explicit `return(bio)`. |
| `python/encode_int16_batch.py` | Python/GDAL INT16 encoder with read-back verification |
| `config/` | Configuration template, frozen member manifest, and SHA-256 baselines of the reused version 1 floating-point files |
| `inputs_bcc/` | BCC-CSM2-MR historical inputs (condition C-1) |
| `vapour_pressure/` | Specific-humidity download, monthly preparation and vapour-pressure downscaling (the scripts that produced vp for all 16 GCMs) |
| `hindcast/` | Split-sample hindcast (calibration 1986–2005, evaluation 2006–2014) |

## Requirements

Production used:
- R 4.4.2 with terra 1.8.93, data.table 1.18.6.1, jsonlite 2.0.0, digest 0.6.39 and ncdf4 1.24, on GDAL 3.10.1;
- Python 3.12.8 with numpy 1.26.4 and GDAL 3.10.1 (osgeo), for the encoder.

Production ran under the Python bundled with QGIS 3.34. Any Python with the `osgeo` bindings can be used. The download and input-preparation scripts additionally use `requests`, `netCDF4` and `cftime`.

## Configuration

1. Copy `config/production_config.template.json` and replace the placeholders:

   | Placeholder | Meaning |
   |---|---|
   | `<REPO>` | Path to this repository |
   | `<DATA_ROOT>` | Directory with the observations, CMIP6 inputs and version 1 outputs, in the version 1 layout: `data/observation/nc_files`, `data/gcm`, `data/gcm_monthly`, `data/gcm_additional`, `outputs/...` |
   | `<INPUT_ROOT>` | Where the BCC-CSM2-MR Amon inputs are written (step 1) |
   | `<OUTPUT_ROOT>` | An empty output directory |
   | `<PYTHON_WITH_GDAL>` | Python executable with the GDAL bindings |

   `<DATA_ROOT>` is also used as a placeholder inside the scripts in `inputs_bcc/`, `vapour_pressure/`, `hindcast/hindcast_lib.R` and `R/bioclims_production.R`. `<HUSS_ROOT>` is the specific-humidity working directory of `vapour_pressure/`.
2. `config/member_selection_manifest.csv` records the input file paths of the original run, under `E:/Climate_downscaling/Downscaling`. If your files are elsewhere, edit these paths and update `frozen_manifest_sha256` in the configuration accordingly. The manifest defines which ensemble member is used for every GCM, variable and experiment. Do not change those columns.

## Run order

The inputs are the CMIP6 daily `pr`, `tasmax` and `tasmin` files listed in the manifest (`input_path_daily`, with dataset version and source), and the version 1 monthly inputs and floating-point outputs.

1. **BCC-CSM2-MR historical inputs:**
   - `inputs_bcc/01_subset_daily_wp01a4.py` and `02_daily_to_monthly_wp01a4.R` build the grid and time template;
   - `03_bcc_amon_acquisition.py` downloads the Amon subsets;
   - `04_prepare_bcc_amon_inputs.R` writes the monthly inputs.
2. **Vapour pressure:**
   - `vapour_pressure/01_download_huss_cmip6.py`;
   - `02_prepare_huss_monthly.R`;
   - `delta_downscaling_vp_full.R`.

   The output is the floating-point vp product read by the `vp` stage.
3. **Production**, by stage. Each stage can be restarted, and completed outputs are skipped after their SHA-256 is checked:

   ```
   Rscript R/run_production.R --config=<config.json> --stage=plan
   Rscript R/run_production.R --config=<config.json> --stage=stage_inputs
   ...  reference, pr, temperature, encode, vp, climatology, bioclim, qc
   ```

   - `--models=A,B`, `--experiments=...` and `--years=...` restrict a run.
   - `--worker=<name>` allows parallel processes on disjoint models.
   - `--stage=all` runs all stages in order.
4. **Hindcast** (optional):

   ```
   Rscript hindcast/run_hindcast.R --config=<config.json> --out=<dir> --models=all --approved-full
   Rscript hindcast/merge_hindcast.R <hindcast_root> <out_dir> primary
   ```

   The observed monthly series (CSIRO 3DS) are set in `hindcast/hindcast_lib.R` (`obs_files`).

## Processing summary

- **Re-downscaled GCMs.** Five GCMs whose ensemble member changed were downscaled again from the selected member (for BCC-CSM2-MR historical, from the current Amon files, C-1): BCC-CSM2-MR, CNRM-CM6-1, CNRM-ESM2-1, INM-CM5-0 and IPSL-CM6A-LR. For the other 11 GCMs, the version 1 floating-point files were reused after SHA-256 verification against `config/reuse_baselines/`.
- **Temperature constraint.** D-015 was applied to the tasmax and tasmin of all 16 GCMs.
- **Encoding.** Distributed monthly files are INT16 GeoTIFFs: stored value = round(x × multiplier), rounding half away from zero; NoData −32768. Scale and offset are stored in the GDAL metadata.

  | Variable | Scale | Unit |
  |---|---|---|
  | pr | 1 | mm/month |
  | tasmax, tasmin | 0.1 | °C |
  | vp | 0.1 | hPa |

  Decoded value = stored × scale. Software that applies the GDAL scale automatically returns decoded values. Do not apply the scale twice.
- **Climatologies and bioclimatic variables.** These are computed from the floating-point monthly files, not from the INT16 files.

## Changes made for this release

The code is as used in production, with these exceptions:

1. **Machine-specific paths** were replaced by placeholders, `<DATA_ROOT>`, `<HUSS_ROOT>` and the configuration values.
2. **Two file locations were adapted to the repository layout** in `R/prod_lib.R`, `parse_nc_time.R` and the encoder. They are now located through the configuration key `code_dir`; previously a workspace path was used.
3. **`hindcast/run_hindcast.R`** now sources `../R/prod_lib.R`.
4. **Unused configuration keys** that pointed to project-management files were removed.

No computation was changed. The regression tests used during production depend on the local data layout and are not included.
