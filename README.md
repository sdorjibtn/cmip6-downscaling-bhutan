# Bhutan CMIP6 climate downscaling

This repository contains the scripts used to generate a high-resolution (250 m) monthly climate dataset for Bhutan from 16 CMIP6 general circulation models (GCMs).

- **Version 1:** the scripts in the repository root, unchanged except for one example path in a comment of `delta_downscaling.R`.
- **Version 2:** the revised dataset, in [`revision/`](revision/README.md).

## Overview

The dataset provides monthly climate variables for the historical period (1980–2014) and the future (2015–2100). The future covers four CMIP6 shared socio-economic pathways: SSP1-2.6, SSP2-4.5, SSP3-7.0 and SSP5-8.5.

Downscaling uses a modified delta (change-factor) approach:
1. Monthly anomalies are calculated at native GCM resolution, relative to the GCM's own 1986–2014 climatology. Precipitation anomalies are multiplicative (ratio); temperature anomalies are additive.
2. The anomalies are interpolated bilinearly to the 250 m grid (EPSG:5266).
3. They are applied to observation-based monthly normals for 1986–2015. This reconstructs spatially detailed monthly fields that keep the temporal variability of the GCM simulations.

## Variables

- **Primary:** precipitation (pr), maximum temperature (tasmax), minimum temperature (tasmin) and vapour pressure (vp), for all 16 GCMs.
- **Derived:** monthly climatologies, and bioclimatic variables BIO1–BIO19 for 1980–2014, 2021–2040, 2041–2060, 2061–2080 and 2081–2100.

Vapour pressure is downscaled from CMIP6 monthly near-surface specific humidity (huss). The change factor q / q_ref is applied to observed vapour-pressure normals.

## What changed in version 2

- One documented CMIP6 ensemble member per GCM, listed in `revision/config/member_selection_manifest.csv`. Five GCMs were downscaled again with the selected member: BCC-CSM2-MR, CNRM-CM6-1, CNRM-ESM2-1, INM-CM5-0 and IPSL-CM6A-LR.
- Vapour pressure for all 16 GCMs.
- A temperature consistency constraint: tasmax − tasmin ≥ 0.2 °C.
- Defined climatology and bioclimatic periods.
- Monthly files encoded as 16-bit integers, with scale, offset, unit and NoData stored in the file metadata.

Details and the run order are in [`revision/README.md`](revision/README.md).

## Data structure

Monthly files are organised as `<variable>/<experiment>/<model>/` and named `<variable>_<model>_<experiment>_<period>_<year>.tif`, for example `pr/ssp126/ACCESS-CM2/pr_ACCESS-CM2_ssp126_2015-2100_2015.tif`. Each GeoTIFF holds the 12 monthly values of one year.

In version 2 the monthly files are INT16:

| Variable | Scale | Unit |
|---|---|---|
| pr | 1 | mm/month |
| tasmax, tasmin | 0.1 | °C |
| vp | 0.1 | hPa |

Decoded value = stored value × scale. NoData is −32768. Some software applies the stored scale automatically, so check one file and do not apply it twice.

Bioclimatic variables are stored as:
- `bioclim/historical/<model>/bio1.tif … bio19.tif`
- `bioclim/future/<scenario>/<period>/<model>/bio1.tif … bio19.tif`

## Requirements

R (terra, data.table, ncdf4, jsonlite, digest; the version 1 plotting scripts also use stringr, dplyr, tidyr and ggplot2) and Python with GDAL. The versions used for version 2 are listed in `revision/README.md`. Input file paths must be adapted to your system; placeholders are marked `<...>`.

## Data availability

- **Version 2:** climatologies and bioclimatic variables at https://doi.org/10.5281/zenodo.24826694; maximum and minimum temperature at https://doi.org/10.5281/zenodo.24827189; precipitation and vapour pressure at https://doi.org/10.5281/zenodo.24827328.
- **Version 1:** precipitation, maximum and minimum temperature and vapour pressure at https://doi.org/10.5281/zenodo.20469379; bioclimatic variables at https://doi.org/10.25919/ygtk-8r95.

## Citation

**Version 2** (three Zenodo records):

Dorji, S., Stewart, S. B., Bajwa, A. A., Shabbir, A., Abdul Aziz, A., & Adkins, S. W. (2026). Bhutan 250 m monthly CMIP6 climate dataset, version 2: Maximum and minimum temperature (Version 2.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.24827189

Dorji, S., Stewart, S. B., Bajwa, A. A., Shabbir, A., Abdul Aziz, A., & Adkins, S. W. (2026). Bhutan 250 m monthly CMIP6 climate dataset, version 2: Precipitation and vapour pressure (Version 2.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.24827328

Dorji, S., Stewart, S. B., Bajwa, A. A., Shabbir, A., Abdul Aziz, A., & Adkins, S. W. (2026). Bhutan 250 m monthly CMIP6 climate dataset, version 2: Climatologies and bioclimatic variables (Version 2.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.24826694

**Version 1** (precipitation, maximum temperature, minimum temperature and vapour pressure):

Dorji, S., Stewart, S., Bajwa, A., Shabbir, A., Abdul Aziz, A., & Adkins, S. (2026). High-resolution (250 m) historical and future climate dataset for Bhutan downscaled from 16 CMIP6 general circulation models (Version 1.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.20469379

**Version 1, bioclimatic variables:**

Dorji, Sangay; Stewart, Stephen; Bajwa, Ali; Abdul Aziz, Ammar; Shabbir, Asad; & Adkins, Steve (2024): BhutanBioClims: High-resolution (250 m) historical and projected (CMIP6) bioclimatic variables for Bhutan. v3. CSIRO. Data Collection. https://doi.org/10.25919/ygtk-8r95

## Contact

Sangay Dorji
Email: [dorjismo@gmail.com]
