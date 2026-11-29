# Bhutan CMIP6 climate downscaling

This repository contains scripts used to generate a high-resolution (250 m) climate dataset for Bhutan based on 16 CMIP6 general circulation models (GCMs).

## Overview

The dataset includes monthly climate variables for historical (1980–2014) and future (2015–2100) periods under four CMIP6 shared socio-economic pathways (SSPs): SSP1–2.6, SSP2–4.5, SSP3–7.0, and SSP5–8.5. Downscaling was performed using a modified delta (change factor) approach in which monthly anomalies were calculated relative to the historical GCM climatology at the native model resolution and subsequently interpolated to the 250 m observational grid. Multiplicative anomalies were applied for precipitation, while additive anomalies were applied for temperature variables. The interpolated anomalies were then combined with high-resolution observation-based monthly climatology to reconstruct spatially refined monthly climate fields while preserving the temporal variability of the original GCM simulations.

## Variables

### Primary variables
- Precipitation (pr)
- Minimum temperature (tasmin)
- Maximum temperature (tasmax)
- Vapour pressure (vp)

### Derived variables
- Bioclimatic variables (bio1–bio19)

Vapour pressure was derived from CMIP6 specific humidity (huss) and surface pressure (ps), aggregated to monthly means, and subsequently downscaled to 250 m resolution. It is included to support derivation of humidity-related variables (e.g., relative humidity) required for process-based models such as CLIMEX.

## Data Structure

### 1. Monthly climate variables
The primary variables (pr, tasmin, tasmax, vp) are organised as:

```
variable/
  experiment/
    model/
```

Example:

```
pr/
  ssp126/
    ACCESS-CM2/
```

Each file contains monthly data for a single year:

```
<variable>_<model>_<experiment>_<period>_<year>.tif
```

Example:

```
pr_ACCESS-CM2_ssp126_2015-2100_2015.tif
```

Each GeoTIFF file contains 12 layers corresponding to monthly values.

### 2. Bioclimatic variables
Bioclimatic variables (bio1–bio19) are provided as derived products.

**Historical:**

```
bioclim/
  historical/
    <model>/
      bio1.tif ... bio19.tif
```

**Future:**

```
bioclim/
  future/
    <scenario>/
      <period>/
        <model>/
          bio1.tif ... bio19.tif
```

These are generated for each model, scenario, and time period.

## Methods (Summary)
- Daily CMIP6 data were aggregated to monthly values
- Historical (1980–2014) climatologies were computed for each model at its native resolution
- Monthly anomalies (change factors) were calculated relative to the historical GCM climatology: multiplicative for precipitation, additive for temperature variables
- Anomalies were interpolated from the native GCM resolution to the 250 m observational grid
- Interpolated anomalies were combined with high-resolution observation-based monthly climatology, preserving the temporal variability of the original GCM simulations

## Vapour Pressure (Important Note)
Vapour pressure is available for one GCM (NorESM2-LM), as it was the only model with complete specific humidity (huss) and surface pressure (ps) data across all scenarios. This variable was generated to support derivation of relative humidity and related applications.

## Requirements
The scripts use the following R packages:

- terra
- stringr
- base R functions

## Usage
The scripts are provided as reference implementations of the workflow used to generate the dataset.  
Users will need to adapt file paths and input data locations to their own systems.

## Data Availability
The dataset for precipitation, maximum temperature, minimum temperature, and vapour pressure is available at  
[https://doi.org/10.5281/zenodo.20469379] while bioclimatic variables are available at [https://doi.org/10.25919/ygtk-8r95]. 

---

## Citation
If you use precipitation, maximum temperature, minimum temperature, and vapour pressure dataset, please cite:

Dorji, S., Stewart, S., Bajwa, A., Shabbir, A., Abdul Aziz, A., & Adkins, S. (2026). High-resolution (250 m) historical and future climate dataset for Bhutan downscaled from 16 CMIP6 general circulation models (Version 1.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.20469379

If you use bioclimatic variables, please cite:

Dorji, Sangay; Stewart, Stephen; Bajwa, Ali; Abdul Aziz, Ammar; Shabbir, Asad; & Adkins, Steve (2024): BhutanBioClims: High-resolution (250 m) historical and projected (CMIP6) bioclimatic variables for Bhutan. v3. CSIRO. Data Collection. https://doi.org/10.25919/ygtk-8r95

---

## Contact
Sangay Dorji
Email: [dorjismo@gmail.com]
