# Residential Wood Combustion Study

![Air Quality Modeling](https://img.shields.io/badge/domain-air_quality-blue)
![Python](https://img.shields.io/badge/language-python-green)

This repository contains tools for analyzing sensitivity of air quality modeling outputs from the SMOKE emissions modeling system and WRF meteorological modeling for this study analyzing the air quality and public health impacts of residential wood combustion (RWC) in the contiguous United States. Research was conducted by Kyan Shlipak and the Climate Change Research Group under P.I. Daniel Ethan Horton at the Northwestern University Department of Earth, Environmental, and Planetary Sciences.

## Project Structure

├── SMOKE_sensitivity_analyses/ # Main analysis scripts for SMOKE emissions

├── WRF_analyses/ # Main analysis scripts for SMOKE emissions

├── requirements.txt # Python dependencies

├── .gitignore # Git ignore rules

└── .gitattributes # Git configuration

### Script Descriptions

### `SMOKE_sensitivity_analyses/`
- **concentrations_plotting_2016vs2020.py** — Plot comparisons of RWC concentrations using 2014 vs. 2020 release of the NEI.
- **emissions_plotting_2016vs2020.py** — Plot comparisons of RWC emissions using 2014 vs. 2020 release of the NEI.
- **NEI_county_emissions_plotting.py** — Plot county-wide annualized NEI emissions in 2020 by RWC appliance.
- **surrogate_CBSA_plotting.py** — Plot surrogates used for RWC by combined statistical area.
- **emissions_plotting.py** — Plot CBSA and CONUS-wide processed PM2.5 emissions at the 4km gridded level.

### `WRF_analyses/`
- **aggregation_12km_36km.py** — This script analyzes the impact of Residential Wood Combustion (RWC) on PM2.5 concentrations at different spatial resolutions (4km, 12km, 36km).
- **check_WRF_stats.py** — This script evaluates the performance of WRF-CMAQ meteorological model outputs against observational data from NCDC LCD. It calculates various statistical metrics (mean bias, gross error, RMSE, correlation) for different meteorological variables including temperature, humidity, wind speed, and wind direction.
- **cmaq_epa_baseline_kyan.py** — Evaluate performance of CMAQ modeled pollutant concentrations against EPA AQS stations. 
- **CONUS_rwc_pm_analysis.py** — This script analyzes PM2.5 concentrations attributed to RWC across the contiguous United States (CONUS) using 4 km resolution model output data
- **distributional_impacts.py** — Assess the relative dispariaties of census tract-level RWC PM2.5 concentrations, emissions, and attributable mortality rates.
- **domain_map.py** — Generate map of the CONUS 4k domain
- **january_2016_typical_pm_validation.py** — Evaluate the valididity of our assumption that January 2016 has typical pollution and meteorology for an average winter month
- **mortality_rates_calculation.py** — Calculate census-tract-level RWC and total attributable mortality. Done for Chen and Hoek RR and Di et al. 2017 race/ethnicity-specific RR.
- **plotting_CMAQ_validation.py** — Evaluate WRF-CMAQ PM2.5 at each site. Plot performance metrics over time and space.
- **plotting_WRF_validation.py** — Evaluate WRF-CMAQ meteorology at each site. Plot performance metrics over time and space.
- **rwc_removed_emissions_species_checking.py** — Evaluate the magnitude of each species removed to align species from RWC in 2023 NEI platform to 2016 platform.
- **Source_apportionment_validation.py** — Validate simulated RWC PM2.5 by comparing individual gridcells and areas to source apportionment studies.
- **species_analysis.py** — Assess contribution of RWC to different PM2.5 species.
- **step1.py** — Get, process, and clean all LCD data for January 2016.
- **step2.py** — Align CONUS WRF-CMAQ data with LCD data for validation scripts and analyses.
- **wrf_avg_plotting.py** — Plot average WRF 4km CONUS meteorology.
- **WRF_to_census_tract.py** — Convert gridded concentrations to census-tract level concentrations.

## Installation

1. Clone repository:
   ```bash
   git clone [repository_url]
   cd Shlipak_RWC_Study
   ```
2. Install requirements:

```bash
  pip install -r requirements.txt
```

3. Run any analysis scripts.

## Contact

Researcher & corresponding author: Kyan Shlipak, kyanshlipak2026@u.northwestern.edu

## License

Distributed under the MIT License. See LICENSE for more information.
