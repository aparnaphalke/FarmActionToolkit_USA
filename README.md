
# Farm Action Toolkit for the United States (FAcT-USA)

Earth observation–driven agricultural insights for improved agricultural decision-making, crop modeling, irrigation planning, and flash drought resilience.

## Overview

The Farm Action Toolkit for the United States (FAcT-USA) is an Earth observation–driven agricultural monitoring framework designed to generate scalable, multi-year datasets on cropland extent, crop type, and planting dynamics.

The framework integrates multi-sensor satellite observations, artificial intelligence and machine learning (AI/ML), and phenology-guided analytical approaches to generate:

- Cropland extent maps
- Crop type distribution maps
- Planting date estimates (Day of Year, DOY)
- Multi-scale agricultural information

## Interactive Application and Open Data

| Resource | Access |
|---|---|
| FAcT-USA Interactive Application | [Launch Application](https://ee-cropmonitor.projects.earthengine.app/view/farm-action-toolkit-for-the-united-states-of-america-fact-usa) |
| Latest Dataset – All Versions DOI | [Zenodo](https://doi.org/10.5281/zenodo.19671982) |
| Version 2.0 – Alabama 2020–2026 | [Download Data](https://doi.org/10.5281/zenodo.25367982) |
| Version 1.0 – Alabama 2024 | [Download Data](https://doi.org/10.5281/zenodo.19671983) |

## Alabama Implementation (2020–2026)

The current implementation provides statewide agricultural datasets for seven growing seasons across Alabama.

The workflow is implemented across six Agricultural Statistics Districts (ASDs):

- ASD 110
- ASD 120
- ASD 130
- ASD 140
- ASD 150
- ASD 160

District-specific agricultural characteristics and crop development dynamics are considered when generating statewide products.

## Scientific Approach

The FAcT-USA framework integrates:

- Landsat and Harmonized Landsat–Sentinel (HLS) observations
- Vegetation-index time series
- AI/ML-based cropland extent mapping
- Crop type mapping
- Phenology assessment using the Advanced Peak Value Method (APVM)
- Satellite-derived planting date estimation
- Spatial aggregation across multiple geographic scales

## Available Data Products

| Product | Spatial scale |
|---|---|
| Cropland extent | 30 m |
| Corn distribution | 30 m |
| Corn planting date | 30 m pixel-level estimates for 2020–2023 and 2025–2026 |
| Corn-Observed planting date | Census block |
| Corn-Interpreted planting date | Census block |
| Aggregated planting date | Census block group |
| Aggregated planting date | County |

The original 2024 planting date products are retained for continuity and reproducibility. The legacy 2024 statewide planting date surface differs from the newer pixel-level products. Refer to the Zenodo documentation for year-specific distinctions.

### Corn-Observed and Corn-Interpreted

- **Corn-Observed:** Aggregated corn planting date estimates restricted to mapped corn-growing areas.
- **Corn-Interpreted:** Aggregated corn planting date estimates without the corn distribution mask, supporting potential corn planting scenarios across existing croplands.

Corn-Interpreted products are intended for scenario-based modeling and agricultural planning. They do not represent independently observed planting dates outside mapped corn-growing areas.

## Stakeholder-Driven Development

The Alabama implementation was developed in collaboration with the Alabama Office of the State Climatologist (AOSC) to integrate satellite-derived agricultural insights into its approximately 4 km GridDSSAT crop modeling framework.

Applications include:

- Flash drought resilience
- Crop growth and development assessment
- Agricultural water demand characterization
- Irrigation planning and prioritization
- Scenario-based crop modeling
- Agricultural risk assessment

## Repository Structure

The repository retains the original Google Earth Engine workflows:

- `gee/planting_date_detection_hls_asd.js`
- `gee/block_level_aggregation_asd.js`

Additional multi-year processing and application workflows will be organized and added progressively.

## Version History

| Version | Coverage |
|---|---|
| 1.0 | Alabama 2024 |
| 2.0 | Alabama 2020–2026, including Corn-Observed and Corn-Interpreted products and expanded geospatial datasets |

Version 2.0 contains 82 data files and two supporting documentation files.

## Future Development

FAcT-USA is designed to progressively expand across additional growing seasons, crop types, agricultural insights, and geographic regions of the United States.

## Citation

Phalke, A. R., & Cox, S. (2026). Farm Action Toolkit (FAcT-USA): Multi-Year Cropland Extent, Crop Type, and Planting Date Dataset for the United States Derived from Earth Observation — Alabama (2020–2026) (Version 2.0) [Dataset]. Zenodo.

https://doi.org/10.5281/zenodo.25367982

## License

- Source code: Apache License 2.0
- Published datasets: Creative Commons Attribution 4.0 International (CC BY 4.0)

## Acknowledgements

This work is developed through NASA-supported efforts, including EarthRISE, building upon agricultural Earth observation capabilities developed through SERVIR.
