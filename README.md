# Why Flood-Exposure Estimates Disagree: Uncertainty-Aware Sentinel-1, MODIS, and Explainable Machine Learning in Cloudy Rice Wetlands

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Authors:** Akif Bin Sayeed¹, Srizon Pandit Dibya², Fariha Anam³, Noor Shaila Sarmin¹*  
¹ *GIS and Remote Sensing Lab, Department of Agroforestry and Environment, Gazipur Agricultural University (GAU), Gazipur 1706, Bangladesh*  
² *Faculty of Forestry and Environment, GAU*  
³ *Department of Agricultural Economics, GAU*  
*Corresponding author:* Noor Shaila Sarmin (`noorshaila@gau.edu.bd`)

---

## Overview
This repository contains the complete, 100% open-source Google Earth Engine (GEE) JavaScript pipelines, Google Colab Python notebooks, and frozen verification tables supporting our manuscript submitted to *Remote Sensing Applications: Society and Environment (RSASE, Elsevier)*. All analyses run at zero cost on public Earth Observation archives (`COPERNICUS/S1_GRD`, `COPERNICUS/S2_SR_HARMONIZED`, `GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED`, `GOOGLE/DYNAMICWORLD/V1`, `MODIS/061/MOD13Q1`, `MODIS/061/MYD13Q1`, `ESA/WorldCover/v200`, `JRC/GSW1_4/GlobalSurfaceWater`, `UCSB-CHG/CHIRPS/DAILY`, `ECMWF/ERA5_LAND/DAILY_AGGR`).

## Repository Structure

```text
.
├── gee/
│   ├── 01_7district_sar_exposure_and_phenology.js    # Primary 30 m 7-district SAR exposure, MODIS EVI, CHIRPS
│   ├── 02_ml_dataset_extraction_2015_2026.js         # 15-day multi-sensor ML feature extraction (2015–2026)
│   ├── 03_2026_5day_stride_and_s2_audit.js           # Exploratory 2026 5-day-stepped features & initial S2 check
│   ├── 04_supplement_3x3_grid_and_metadata.js        # 3x3 SAR threshold grid (Table S1) & 62-scene metadata (Table S2)
│   ├── 05_10yr_empirical_null_and_window_checks.js   # 10-year baseline (Table S3), window checks (Table S5), MODIS SummaryQA (Table S6)
│   ├── 06_modis_detailedqa_and_dynamicworld.js       # Bit-level MODIS DetailedQA decode (Table S7) & Dynamic World (Table S9)
│   └── 07_final_lock_s2_baseline_meghalaya.js        # Same-SAR S2 audit (Table 3), 30 m March baseline harmonization (Table S8), Indian Meghalaya rain (Table S10)
├── colab/
│   ├── 01_complete_ml_loyo_benchmark.ipynb           # 10-year nested LOYO benchmark, bootstrap CIs, TreeSHAP (Tables 4–6, Figs. 5–7)
│   ├── 02_2026_5day_oot_diagnostic.ipynb             # Exploratory 2026 5-day-stepped trajectories (Table 7, Fig. 8)
│   └── 03_ml_ablations_vif_deseasonalized.ipynb      # Month climatology, Rain-only, retrained ablations, VIF & deseasonalized LOYO (Tables S4a–S4f)
├── data/                                             # Frozen GEE/Colab summary CSVs & full positive-window provenance table (Table S4d)
├── requirements.txt
└── LICENSE
```

## Quick Reproduction Guide
1. **Earth Engine (`gee/01`–`07`):** Paste any script into the [Google Earth Engine Code Editor](https://code.earthengine.google.com/), click **Run**, and launch the export tasks under the **Tasks** tab.
2. **Google Colab (`colab/01`–`03`):** Open each `.ipynb` in [Google Colab](https://colab.research.google.com/), upload the exported `Haor_Fresh_ML_Dataset_2015_2026.csv`, and click **Runtime → Run all** (fixed random seed `2026`).

## Citation
If you use this code or data, please cite our manuscript (DOI to be added upon publication) and archive release via Zenodo.
