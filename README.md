# Land-Cover Change and Surface Heat in a Peri-Urban Delta: Hotspot Forecasting and Targeted Greening in Keraniganj, Bangladesh

Code for the study

> **Land-Cover Transformation and Surface-Heat Dynamics in a Peri-Urban Delta: Hotspot Forecasting and Spatially Targeted Cooling in Keraniganj, Bangladesh (1995–2025)**
>
> Manuscript in preparation.

## Authors

Anindo Paul Sourav¹, Md Manjurul Islam², Mahfuj Ahmed¹, Tama Sikder³, Md. Tousif Hossain¹, Sauvik Chakraborty¹,
Sakib Fuhad Al Munim¹, Mahbubul Alam¹, Sukhen Goswami¹ (corresponding author)

¹ Department of Geology and Mining, ² Department of Soil, Water and Environment, ³ Department of Botany,
University of Barishal, Barishal 8254, Bangladesh

## Description

The study area is Keraniganj, a 190.8 km² upazila beside Dhaka. The code uses Landsat land surface temperature (LST),
vegetation (NDVI) and built-up (NDBI) indices for March–May of every year from 1995 to 2025, and land-cover maps for
1995, 2005, 2015 and 2025. The parts are:

| Part | Folder | What it does |
|---|---|---|
| **A** Yearly means | `src/yearly/` | Tests 17 time-series models and 12 models with extra predictors, and forecasts LST, NDVI and NDBI to 2040 |
| **B** Hot spots | `src/hotspots/` | Maps heat hot spots (Getis-Ord Gi\*), forecasts them one and five years ahead, and maps 2026 and 2030 |
| **C** Causes and cooling | `src/causes/` | Emerging hot spot types, conformal prediction zones, XGBoost with SHAP, geographically weighted regression, cooling scenarios |
| **D** Article | `src/article/` | Land-cover change, error-adjusted areas, trends, the land-based CO2 estimate, and the article figures |
| **GEE** | `gee/` | Google Earth Engine scripts that made the maps from satellite and climate data |

[docs/WORKFLOW.md](docs/WORKFLOW.md) explains the steps. [docs/OUTPUTS.md](docs/OUTPUTS.md) shows which script and file
give each table and figure.

## Quick test

After installation (next section), run from the repository root:

```bash
python tests/quick_test.py
```

It takes less than a minute and needs no data. On made-up numbers it checks that the scripts are complete, that the
trend models and the hot spot method work, and that no forecast changes when later data are replaced with random
numbers (no data leakage). The last line should be `6/6 checks passed`.

If the study data and the published tables are in place, 15 more checks compare the code with the published results.

## Installation

```bash
git clone https://github.com/manjurul369/Keraniganj-Research-Project.git
cd Keraniganj-Research-Project
python3.12 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

or, with conda:

```bash
conda env create -f environment.yml
conda activate keraniganj-heat
```

The figures use the Arial font. Without it, Matplotlib uses its default font and the layout may shift a little.

## Running the full analysis

The input data are not in this repository. [data/README.md](data/README.md) lists the files, their names and their
sources. The Google Earth Engine scripts in [gee/](gee/README.md) make the maps. With these files in `data/`, run:

```bash
python run_all.py
```

This runs all 28 steps in the right order, up to three at once. It takes about 17 minutes on an Apple M5 with 16 GB
of memory. The results are written to `results/`. `verify_results.py` compares them with the published tables, for
those who have these tables in `reference_results/`.

Other options:

```bash
python run_all.py --list             # show the steps and what each one needs
python run_all.py --part yearly      # one part: yearly, hotspots, causes or article
python run_all.py --jobs 1           # one step at a time, for small computers
```

Part C needs the maps of part B, and part D needs all the others.

## Repository structure

```
├── README.md                this file
├── LICENSE                  MIT licence (code)
├── CITATION.cff             how to cite
├── requirements.txt         Python packages with versions (pip)
├── environment.yml          the same environment for conda
├── run_all.py               runs everything in order
├── verify_results.py        compares new results with the published ones
├── data/README.md           list of the input files (the data are not included)
├── gee/                     Google Earth Engine scripts that made the input maps
├── src/
│   ├── paths.py             all input and output locations
│   ├── preparation/         yearly NDVI and NDBI means from the maps
│   ├── yearly/              part A
│   ├── hotspots/            part B
│   ├── causes/              part C
│   └── article/             part D
├── tests/quick_test.py      quick test
├── docs/                    WORKFLOW.md and OUTPUTS.md
└── results/                 created by the scripts (not under version control)
```

## How data leakage is avoided

* A forecast for year *y* uses only data from before year *y*. Models are trained only on earlier years.
* The hot spot model was chosen on 2008–2015 and is reported on 2016–2025.
* Extra predictors are used only if they were known before the season, for example the latest earlier land-cover map.
* Cut-offs for the conformal zones come only from earlier forecasts.
* Parts A, B and C each have a leakage test: all later data are replaced with random numbers, and the forecasts must stay the same.
* The row "chosen in advance" in Table 6 picks, for each year from 2018, the model with the smallest error in the earlier test years.
* Random processes have fixed seeds.

## Limits

* LST describes the daytime surface in clear March–May weather. It is not air temperature.
* The land-based CO2 estimate uses factors from the literature (Table 2 of Fattah et al., 2021, https://doi.org/10.1016/j.rsase.2021.100508). They were not measured in Keraniganj.
* The links between land cover and heat are associations, not proof of cause.
* LST in 2000 comes from two scenes and is a statistical outlier. It is kept as measured.
* NDVI and NDBI in 2013 have no clear observation for about 10% of the area.

## Not included

* **Data and result tables.** This repository holds code only. The processed data are on Mendeley Data:
  https://doi.org/10.17632/h256n6n3nn.1
* **Figure 1** (study area). It was made in GIS software.

## Licence

MIT (see `LICENSE`).

## Citation

If you use this code, please cite this repository (`CITATION.cff`) and the article once it is published.
