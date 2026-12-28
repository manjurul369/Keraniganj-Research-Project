# Input data (not included)

This repository holds code only. To run the full analysis, place the files below in this folder with the same names.
The code reads them and never changes them. Temperatures are in °C. Blank cells mean "not available".

## `yearly/`

| File | Content |
|---|---|
| `LST.csv`, `NDVI.csv`, `NDBI.csv` | March–May mean of the study area, 1995–2025 |
| `master-data.csv` | The three series, with land-cover shares (%) and the land-based CO2 estimate in map years |
| `LST_annual_MarMay_1995_2025.csv` | LST mean, median, SD, range, scene counts by satellite, dates and valid area |
| `NDVI_NDBI_MarMay_1995_2025.csv` | NDVI and NDBI mean, SD, range and valid area |
| `AirTemp_MarMay.csv` | ERA5-Land 2 m air temperature, March–May mean, 1995–2025 |
| `AirTemp_MarApr.csv` | Air temperature at the time of the March–April images, 24 years |
| `ENSO_ONI_1994_2025.csv` | Oceanic Niño Index, three-month seasons |

`master-data.csv` holds the CO2 estimate in kt CO2 per year: class area (km²) × a fixed factor for each class. The factors
come from Table 2 of Fattah et al. (2021), in kg C per m² and year: water −0.0459, built-up 0.0724, agriculture 0.0497,
vegetation −0.0645, bare soil −0.0005. They are multiplied by 44/12 to give CO2.

## `landcover/`

| File | Content |
|---|---|
| `LULC_area_1995_2025.csv` | Area (km², ha) and share of each class in 1995, 2005, 2015 and 2025 |
| `LULC_accuracy_overall.csv` | Overall accuracy and kappa of each map |
| `LULC_accuracy_by_class.csv` | Producer's and user's accuracy and F1 of each class |

## `raster/`

| Folder | Files | Bands | Grid |
|---|---|---|---|
| `LST/` | 31, one per year | 1: LST (°C); 2: days with a valid observation | 120 m, EPSG:32646 |
| `NDVI/`, `NDBI/` | 31 each | 1: March–May median | 30 m, EPSG:32646 |
| `AirTemp/` | 31 | 1: ERA5-Land 2 m air temperature (°C); 2: valid months | about 11 km, EPSG:32646 |
| `LULC/` | 4 | 1: class code | about 30 m, EPSG:4326 |

File names, with the year in place of `YYYY`:

* `LST/Keraniganj_Spring_LST_YYYY.tif`
* `NDVI/Keraniganj_NDVI_YYYY_MAR_MAY_ROY_ON.tif`, `NDBI/Keraniganj_NDBI_YYYY_MAR_MAY_ROY_ON.tif`
* `AirTemp/Keraniganj_ERA5Land_2mAirTemp_YYYY.tif`
* `LULC/Keraniganj_LULC_YYYY_Final.tif`

Land-cover codes: 0 water, 1 built-up, 2 agricultural land/normal vegetation, 3 vegetation, 4 bare soil. Code 0 is also
used outside the study area, so the code separates the two with the boundary.

## `boundary/`

Keraniganj upazila (P-code BD302638) as `Keraniganj.geojson` and `Keraniganj.shp`, WGS 84 (EPSG:4326). Area 190.8 km².

## Notes on quality

* LST in 2000 comes from two scenes and is a statistical outlier. It is kept as measured.
* NDVI and NDBI cover 90.5% of the area in 2013, 97.3% in 2010 and 98.6% in 2000. All other years are above 99%.
* Landsat 8 reflectance was converted to Landsat 7-equivalent values (Roy et al., 2016) before NDVI and NDBI were calculated.

## Sources and terms

| Data | Source |
|---|---|
| Landsat 5, 7, 8 and 9, Collection 2 Level-2 | United States Geological Survey, through Google Earth Engine |
| ERA5-Land | Copernicus Climate Change Service |
| Oceanic Niño Index | NOAA Climate Prediction Center |
| Boundary | Attributes follow the OCHA / Bangladesh Bureau of Statistics administrative boundary set |

The original data and the boundary keep the terms of their providers.
