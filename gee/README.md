# Google Earth Engine scripts

These scripts made the input maps and tables from satellite and climate data. Run them in the
[Earth Engine Code Editor](https://code.earthengine.google.com/), then start the exports in the Tasks tab. The files go
to Google Drive.

| Script | Data | Period | Main output |
|---|---|---|---|
| `01_Keraniganj_LULC_Classification.js` | Landsat 5, 7, 8 and 9 | Full years 1995, 2005, 2015 and 2025 | Land-cover maps (random forest), areas and accuracy |
| `02_Keraniganj_Annual_NDVI_NDBI.js` | Landsat 5, 7 and 8 | March–May of each year, 1995–2025 | NDVI and NDBI maps (30 m) and a yearly table |
| `03_Keraniganj_PreMonsoon_LST.js` | Landsat 5, 7, 8 and 9 | March–May of each year, 1995–2025 | LST maps (120 m), a yearly table and scene lists |
| `04_Keraniganj_ERA5Land_Air_Temperature.js` | ERA5-Land monthly data | March–May of each year, 1995–2025 | Air temperature maps and a yearly table |

## Notes

* Scripts 02, 03 and 04 all cover 1 March to 31 May. Script 02 has `END_MONTH = 5` because it includes the end month.
  Scripts 03 and 04 have `END_MONTH = 6` because they stop before 1 June.
* In script 02, Landsat 8 reflectance is converted to Landsat 7-equivalent values (Roy et al., 2016). This is the
  `ROY_ON` part of the file names.
* In script 02, the images for 2010 come from the Landsat source with the largest valid coverage of the study area.
* The scripts read the study-area boundary from an Earth Engine asset, and script 01 also reads training geometries.
  You need read access to these assets. For the boundary you can also use your own file: change the path in `aoi`.
* To use the maps with the Python code, put them in `data/raster/`. The folders and file names are listed in
  [data/README.md](../data/README.md).
