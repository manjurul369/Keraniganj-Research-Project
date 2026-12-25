var aoi = ee.FeatureCollection(
  'projects/ee-anindo046/assets/Keraniganj'
);

var geom = aoi.geometry();

var START_YEAR = 1995;
var END_YEAR = 2025;

var START_MONTH = 3;
var END_MONTH = 6;

var EXPECTED_MONTHS = ee.List([3, 4, 5]);

var DATASET_ID =
  'ECMWF/ERA5_LAND/MONTHLY_AGGR';

var TEMP_BAND = 'temperature_2m';

var KELVIN_TO_CELSIUS = 273.15;

var OUTPUT_CRS = 'EPSG:32646';

var SOURCE_PIXEL_SIZE_M = 11132;

var OUTPUT_SCALE_M = 11132;

var NO_DATA = -9999;

var MAX_PIXELS = 1e13;
var TILE_SCALE = 4;

var DRIVE_FOLDER =
  '2026-12-22_Keraniganj_ERA5Land_AirTemp_MarMay_1995_2025_EPSG32646';

var EXPORT_CSV = true;
var EXPORT_TIFF = true;

var era5 = ee.ImageCollection(DATASET_ID)

  .filterBounds(geom)

  .filterDate(
    ee.Date.fromYMD(START_YEAR, START_MONTH, 1),
    ee.Date.fromYMD(END_YEAR, END_MONTH, 1)
  )

  .select(TEMP_BAND)

  .sort('system:time_start');

var firstImage = ee.Image(era5.first());

var sourceProjection = firstImage
  .select(TEMP_BAND)
  .projection();

var AOI_AREA_M2 = geom.area(1);

var AOI_AREA_KM2 = AOI_AREA_M2.divide(1e6);

print('========================================');
print('DATASET:', DATASET_ID);
print('VARIABLE:', TEMP_BAND);
print('SOURCE PROJECTION:', sourceProjection);
print('SOURCE PIXEL SIZE:', SOURCE_PIXEL_SIZE_M);
print('OUTPUT CRS:', OUTPUT_CRS);
print('OUTPUT SCALE:', OUTPUT_SCALE_M);
print('AOI AREA (km2):', AOI_AREA_KM2);
print('STUDY PERIOD:', START_YEAR + '-' + END_YEAR);
print('SEASON: MARCH-MAY');
print('========================================');

Map.centerObject(aoi, 10);

Map.addLayer(
  aoi,
  {color: 'yellow'},
  'Keraniganj AOI',
  true
);

function safeNumber(dictionary, key, fallback) {

  dictionary = ee.Dictionary(dictionary);

  return ee.Number(
    ee.Algorithms.If(
      dictionary.contains(key),
      dictionary.get(key),
      fallback
    )
  );

}

var temperatureReducer = ee.Reducer.mean()

  .combine({
    reducer2: ee.Reducer.median(),
    sharedInputs: true
  })

  .combine({
    reducer2: ee.Reducer.stdDev(),
    sharedInputs: true
  })

  .combine({
    reducer2: ee.Reducer.min(),
    sharedInputs: true
  })

  .combine({
    reducer2: ee.Reducer.max(),
    sharedInputs: true
  })

  .combine({
    reducer2: ee.Reducer.count(),
    sharedInputs: true
  });

var annualImages = [];
var annualFeatures = [];

var monthlyAudit = ee.FeatureCollection([]);

var sampleYears = [
  1995,
  2000,
  2002,
  2005,
  2010,
  2015,
  2020,
  2025
];

for (
  var year = START_YEAR;
  year <= END_YEAR;
  year++
) {

  var startDate = ee.Date.fromYMD(
    year, START_MONTH, 1
  );

  var endDate = ee.Date.fromYMD(
    year, END_MONTH, 1
  );

  var monthly = era5

    .filterDate(startDate, endDate)

    .sort('system:time_start');

  var monthlyCount = monthly.size();

  var dateList = ee.List(
    monthly.aggregate_array('system:time_start')
  );

  var monthsPresent = dateList

    .map(function(timestamp) {

      return ee.Date(timestamp).get('month');

    })

    .distinct()

    .sort();

  var monthSetMatches = ee.Algorithms.IsEqual(
    monthsPresent,
    EXPECTED_MONTHS
  );

  var completeMonthFlag = ee.Number(

    ee.Algorithms.If(

      monthlyCount.eq(3),

      ee.Algorithms.If(
        monthSetMatches,
        1,
        0
      ),

      0

    )

  );

  var currentAudit = ee.FeatureCollection(

    monthly.map(function(image) {

      var date = ee.Date(
        image.get('system:time_start')
      );

      var days = date.advance(1, 'month')
        .difference(date, 'day');

      return ee.Feature(null, {

        year: year,

        month: date.get('month'),

        date: date.format('YYYY-MM'),

        days_in_month: days,

        dataset: DATASET_ID,

        variable: TEMP_BAND,

        original_unit: 'Kelvin'

      });

    })

  );

  monthlyAudit = monthlyAudit.merge(currentAudit);

  var emptyMonth = ee.Image.constant(0)

    .rename(TEMP_BAND)

    .updateMask(ee.Image.constant(0))

    .setDefaultProjection(sourceProjection)

    .set('system:time_start', startDate.millis());

  var safeMonthly = monthly.merge(

    ee.ImageCollection.fromImages([
      emptyMonth
    ])

  );

  var weightedMonthly = safeMonthly.map(

    function(image) {

      var date = ee.Date(
        image.get('system:time_start')
      );

      var daysInMonth = date

        .advance(1, 'month')

        .difference(date, 'day');

      var tempC = image

        .select(TEMP_BAND)

        .subtract(KELVIN_TO_CELSIUS)

        .rename('T2M_C');

      var weightedTemperature = tempC

        .multiply(daysInMonth)

        .rename('WEIGHTED_TEMP');

      var dayWeight = tempC

        .multiply(0)

        .add(daysInMonth)

        .rename('DAY_WEIGHT');

      return weightedTemperature

        .addBands(dayWeight)

        .copyProperties(image, [
          'system:time_start'
        ]);

    }

  );

  var weightedSum = weightedMonthly

    .select('WEIGHTED_TEMP')

    .sum();

  var validDaySum = weightedMonthly

    .select('DAY_WEIGHT')

    .sum();

  var validMonths = safeMonthly

    .select(TEMP_BAND)

    .count()

    .rename('VALID_MONTHS');

  var completePixelMask = validMonths

    .eq(3)

    .and(
      ee.Image.constant(completeMonthFlag).eq(1)
    );

  var seasonalTemp = weightedSum

    .divide(validDaySum)

    .rename('T2M_C')

    .updateMask(completePixelMask)

    .clip(geom);

  var validMonthBand = validMonths

    .unmask(0, false)

    .toFloat()

    .rename('VALID_MONTHS')

    .clip(geom);

  var annualStack = seasonalTemp

    .addBands(validMonthBand);

  annualImages.push(annualStack);

  var stats = seasonalTemp.reduceRegion({

    reducer: temperatureReducer,

    geometry: geom,

    crs: OUTPUT_CRS,

    scale: OUTPUT_SCALE_M,

    maxPixels: MAX_PIXELS,

    tileScale: TILE_SCALE

  });

  var validAreaDict = ee.Image.pixelArea()

    .rename('VALID_AREA_M2')

    .updateMask(seasonalTemp.mask())

    .reduceRegion({

      reducer: ee.Reducer.sum(),

      geometry: geom,

      crs: OUTPUT_CRS,

      scale: OUTPUT_SCALE_M,

      maxPixels: MAX_PIXELS,

      tileScale: TILE_SCALE

    });

  var validAreaM2 = safeNumber(
    validAreaDict,
    'VALID_AREA_M2',
    0
  );

  var validAreaKm2 = validAreaM2.divide(1e6);

  var validAreaPct = validAreaM2

    .divide(AOI_AREA_M2)

    .multiply(100);

  var validGridCellCount = safeNumber(

    stats,

    'T2M_C_count',

    0

  );

  var status = ee.String(

    ee.Algorithms.If(

      completeMonthFlag.eq(0),

      'INCOMPLETE_MONTH_SET',

      ee.Algorithms.If(

        validGridCellCount.eq(0),

        'NO_VALID_GRID_CELLS',

        'COMPLETE_MARCH_APRIL_MAY'

      )

    )

  );

  var annualFeature = ee.Feature(null, {

    year: year,

    dataset: DATASET_ID,

    variable: '2m Air Temperature',

    height_m: 2,

    unit: 'Degree Celsius',

    season: 'Pre-monsoon',

    season_start: startDate.format('YYYY-MM-dd'),

    season_end: ee.Date.fromYMD(
      year, END_MONTH, 1
    ).advance(-1, 'day').format('YYYY-MM-dd'),

    months_present: monthsPresent.join(','),

    monthly_record_count: monthlyCount,

    complete_month_set: completeMonthFlag,

    weighting_method:
      'Calendar-day-weighted monthly mean',

    composite_method:
      'March-May seasonal mean',

    seasonal_calendar_days: 92,

    spatial_crs: OUTPUT_CRS,

    output_scale_m: OUTPUT_SCALE_M,

    source_nominal_pixel_size_m: SOURCE_PIXEL_SIZE_M,

    AOI_area_km2: AOI_AREA_KM2,

    mean_T2M_C: safeNumber(
      stats, 'T2M_C_mean', NO_DATA
    ),

    median_T2M_C: safeNumber(
      stats, 'T2M_C_median', NO_DATA
    ),

    SD_T2M_C: safeNumber(
      stats, 'T2M_C_stdDev', NO_DATA
    ),

    min_T2M_C: safeNumber(
      stats, 'T2M_C_min', NO_DATA
    ),

    max_T2M_C: safeNumber(
      stats, 'T2M_C_max', NO_DATA
    ),

    valid_grid_cell_count: validGridCellCount,

    valid_area_km2: validAreaKm2,

    valid_area_percent: validAreaPct,

    status: status

  });

  annualFeatures.push(annualFeature);

  if (sampleYears.indexOf(year) !== -1) {

    print('========================================');

    print('AIR TEMPERATURE YEAR:', year);

    print('MONTHLY RECORDS:', monthlyCount);

    print('MONTHS PRESENT:', monthsPresent);

    print('COMPLETE MONTH SET:', completeMonthFlag);

    print('SEASONAL AIR TEMPERATURE:', seasonalTemp);

    print('ANNUAL SUMMARY:', annualFeature);

    print('========================================');

  }

  if (EXPORT_TIFF) {

    var outputImage = annualStack

      .select([
        'T2M_C',
        'VALID_MONTHS'
      ])

      .toFloat()

      .clip(geom)

      .unmask(NO_DATA);

    Export.image.toDrive({

      image: outputImage,

      description:
        'Keraniganj_ERA5Land_2mAirTemp_' + year,

      folder: DRIVE_FOLDER,

      fileNamePrefix:
        'Keraniganj_ERA5Land_2mAirTemp_' + year,

      region: geom,

      crs: OUTPUT_CRS,

      scale: OUTPUT_SCALE_M,

      maxPixels: MAX_PIXELS,

      fileFormat: 'GeoTIFF',

      formatOptions: {

        cloudOptimized: true,

        noData: NO_DATA

      }

    });

  }

}

var annualSummary = ee.FeatureCollection(

  annualFeatures

).sort('year');

print('========================================');

print('FINAL AIR TEMPERATURE SUMMARY');

print('EXPECTED YEARS:', 31);

print('ACTUAL ANNUAL RECORDS:', annualSummary.size());

print('EXPECTED MONTHLY INPUTS:', 93);

print('OUTPUT CRS:', OUTPUT_CRS);

print('OUTPUT SCALE:', OUTPUT_SCALE_M);

print('========================================');

var selectedResults = annualSummary

  .filter(
    ee.Filter.inList('year', sampleYears)
  )

  .select([

    'year',

    'monthly_record_count',

    'months_present',

    'complete_month_set',

    'mean_T2M_C',

    'median_T2M_C',

    'SD_T2M_C',

    'min_T2M_C',

    'max_T2M_C',

    'valid_grid_cell_count',

    'valid_area_percent',

    'spatial_crs',

    'output_scale_m',

    'status'

  ]);

print(
  'SELECTED ANNUAL RESULTS:',
  selectedResults
);

print(
  'MONTHLY INPUT AUDIT:',
  monthlyAudit.filter(
    ee.Filter.inList('year', sampleYears)
  )
);

print(
  'WARNING: INCOMPLETE YEARS:',
  annualSummary.filter(
    ee.Filter.eq('complete_month_set', 0)
  )
);

print(
  'WARNING: YEARS WITHOUT VALID GRID CELLS:',
  annualSummary.filter(
    ee.Filter.eq('valid_grid_cell_count', 0)
  )
);

var image2025 = annualImages[
  END_YEAR - START_YEAR
];

print(
  '2025 IMAGE BANDS:',
  image2025.bandNames()
);

Map.addLayer(

  image2025.select('T2M_C'),

  {

    min: 20,

    max: 40,

    palette: [

      '313695',
      '4575B4',
      '74ADD1',
      'ABD9E9',
      'FFFFBF',
      'FDAE61',
      'F46D43',
      'D73027',
      'A50026'

    ]

  },

  'ERA5-Land 2m Air Temperature 2025 (C)'

);

if (EXPORT_CSV) {

  Export.table.toDrive({

    collection: annualSummary,

    description:
      'Keraniganj_ERA5Land_2mAirTemp_Annual_1995_2025',

    folder: DRIVE_FOLDER,

    fileNamePrefix:
      'Keraniganj_ERA5Land_2mAirTemp_Annual_1995_2025',

    fileFormat: 'CSV'

  });

  Export.table.toDrive({

    collection: monthlyAudit,

    description:
      'Keraniganj_ERA5Land_Monthly_Audit_1995_2025',

    folder: DRIVE_FOLDER,

    fileNamePrefix:
      'Keraniganj_ERA5Land_Monthly_Audit_1995_2025',

    fileFormat: 'CSV'

  });

}

print('========================================');

print('AIR TEMPERATURE EXPORT INFORMATION');

print('ANNUAL TIFF TASKS:', EXPORT_TIFF ? 31 : 0);

print('ANNUAL SUMMARY CSV:', EXPORT_CSV ? 1 : 0);

print('MONTHLY AUDIT CSV:', EXPORT_CSV ? 1 : 0);

print('TIFF BANDS:', [
  'T2M_C',
  'VALID_MONTHS'
]);

print('OUTPUT CRS:', OUTPUT_CRS);

print('OUTPUT SCALE (m):', OUTPUT_SCALE_M);

print('NODATA:', NO_DATA);

print('DRIVE FOLDER:', DRIVE_FOLDER);

print('========================================');
