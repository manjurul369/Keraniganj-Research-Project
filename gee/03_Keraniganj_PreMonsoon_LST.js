var aoi = ee.FeatureCollection(
  'projects/ee-anindo046/assets/Keraniganj'
);

var geom = aoi.geometry();

var START_YEAR = 1995;
var END_YEAR = 2025;

var START_MONTH = 3;
var END_MONTH = 6;                              

var CLOUD_LIMIT = 60;                      

var TARGET_SCALE = 120;
var TARGET_CRS = 'EPSG:32646';

var DRIVE_FOLDER =
  'LST_Keraniganj_Spring_MarMay_1995_2025';

var EXPORT_IMAGES = true;
var EXPORT_CSV = true;

var ST_SCALE = 0.00341802;
var ST_OFFSET = 149.0;
var KELVIN_OFFSET = 273.15;

function prepareLandsat(
  image,
  sensorName,
  thermalBand
) {

  var qa = image.select('QA_PIXEL');

  var qaMask = qa.bitwiseAnd(63).eq(0);

  var lst = image.select(thermalBand)
    .multiply(ST_SCALE)
    .add(ST_OFFSET)
    .subtract(KELVIN_OFFSET)
    .rename('LST_C');

  lst = lst.updateMask(qaMask);

  var lst120 = lst
    .reduceResolution({

      reducer: ee.Reducer.mean(),

      maxPixels: 1024,

      bestEffort: false

    })
    .reproject({

      crs: TARGET_CRS,

      scale: TARGET_SCALE

    })
    .rename('LST_C');

  return lst120
    .copyProperties(image, [
      'system:time_start',
      'LANDSAT_PRODUCT_ID',
      'CLOUD_COVER',
      'WRS_PATH',
      'WRS_ROW'
    ])
    .set({

      sensor: sensorName,

      acquisition_date: ee.Date(
        image.get('system:time_start')
      ).format('YYYY-MM-dd'),

      date_key: ee.Date(
        image.get('system:time_start')
      ).format('YYYY-MM-dd'),

      scene_id: image.get('LANDSAT_PRODUCT_ID')

    });

}

function getSensorCollection(
  collectionID,
  sensorName,
  thermalBand,
  startDate,
  endDate
) {

  var raw = ee.ImageCollection(collectionID)
    .filterBounds(geom)
    .filterDate(startDate, endDate);

  var l2sp = raw.filter(
    ee.Filter.eq('PROCESSING_LEVEL', 'L2SP')
  );

  var accepted = l2sp.filter(
    ee.Filter.lt('CLOUD_COVER', CLOUD_LIMIT)
  );

  var processed = accepted.map(function(image) {

    return prepareLandsat(
      image,
      sensorName,
      thermalBand
    );

  });

  return {

    raw: raw,

    l2sp: l2sp,

    accepted: accepted,

    processed: processed

  };

}

var lstReducer = ee.Reducer.mean()

  .combine({

    reducer2: ee.Reducer.median(),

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

    reducer2: ee.Reducer.stdDev(),

    sharedInputs: true

  })

  .combine({

    reducer2: ee.Reducer.count(),

    sharedInputs: true

  });

var aoiAreaM2 = geom.area(1);

var aoiAreaKm2 = aoiAreaM2.divide(1e6);

function getSafeNumber(dictionary, key) {

  dictionary = ee.Dictionary(dictionary);

  return ee.Number(
    ee.Algorithms.If(

      dictionary.contains(key),

      dictionary.get(key),

      0

    )
  );

}

var annualImages = {};

var summaryFeatures = [];

var sceneAuditParts = [];

var dailyAuditParts = [];

for (
  var year = START_YEAR;
  year <= END_YEAR;
  year++
) {

  var startDate = ee.Date.fromYMD(
    year,
    START_MONTH,
    1
  );

  var endDate = ee.Date.fromYMD(
    year,
    END_MONTH,
    1
  );

  var l5 = getSensorCollection(

    'LANDSAT/LT05/C02/T1_L2',

    'Landsat 5 TM',

    'ST_B6',

    startDate,

    endDate

  );

  var l7 = getSensorCollection(

    'LANDSAT/LE07/C02/T1_L2',

    'Landsat 7 ETM+',

    'ST_B6',

    startDate,

    endDate

  );

  var l8 = getSensorCollection(

    'LANDSAT/LC08/C02/T1_L2',

    'Landsat 8 OLI/TIRS',

    'ST_B10',

    startDate,

    endDate

  );

  var l9 = getSensorCollection(

    'LANDSAT/LC09/C02/T1_L2',

    'Landsat 9 OLI-2/TIRS-2',

    'ST_B10',

    startDate,

    endDate

  );

  var scenes = l5.processed

    .merge(l7.processed)

    .merge(l8.processed)

    .merge(l9.processed);

  var totalScenes = scenes.size();

  var currentSceneAudit = ee.FeatureCollection(

    scenes.map(function(image) {

      return ee.Feature(null, {

        year: year,

        acquisition_date: image.get(
          'acquisition_date'
        ),

        sensor: image.get('sensor'),

        scene_id: image.get(
          'LANDSAT_PRODUCT_ID'
        ),

        cloud_cover_percent: image.get(
          'CLOUD_COVER'
        ),

        WRS_PATH: image.get('WRS_PATH'),

        WRS_ROW: image.get('WRS_ROW'),

        processing_level: 'L2SP'

      });

    })

  );

  sceneAuditParts.push(currentSceneAudit);

  var uniqueDates = ee.List(

    scenes.aggregate_array('date_key')

  )
  .distinct()
  .sort();

  var dailyCollection = ee.ImageCollection.fromImages(

    uniqueDates.map(function(dateValue) {

      var dateString = ee.String(dateValue);

      var sameDay = scenes

        .filter(
          ee.Filter.eq('date_key', dateString)
        )
        .sort('sensor');

      var dailyMosaic = sameDay

        .mosaic()

        .rename('LST_C')

        .clip(geom);

      return dailyMosaic.set({

        'system:time_start':

          ee.Date.parse(
            'yyyy-MM-dd',
            dateString
          ).millis(),

        date_key: dateString,

        daily_scene_count: sameDay.size(),

        daily_sensors:

          sameDay.aggregate_array('sensor').distinct()

      });

    })

  );

  var numberOfDates = dailyCollection.size();

  var currentDailyAudit = ee.FeatureCollection(

    dailyCollection.map(function(image) {

      return ee.Feature(null, {

        year: year,

        date: image.get('date_key'),

        scene_count: image.get(
          'daily_scene_count'
        ),

        sensors: image.get('daily_sensors')

      });

    })

  );

  dailyAuditParts.push(currentDailyAudit);

  var emptyImage = ee.Image.constant(0)

    .rename('LST_C')

    .updateMask(ee.Image.constant(0))

    .reproject({

      crs: TARGET_CRS,

      scale: TARGET_SCALE

    });

  var safeDailyCollection = dailyCollection.merge(

    ee.ImageCollection.fromImages([emptyImage])

  );

  var annualLST = safeDailyCollection

    .median()

    .rename('LST_C')

    .clip(geom);

  var observationDays = safeDailyCollection

    .count()

    .rename('VALID_OBS_DAYS')

    .unmask(0)

    .clip(geom);

  observationDays = observationDays.updateMask(
    annualLST.mask()
  );

  var stats = annualLST.reduceRegion({

    reducer: lstReducer,

    geometry: geom,

    scale: TARGET_SCALE,

    crs: TARGET_CRS,

    maxPixels: 1e13,

    tileScale: 4

  });

  var validAreaDict = ee.Image.pixelArea()

    .rename('valid_area_m2')

    .updateMask(annualLST.mask())

    .reduceRegion({

      reducer: ee.Reducer.sum(),

      geometry: geom,

      scale: TARGET_SCALE,

      crs: TARGET_CRS,

      maxPixels: 1e13,

      tileScale: 4

    });

  var validAreaM2 = getSafeNumber(

    validAreaDict,

    'valid_area_m2'

  );

  var validAreaKm2 = validAreaM2.divide(1e6);

  var validCoverage = validAreaM2

    .divide(aoiAreaM2)

    .multiply(100);

  var validPixels = getSafeNumber(

    stats,

    'LST_C_count'

  );

  var observationStats = observationDays.reduceRegion({

    reducer: ee.Reducer.mean(),

    geometry: geom,

    scale: TARGET_SCALE,

    crs: TARGET_CRS,

    maxPixels: 1e13,

    tileScale: 4

  });

  var meanValidDays = getSafeNumber(

    observationStats,

    'VALID_OBS_DAYS'

  );

  var status = ee.String(

    ee.Algorithms.If(

      numberOfDates.eq(0),

      'NO_VALID_ACQUISITION_DATES',

      ee.Algorithms.If(

        validPixels.eq(0),

        'NO_VALID_LST_PIXELS',

        ee.Algorithms.If(

          numberOfDates.eq(1),

          'SINGLE_DATE_REVIEW',

          'MULTI_DATE_REVIEW_COVERAGE'

        )

      )

    )

  );

  var l5Count = l5.processed.size();

  var l7Count = l7.processed.size();

  var l8Count = l8.processed.size();

  var l9Count = l9.processed.size();

  var summary = ee.Feature(null, {

    year: year,

    season: 'Spring_PreMonsoon',

    window_start: startDate.format('YYYY-MM-dd'),

    window_end: ee.Date.fromYMD(
      year, END_MONTH, 1
    ).advance(-1, 'day').format('YYYY-MM-dd'),

    method: 'Daily_Mosaic_Pixelwise_Median',

    dataset: 'Landsat_Collection_2_Level_2_ST',

    processing_level: 'L2SP',

    cloud_threshold_percent: CLOUD_LIMIT,

    analysis_resolution_m: TARGET_SCALE,

    analysis_crs: TARGET_CRS,

    L5_scenes: l5Count,

    L7_scenes: l7Count,

    L8_scenes: l8Count,

    L9_scenes: l9Count,

    total_accepted_scenes: totalScenes,

    unique_acquisition_dates: numberOfDates,

    acquisition_dates: uniqueDates.join(';'),

    mean_LST_C: getSafeNumber(
      stats, 'LST_C_mean'
    ),

    median_LST_C: getSafeNumber(
      stats, 'LST_C_median'
    ),

    min_LST_C: getSafeNumber(
      stats, 'LST_C_min'
    ),

    max_LST_C: getSafeNumber(
      stats, 'LST_C_max'
    ),

    SD_LST_C: getSafeNumber(
      stats, 'LST_C_stdDev'
    ),

    valid_pixel_count: validPixels,

    valid_area_km2: validAreaKm2,

    valid_area_percent: validCoverage,

    mean_valid_observation_days: meanValidDays,

    AOI_area_km2: aoiAreaKm2,

    status: status

  });

  summaryFeatures.push(summary);

  var exportStack = annualLST

    .rename('LST_C')

    .addBands(

      observationDays.rename(
        'VALID_OBS_DAYS'
      )

    );

  annualImages[year] = exportStack;

  print('========================================');

  print('ANNUAL LST YEAR:', year);

  print('L5 scenes:', l5Count);

  print('L7 scenes:', l7Count);

  print('L8 scenes:', l8Count);

  print('L9 scenes:', l9Count);

  print('Total accepted scenes:', totalScenes);

  print('Unique acquisition dates:', numberOfDates);

  print('Acquisition dates:', uniqueDates);

  print('Annual LST statistics:', summary);

  print('========================================');

}

var summaryFC = ee.FeatureCollection(

  summaryFeatures

).sort('year');

var sceneAuditFC = ee.FeatureCollection(

  sceneAuditParts

).flatten();

var dailyAuditFC = ee.FeatureCollection(

  dailyAuditParts

).flatten();

print('========================================');

print('KERANIGANJ FINAL 31-YEAR LST AUDIT');

print('AOI:', aoi);

print('AOI area (km2):', aoiAreaKm2);

print('Expected years:', 31);

print('Actual summary records:', summaryFC.size());

print('========================================');

print('ANNUAL SUMMARY TABLE:', summaryFC);

print('SCENE INVENTORY:', sceneAuditFC);

print('DAILY MOSAIC INVENTORY:', dailyAuditFC);

print(

  'WARNING: YEARS WITH NO ACCEPTED SCENES:',

  summaryFC.filter(

    ee.Filter.eq(
      'total_accepted_scenes', 0
    )

  )

);

print(

  'WARNING: YEARS WITHOUT VALID LST PIXELS:',

  summaryFC.filter(

    ee.Filter.eq(
      'valid_pixel_count', 0
    )

  )

);

print(

  'REVIEW: SINGLE-DATE YEARS:',

  summaryFC.filter(

    ee.Filter.eq(
      'status', 'SINGLE_DATE_REVIEW'
    )

  )

);

print(

  'YEAR-WISE COVERAGE AND OBSERVATIONS:',

  summaryFC.select([

    'year',

    'total_accepted_scenes',

    'unique_acquisition_dates',

    'mean_LST_C',

    'median_LST_C',

    'valid_area_percent',

    'mean_valid_observation_days',

    'status'

  ])

);

Map.centerObject(aoi, 10);

Map.addLayer(

  aoi.style({

    color: 'FFFFFF',

    fillColor: '00000000',

    width: 2

  }),

  {},

  'Keraniganj Boundary'

);

Map.addLayer(

  annualImages[2025].select('LST_C'),

  {

    min: 15,

    max: 45,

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

  'Spring LST 2025 (120 m)'

);

if (EXPORT_CSV) {

  Export.table.toDrive({

    collection: summaryFC,

    description:
      'Keraniganj_LST_Annual_Summary_1995_2025',

    folder: DRIVE_FOLDER,

    fileNamePrefix:
      'Keraniganj_LST_Annual_Summary_1995_2025',

    fileFormat: 'CSV'

  });

  Export.table.toDrive({

    collection: sceneAuditFC,

    description:
      'Keraniganj_LST_Scene_Inventory_1995_2025',

    folder: DRIVE_FOLDER,

    fileNamePrefix:
      'Keraniganj_LST_Scene_Inventory_1995_2025',

    fileFormat: 'CSV'

  });

  Export.table.toDrive({

    collection: dailyAuditFC,

    description:
      'Keraniganj_LST_Daily_Inventory_1995_2025',

    folder: DRIVE_FOLDER,

    fileNamePrefix:
      'Keraniganj_LST_Daily_Inventory_1995_2025',

    fileFormat: 'CSV'

  });

}

if (EXPORT_IMAGES) {

  summaryFC.evaluate(function(result) {

    if (!result || !result.features) {

      print(
        'ERROR: Cannot evaluate annual summary.'
      );

      return;

    }

    var exportedCount = 0;

    var skippedCount = 0;

    result.features.forEach(function(feature) {

      var properties = feature.properties;

      var year = Number(properties.year);

      var pixelCount = Number(

        properties.valid_pixel_count || 0

      );

      var sceneCount = Number(

        properties.total_accepted_scenes || 0

      );

      if (pixelCount <= 0 || sceneCount <= 0) {

        skippedCount++;

        print(

          'TIFF SKIPPED:',

          year,

          properties.status

        );

        return;

      }

      var outputImage = annualImages[year]

        .unmask(-9999, false)

        .clip(geom);

      Export.image.toDrive({

        image: outputImage,

        description:

          'Keraniganj_Spring_LST_' + year,

        folder: DRIVE_FOLDER,

        fileNamePrefix:

          'Keraniganj_Spring_LST_' + year,

        region: geom,

        crs: TARGET_CRS,

        scale: TARGET_SCALE,

        maxPixels: 1e13,

        fileFormat: 'GeoTIFF',

        formatOptions: {

          cloudOptimized: true,

          noData: -9999

        }

      });

      exportedCount++;

    });

    print('========================================');

    print('EXPORT TASK CREATION COMPLETED');

    print('Expected annual TIFFs:', 31);

    print('Valid TIFF tasks:', exportedCount);

    print('Skipped years:', skippedCount);

    print('CSV files:', EXPORT_CSV ? 3 : 0);

    print('Folder:', DRIVE_FOLDER);

    print('========================================');

  });

}

var exportYears = [1995, 2005, 2015, 2025];

var folderName =
  'LST_Keraniganj_Spring_MarMay_1995_2025';

exportYears.forEach(function(year) {

  var image = annualImages[year];

  Export.image.toDrive({

    image: image.select('LST_C')
      .unmask(-9999, false)
      .clip(geom),

    description: 'Keraniganj_LST_' + year,

    folder: folderName,

    fileNamePrefix: 'Keraniganj_LST_' + year,

    region: geom,

    crs: TARGET_CRS,

    scale: TARGET_SCALE,

    maxPixels: 1e13,

    fileFormat: 'GeoTIFF',

    formatOptions: {
      cloudOptimized: true,
      noData: -9999
    }

  });

});

print('TIFF export tasks created:', exportYears);
print('Total TIFF files: 4');
print('Export folder:', folderName);

var TIFF_EXPORT_FOLDER =
  '2026-12-22_Keraniganj_LST_TIFF';

var TIFF_NODATA = -9999;

var TIFF_BANDS = [
  'LST_C',
  'VALID_OBS_DAYS'
];

var exportedYears = [];
var skippedYears = [];

for (var year = START_YEAR; year <= END_YEAR; year++) {

  var annualStack = annualImages[year];

  if (annualStack === undefined) {
    skippedYears.push(year);
    print('TIFF SKIPPED - Missing image:', year);
    continue;
  }

  var outputImage = annualStack
    .select(TIFF_BANDS)
    .toFloat()
    .unmask(TIFF_NODATA, false)
    .clip(geom);

  Export.image.toDrive({

    image: outputImage,

    description:
      'Keraniganj_Spring_LST_' + year,

    folder: TIFF_EXPORT_FOLDER,

    fileNamePrefix:
      'Keraniganj_Spring_LST_' + year,

    region: geom,

    crs: TARGET_CRS,

    scale: TARGET_SCALE,

    maxPixels: 1e13,

    fileFormat: 'GeoTIFF',

    formatOptions: {
      cloudOptimized: true,
      noData: TIFF_NODATA
    }

  });

  exportedYears.push(year);

}

print('================================');
print('ANNUAL TIFF EXPORT TASKS');
print('Expected years:', 31);
print('Created tasks:', exportedYears.length);
print('Exported year list:', exportedYears);
print('Skipped years:', skippedYears);
print('Drive folder:', TIFF_EXPORT_FOLDER);
print('Bands:', TIFF_BANDS);
print('Resolution:', TARGET_SCALE);
print('CRS:', TARGET_CRS);
print('================================');
