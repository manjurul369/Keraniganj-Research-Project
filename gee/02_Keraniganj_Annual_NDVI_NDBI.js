var aoi = ee.FeatureCollection(
  'projects/ee-anindo046/assets/Keraniganj'
);

var aoiGeom = aoi.geometry();

var START_YEAR = 1995;
var END_YEAR = 2025;

// March-May, the same season as LST. END_MONTH is included.
var START_MONTH = 3;
var END_MONTH = 5;

var SCALE = 30;
var CRS = 'EPSG:32646';
var TILE_SCALE = 8;
var MAX_PIXELS = 1e13;

var APPLY_ROY_HARMONIZATION = true;

var SR_SCALE = 0.0000275;
var SR_OFFSET = -0.2;

var SR_DN_MIN = 7273;
var SR_DN_MAX = 43636;

var EXPORT_FOLDER = '2026-12-23';

var RUN_TAG = 'MAR_MAY_' + (APPLY_ROY_HARMONIZATION ?
  'ROY_ON' : 'ROY_OFF');

var FILE_NAME =
  'Keraniganj_Annual_NDVI_NDBI_1995_2025_' + RUN_TAG;

var ROY = {
  red:   {slope: 0.9372, intercept: 0.0123},
  nir:   {slope: 0.8339, intercept: 0.0448},
  swir1: {slope: 0.8639, intercept: 0.0306}
};

Map.centerObject(aoi, 10);
Map.addLayer(aoi, {color: 'yellow'}, 'Keraniganj AOI', false);

var EMPTY = ee.Image.constant([0, 0])
  .toFloat()
  .rename(['NDVI', 'NDBI'])
  .updateMask(ee.Image.constant(0));

function calculateIndices(image, red, nir, swir1) {

  var ndviDen = nir.add(red);
  var ndbiDen = swir1.add(nir);

  var ndvi = nir.subtract(red)
    .divide(ndviDen)
    .updateMask(ndviDen.abs().gt(1e-6))
    .rename('NDVI');

  var ndbi = swir1.subtract(nir)
    .divide(ndbiDen)
    .updateMask(ndbiDen.abs().gt(1e-6))
    .rename('NDBI');

  ndvi = ndvi.updateMask(
    ndvi.gte(-1).and(ndvi.lte(1))
  );

  ndbi = ndbi.updateMask(
    ndbi.gte(-1).and(ndbi.lte(1))
  );

  return ee.Image.cat([ndvi, ndbi])
    .copyProperties(image, [
      'system:time_start',
      'system:index'
    ]);
}

function validSrDnMask(rawSr) {

  return rawSr.select('RED')
    .gte(SR_DN_MIN)
    .and(rawSr.select('RED').lte(SR_DN_MAX))

    .and(rawSr.select('NIR')
      .gte(SR_DN_MIN))
    .and(rawSr.select('NIR')
      .lte(SR_DN_MAX))

    .and(rawSr.select('SWIR1')
      .gte(SR_DN_MIN))
    .and(rawSr.select('SWIR1')
      .lte(SR_DN_MAX));
}

function processL57(image) {

  var qa = image.select('QA_PIXEL');

  var qaMask = qa.bitwiseAnd(1 << 0).eq(0)
    .and(qa.bitwiseAnd(1 << 1).eq(0))
    .and(qa.bitwiseAnd(1 << 3).eq(0))
    .and(qa.bitwiseAnd(1 << 4).eq(0))
    .and(qa.bitwiseAnd(1 << 5).eq(0));

  var satMask = image.select('QA_RADSAT')
    .bitwiseAnd(
      (1 << 2) |
      (1 << 3) |
      (1 << 4) |
      (1 << 9)
    )
    .eq(0);

  var rawSr = image.select(
    ['SR_B3', 'SR_B4', 'SR_B5'],
    ['RED', 'NIR', 'SWIR1']
  );

  var reflectance = rawSr
    .multiply(SR_SCALE)
    .add(SR_OFFSET)
    .updateMask(
      qaMask.and(satMask).and(validSrDnMask(rawSr))
    );

  return calculateIndices(
    image,
    reflectance.select('RED'),
    reflectance.select('NIR'),
    reflectance.select('SWIR1')
  );
}

function processL8(image) {

  var qa = image.select('QA_PIXEL');

  var qaMask = qa.bitwiseAnd(1 << 0).eq(0)
    .and(qa.bitwiseAnd(1 << 1).eq(0))
    .and(qa.bitwiseAnd(1 << 2).eq(0))
    .and(qa.bitwiseAnd(1 << 3).eq(0))
    .and(qa.bitwiseAnd(1 << 4).eq(0))
    .and(qa.bitwiseAnd(1 << 5).eq(0));

  var satMask = image.select('QA_RADSAT')
    .bitwiseAnd(
      (1 << 3) |
      (1 << 4) |
      (1 << 5) |
      (1 << 11)
    )
    .eq(0);

  var rawSr = image.select(
    ['SR_B4', 'SR_B5', 'SR_B6'],
    ['RED', 'NIR', 'SWIR1']
  );

  var reflectance = rawSr
    .multiply(SR_SCALE)
    .add(SR_OFFSET)
    .updateMask(
      qaMask.and(satMask).and(validSrDnMask(rawSr))
    );

  var red = reflectance.select('RED');
  var nir = reflectance.select('NIR');
  var swir1 = reflectance.select('SWIR1');

  if (APPLY_ROY_HARMONIZATION) {

    red = red.multiply(ROY.red.slope)
      .add(ROY.red.intercept);

    nir = nir.multiply(ROY.nir.slope)
      .add(ROY.nir.intercept);

    swir1 = swir1.multiply(ROY.swir1.slope)
      .add(ROY.swir1.intercept);
  }

  return calculateIndices(image, red, nir, swir1);
}

function getRawCollection(collectionId, startDate, endDate) {

  return ee.ImageCollection(collectionId)
    .filterBounds(aoiGeom)
    .filterDate(startDate, endDate);
}

function makeCandidate(
  key,
  collectionId,
  sensor,
  tier,
  processor,
  startDate,
  endDate
) {

  var raw = getRawCollection(
    collectionId,
    startDate,
    endDate
  );

  var indexed = raw.map(function(image) {

    return processor(image)
      .set('sensor', sensor)
      .set('data_tier', tier)
      .set('source_collection', collectionId);

  });

  return {
    key: key,
    collectionId: collectionId,
    sensor: sensor,
    tier: tier,
    collection: indexed,
    rawSceneCount: raw.size()
  };
}

function getCandidateStats(candidates) {

  var diagnosticBands = [];

  candidates.forEach(function(candidate) {

    var safe = candidate.collection
      .merge(ee.ImageCollection([EMPTY]));

    var obs = safe.select('NDVI')
      .count()
      .unmask(0, false)
      .rename(candidate.key + '_obs');

    var valid = obs.gt(0)
      .toFloat()
      .rename(candidate.key + '_valid');

    diagnosticBands.push(obs);
    diagnosticBands.push(valid);

  });

  return ee.Dictionary(
    ee.Image.cat(diagnosticBands).reduceRegion({

      reducer: ee.Reducer.mean(),

      geometry: aoiGeom,
      scale: SCALE,
      crs: CRS,

      maxPixels: MAX_PIXELS,
      tileScale: TILE_SCALE

    })
  );
}

function chooseCandidate(candidates, candidateStats) {

  var last = candidates.length - 1;

  var chosenCollection =
    ee.ImageCollection(candidates[last].collection);

  var chosenSensor =
    ee.String(candidates[last].sensor);

  var chosenTier =
    ee.String(candidates[last].tier);

  var chosenSource =
    ee.String(candidates[last].collectionId);

  var chosenRawCount =
    ee.Number(candidates[last].rawSceneCount);

  var chosenValidAreaPct =
    ee.Number(
      candidateStats.get(
        candidates[last].key + '_valid', 0
      )
    ).multiply(100);

  var chosenMeanObs =
    ee.Number(
      candidateStats.get(
        candidates[last].key + '_obs', 0
      )
    );

  var anyValid = ee.Number(0);

  for (var i = last; i >= 0; i--) {

    var candidateValidPct = ee.Number(
      candidateStats.get(
        candidates[i].key + '_valid', 0
      )
    );

    var useThis = candidateValidPct.gt(0);

    anyValid = anyValid.max(
      ee.Number(ee.Algorithms.If(useThis, 1, 0))
    );

    chosenCollection = ee.ImageCollection(
      ee.Algorithms.If(
        useThis,
        candidates[i].collection,
        chosenCollection
      )
    );

    chosenSensor = ee.String(
      ee.Algorithms.If(
        useThis,
        candidates[i].sensor,
        chosenSensor
      )
    );

    chosenTier = ee.String(
      ee.Algorithms.If(
        useThis,
        candidates[i].tier,
        chosenTier
      )
    );

    chosenSource = ee.String(
      ee.Algorithms.If(
        useThis,
        candidates[i].collectionId,
        chosenSource
      )
    );

    chosenRawCount = ee.Number(
      ee.Algorithms.If(
        useThis,
        candidates[i].rawSceneCount,
        chosenRawCount
      )
    );

    chosenValidAreaPct = ee.Number(
      ee.Algorithms.If(
        useThis,
        candidateValidPct.multiply(100),
        chosenValidAreaPct
      )
    );

    chosenMeanObs = ee.Number(
      ee.Algorithms.If(
        useThis,
        candidateStats.get(
          candidates[i].key + '_obs', 0
        ),
        chosenMeanObs
      )
    );
  }

  var hasValid = anyValid.eq(1);

  var safeCollection = ee.ImageCollection(
    ee.Algorithms.If(
      hasValid,
      chosenCollection,
      ee.ImageCollection([EMPTY])
    )
  );

  return {

    collection: safeCollection,

    sensor: ee.String(
      ee.Algorithms.If(
        hasValid,
        chosenSensor,
        'No valid source'
      )
    ),

    tier: ee.String(
      ee.Algorithms.If(
        hasValid,
        chosenTier,
        'None'
      )
    ),

    source: ee.String(
      ee.Algorithms.If(
        hasValid,
        chosenSource,
        'NONE'
      )
    ),

    rawSceneCount: ee.Number(
      ee.Algorithms.If(
        hasValid,
        chosenRawCount,
        0
      )
    ),

    validAreaPct: ee.Number(
      ee.Algorithms.If(
        hasValid,
        chosenValidAreaPct,
        0
      )
    ),

    meanObs: ee.Number(
      ee.Algorithms.If(
        hasValid,
        chosenMeanObs,
        0
      )
    ),

    hasValid: hasValid

  };
}

function candidateCount(candidates, key) {

  var count = ee.Number(0);

  candidates.forEach(function(candidate) {

    if (candidate.key === key) {
      count = ee.Number(candidate.rawSceneCount);
    }

  });

  return count;
}

function buildCandidates(year, startDate, endDate) {

  if (year <= 2011) {

    return [

      makeCandidate(
        'L5_T1',
        'LANDSAT/LT05/C02/T1_L2',
        'Landsat 5 TM',
        'Tier 1',
        processL57,
        startDate,
        endDate
      ),

      makeCandidate(
        'L7_T1',
        'LANDSAT/LE07/C02/T1_L2',
        'Landsat 7 ETM+',
        'Tier 1',
        processL57,
        startDate,
        endDate
      ),

      makeCandidate(
        'L5_T2',
        'LANDSAT/LT05/C02/T2_L2',
        'Landsat 5 TM',
        'Tier 2',
        processL57,
        startDate,
        endDate
      ),

      makeCandidate(
        'L7_T2',
        'LANDSAT/LE07/C02/T2_L2',
        'Landsat 7 ETM+',
        'Tier 2',
        processL57,
        startDate,
        endDate
      )

    ];
  }

  if (year === 2012) {

    return [

      makeCandidate(
        'L7_T1',
        'LANDSAT/LE07/C02/T1_L2',
        'Landsat 7 ETM+',
        'Tier 1',
        processL57,
        startDate,
        endDate
      ),

      makeCandidate(
        'L5_T1',
        'LANDSAT/LT05/C02/T1_L2',
        'Landsat 5 TM',
        'Tier 1',
        processL57,
        startDate,
        endDate
      ),

      makeCandidate(
        'L7_T2',
        'LANDSAT/LE07/C02/T2_L2',
        'Landsat 7 ETM+',
        'Tier 2',
        processL57,
        startDate,
        endDate
      ),

      makeCandidate(
        'L5_T2',
        'LANDSAT/LT05/C02/T2_L2',
        'Landsat 5 TM',
        'Tier 2',
        processL57,
        startDate,
        endDate
      )

    ];
  }

  return [

    makeCandidate(
      'L8_T1',
      'LANDSAT/LC08/C02/T1_L2',
      'Landsat 8 OLI',
      'Tier 1',
      processL8,
      startDate,
      endDate
    ),

    makeCandidate(
      'L8_T2',
      'LANDSAT/LC08/C02/T2_L2',
      'Landsat 8 OLI',
      'Tier 2',
      processL8,
      startDate,
      endDate
    )

  ];
}

function createAnnualFeature(year, candidates, candidateStats) {

  var selection = chooseCandidate(
    candidates,
    candidateStats
  );

  var safeCollection = selection.collection
    .merge(ee.ImageCollection([EMPTY]));

  var annualMedian = safeCollection.median();

  var ndviObs = safeCollection.select('NDVI')
    .count()
    .unmask(0, false)
    .rename('NDVI_obs');

  var ndbiObs = safeCollection.select('NDBI')
    .count()
    .unmask(0, false)
    .rename('NDBI_obs');

  var ndviValid = ndviObs.gt(0)
    .toFloat()
    .rename('NDVI_valid');

  var ndbiValid = ndbiObs.gt(0)
    .toFloat()
    .rename('NDBI_valid');

  var summaryImage = annualMedian
    .addBands(ndviObs)
    .addBands(ndbiObs)
    .addBands(ndviValid)
    .addBands(ndbiValid);

  var summaryReducer = ee.Reducer.mean()
    .combine(ee.Reducer.stdDev(), '', true)
    .combine(ee.Reducer.minMax(), '', true);

  var summaryStats = ee.Dictionary(
    summaryImage.reduceRegion({

      reducer: summaryReducer,

      geometry: aoiGeom,
      scale: SCALE,
      crs: CRS,

      maxPixels: MAX_PIXELS,
      tileScale: TILE_SCALE

    })
  );

  var harmonizationText = year >= 2013

    ? (
        APPLY_ROY_HARMONIZATION

        ? 'OLI red/NIR/SWIR1 transformed to ETM+-equivalent using Roy et al. (2016) Table 2 OLS'

        : 'Native OLI reflectance; Roy harmonization disabled'
      )

    : 'Native Landsat C2 LEDAPS SR; no additional TM-to-ETM+ transformation';

  var status = ee.String(
    ee.Algorithms.If(

      selection.hasValid,

      'Valid post-QA observations available',

      'NO VALID POST-QA OBSERVATIONS: inspect source diagnostics'

    )
  );

  var properties = {

    year: year,

    sensor: selection.sensor,

    data_tier: selection.tier,

    source_collection: selection.source,

    source_scene_count: selection.rawSceneCount,

    source_valid_area_pct: selection.validAreaPct,

    source_mean_obs_per_pixel: selection.meanObs,

    selection_status: status,

    harmonization: harmonizationText,

    composite: 'March-May pixel-wise median of scene-level indices',

    window_months: START_MONTH + '-' + END_MONTH,

    NDVI_obs_mean: ee.Number(
      summaryStats.get('NDVI_obs_mean', 0)
    ),

    NDBI_obs_mean: ee.Number(
      summaryStats.get('NDBI_obs_mean', 0)
    ),

    NDVI_valid_area_pct: ee.Number(
      summaryStats.get('NDVI_valid_mean', 0)
    ).multiply(100),

    NDBI_valid_area_pct: ee.Number(
      summaryStats.get('NDBI_valid_mean', 0)
    ).multiply(100),

    L5_T1_scene_count: candidateCount(candidates, 'L5_T1'),

    L7_T1_scene_count: candidateCount(candidates, 'L7_T1'),

    L5_T2_scene_count: candidateCount(candidates, 'L5_T2'),

    L7_T2_scene_count: candidateCount(candidates, 'L7_T2'),

    L8_T1_scene_count: candidateCount(candidates, 'L8_T1'),

    L8_T2_scene_count: candidateCount(candidates, 'L8_T2')

  };

  return ee.Feature(null, summaryStats)
    .set(properties);
}

function exportAnnualRasters(year, candidates, candidateStats) {

  var selection = chooseCandidate(
    candidates,
    candidateStats
  );

  var safeCollection = selection.collection
    .merge(ee.ImageCollection([EMPTY]));

  var annualMedian = safeCollection.median();

  var annualNDVI = annualMedian
    .select('NDVI')
    .clip(aoiGeom)
    .toFloat();

  var annualNDBI = annualMedian
    .select('NDBI')
    .clip(aoiGeom)
    .toFloat();

  var ndviName =
    'Keraniganj_NDVI_' + year + '_' + RUN_TAG;

  Export.image.toDrive({

    image: annualNDVI,

    description: ndviName,

    folder: EXPORT_FOLDER,

    fileNamePrefix: ndviName,

    region: aoiGeom,

    scale: SCALE,

    crs: CRS,

    maxPixels: MAX_PIXELS,

    fileFormat: 'GeoTIFF'

  });

  var ndbiName =
    'Keraniganj_NDBI_' + year + '_' + RUN_TAG;

  Export.image.toDrive({

    image: annualNDBI,

    description: ndbiName,

    folder: EXPORT_FOLDER,

    fileNamePrefix: ndbiName,

    region: aoiGeom,

    scale: SCALE,

    crs: CRS,

    maxPixels: MAX_PIXELS,

    fileFormat: 'GeoTIFF'

  });

  print(
    'Separate NDVI and NDBI GeoTIFF export tasks created for:',
    year
  );
}

var annualFeatures = [];

var candidatesByYear = {};

var candidateStatsByYear = {};

for (var y = START_YEAR; y <= END_YEAR; y++) {

  var startDate = ee.Date.fromYMD(
    y,
    START_MONTH,
    1
  );

  var endDate = ee.Date.fromYMD(
    y,
    END_MONTH,
    1
  ).advance(1, 'month');

  var candidates = buildCandidates(
    y,
    startDate,
    endDate
  );

  var candidateStats = getCandidateStats(
    candidates
  );

  candidatesByYear[y] = candidates;

  candidateStatsByYear[y] = candidateStats;

  annualFeatures.push(
    createAnnualFeature(
      y,
      candidates,
      candidateStats
    )
  );

  exportAnnualRasters(
    y,
    candidates,
    candidateStats
  );

}

var annualTable = ee.FeatureCollection(
  annualFeatures
).sort('year');

var sampleYears = [
  1995,
  2000,
  2002,
  2005,
  2010,
  2012,
  2015,
  2020,
  2025
];

var sampleOutput = annualTable

  .filter(
    ee.Filter.inList('year', sampleYears)
  )

  .select([

    'year',
    'sensor',
    'data_tier',
    'source_collection',
    'source_scene_count',
    'source_valid_area_pct',
    'selection_status',

    'NDVI_mean',
    'NDVI_stdDev',
    'NDVI_min',
    'NDVI_max',

    'NDBI_mean',
    'NDBI_stdDev',
    'NDBI_min',
    'NDBI_max',

    'NDVI_obs_mean',
    'NDBI_obs_mean',

    'NDVI_valid_area_pct',
    'NDBI_valid_area_pct'

  ]);

print(
  'SAMPLE ANNUAL RESULTS | SELECTED YEARS',
  sampleOutput
);

var candidates2002 = candidatesByYear[2002];

var stats2002 = candidateStatsByYear[2002];

var diagnostic2002 = candidates2002.map(
  function(candidate) {

    var validPct = ee.Number(
      stats2002.get(
        candidate.key + '_valid',
        0
      )
    ).multiply(100);

    return ee.Feature(null, {

      year: 2002,

      source_key: candidate.key,

      sensor: candidate.sensor,

      data_tier: candidate.tier,

      collection_id: candidate.collectionId,

      raw_scene_count: candidate.rawSceneCount,

      post_QA_valid_area_pct: validPct,

      mean_valid_observations_per_pixel: ee.Number(
        stats2002.get(
          candidate.key + '_obs',
          0
        )
      ),

      has_any_valid_pixel: ee.Number(
        ee.Algorithms.If(
          validPct.gt(0),
          1,
          0
        )
      )

    });

  }
);

print(
  '2002 SOURCE DIAGNOSTICS | ALL CANDIDATES',
  ee.FeatureCollection(diagnostic2002)
);

Export.table.toDrive({

  collection: annualTable,

  description: FILE_NAME,

  folder: EXPORT_FOLDER,

  fileNamePrefix: FILE_NAME,

  fileFormat: 'CSV',

  selectors: [

    'year',
    'sensor',
    'data_tier',
    'source_collection',
    'source_scene_count',

    'source_valid_area_pct',
    'source_mean_obs_per_pixel',
    'selection_status',

    'harmonization',
    'composite',
    'window_months',

    'L5_T1_scene_count',
    'L7_T1_scene_count',
    'L5_T2_scene_count',
    'L7_T2_scene_count',
    'L8_T1_scene_count',
    'L8_T2_scene_count',

    'NDVI_mean',
    'NDVI_stdDev',
    'NDVI_min',
    'NDVI_max',

    'NDBI_mean',
    'NDBI_stdDev',
    'NDBI_min',
    'NDBI_max',

    'NDVI_obs_mean',
    'NDBI_obs_mean',

    'NDVI_valid_area_pct',
    'NDBI_valid_area_pct'

  ]

});

print(
  'CSV export task created: ' +
  START_YEAR + '–' + END_YEAR
);

print('Export run: ' + RUN_TAG);
