                                                                                  

var aoi = ee.FeatureCollection(
  'projects/ee-anindo046/assets/Keraniganj'
);

var trainingAsset1995 =
  'projects/ee-anindo046/assets/Keraniganj_LULC_Training_Geometries_1995';

var trainingAsset2005 =
  'projects/ee-anindo046/assets/Keraniganj_LULC_Training_Geometries_2005';

var trainingAsset2015 =
  'projects/ee-anindo046/assets/Keraniganj_LULC_Training_Geometries_2015';

var trainingAsset2025 =
  'projects/ee-anindo046/assets/Keraniganj_LULC_Training_Geometries';

Map.centerObject(
  aoi,
  12
);

var classNames = [
  'Waterbody',
  'Built-up Land',
  'Agricultural land/normal vegetation',
  'Vegetation',
  'Bare Soil'
];

var lulcPalette = [
  '#4169E1',
  '#E4002B',
  '#90EE90',
  '#006400',
  '#FFFF00'
];

var rfTrees = 300;
var rfMinLeaf = 1;
var rfBagFraction = 0.7;
var rfSeed = 42;

function maskLandsat57(image) {

  var qa =
    image.select('QA_PIXEL');

  var qaMask =
    qa.bitwiseAnd(1 << 0).eq(0)
      .and(
        qa.bitwiseAnd(1 << 1).eq(0)
      )
      .and(
        qa.bitwiseAnd(1 << 2).eq(0)
      )
      .and(
        qa.bitwiseAnd(1 << 3).eq(0)
      )
      .and(
        qa.bitwiseAnd(1 << 4).eq(0)
      )
      .and(
        qa.bitwiseAnd(1 << 5).eq(0)
      );

  var saturationMask =
    image
      .select('QA_RADSAT')
      .eq(0);

  var optical =
    image.select([
      'SR_B1',
      'SR_B2',
      'SR_B3',
      'SR_B4',
      'SR_B5',
      'SR_B7'
    ])
    .multiply(0.0000275)
    .add(-0.2)
    .rename([
      'BLUE',
      'GREEN',
      'RED',
      'NIR',
      'SWIR1',
      'SWIR2'
    ]);

  return optical
    .updateMask(qaMask)
    .updateMask(saturationMask)
    .copyProperties(
      image,
      image.propertyNames()
    );
}

function maskLandsat89(image) {

  var qa =
    image.select('QA_PIXEL');

  var qaMask =
    qa.bitwiseAnd(1 << 0).eq(0)
      .and(
        qa.bitwiseAnd(1 << 1).eq(0)
      )
      .and(
        qa.bitwiseAnd(1 << 2).eq(0)
      )
      .and(
        qa.bitwiseAnd(1 << 3).eq(0)
      )
      .and(
        qa.bitwiseAnd(1 << 4).eq(0)
      )
      .and(
        qa.bitwiseAnd(1 << 5).eq(0)
      );

  var saturationMask =
    image
      .select('QA_RADSAT')
      .eq(0);

  var optical =
    image.select([
      'SR_B2',
      'SR_B3',
      'SR_B4',
      'SR_B5',
      'SR_B6',
      'SR_B7'
    ])
    .multiply(0.0000275)
    .add(-0.2)
    .rename([
      'BLUE',
      'GREEN',
      'RED',
      'NIR',
      'SWIR1',
      'SWIR2'
    ]);

  return optical
    .updateMask(qaMask)
    .updateMask(saturationMask)
    .copyProperties(
      image,
      image.propertyNames()
    );
}

function createSpatialSplit(trainingData) {

  var bounds =
    ee.Geometry(
      aoi.geometry().bounds()
    );

  var ring =
    ee.List(
      bounds.coordinates().get(0)
    );

  var xs =
    ring.map(
      function(pt) {

        return ee.Number(
          ee.List(pt).get(0)
        );

      }
    );

  var ys =
    ring.map(
      function(pt) {

        return ee.Number(
          ee.List(pt).get(1)
        );

      }
    );

  var xmin =
    ee.Number(
      xs.reduce(
        ee.Reducer.min()
      )
    );

  var xmax =
    ee.Number(
      xs.reduce(
        ee.Reducer.max()
      )
    );

  var ymin =
    ee.Number(
      ys.reduce(
        ee.Reducer.min()
      )
    );

  var ymax =
    ee.Number(
      ys.reduce(
        ee.Reducer.max()
      )
    );

  var nCols = 5;
  var nRows = 5;

  var blockWidth =
    xmax
      .subtract(xmin)
      .divide(nCols);

  var blockHeight =
    ymax
      .subtract(ymin)
      .divide(nRows);

  var rowList =
    ee.List.sequence(
      0,
      nRows - 1
    );

  var colList =
    ee.List.sequence(
      0,
      nCols - 1
    );

  var nestedGrid =
    rowList.map(
      function(row) {

        row =
          ee.Number(row);

        return colList.map(
          function(col) {

            col =
              ee.Number(col);

            var x1 =
              xmin.add(
                col.multiply(
                  blockWidth
                )
              );

            var x2 =
              xmin.add(
                col.add(1).multiply(
                  blockWidth
                )
              );

            var y1 =
              ymin.add(
                row.multiply(
                  blockHeight
                )
              );

            var y2 =
              ymin.add(
                row.add(1).multiply(
                  blockHeight
                )
              );

            var rectangle =
              ee.Geometry.Rectangle(
                [
                  x1,
                  y1,
                  x2,
                  y2
                ],
                'EPSG:4326',
                false
              );

            var validationCondition =
              row.add(col)
                .mod(4)
                .eq(0);

            var isValidation =
              ee.Algorithms.If(
                validationCondition,
                1,
                0
              );

            var blockID =
              row.multiply(100)
                .add(col);

            return ee.Feature(
              rectangle,
              {
                'block_id':
                  blockID,

                'row':
                  row,

                'col':
                  col,

                'is_validation':
                  isValidation

              }
            );

          }
        );

      }
    );

  var spatialGrid =
    ee.FeatureCollection(
      nestedGrid.flatten()
    )
    .filterBounds(
      aoi
    );

  var validationBlocks =
    spatialGrid.filter(
      ee.Filter.eq(
        'is_validation',
        1
      )
    );

  var trainingBlocks =
    spatialGrid.filter(
      ee.Filter.eq(
        'is_validation',
        0
      )
    );

  var polygonsWithSpatialBlock =
    trainingData.map(
      function(feature) {

        var centroid =
          ee.Geometry(
            feature.geometry()
          )
          .centroid(
            1
          );

        var matchingValidationBlocks =
          validationBlocks.filterBounds(
            centroid
          );

        var validationFlag =
          ee.Algorithms.If(
            matchingValidationBlocks
              .size()
              .gt(0),
            1,
            0
          );

        return feature.set(
          'is_validation',
          validationFlag
        );

      }
    );

  var validationPolygons =
    polygonsWithSpatialBlock.filter(
      ee.Filter.eq(
        'is_validation',
        1
      )
    );

  var trainingPolygons =
    polygonsWithSpatialBlock.filter(
      ee.Filter.eq(
        'is_validation',
        0
      )
    );

  return {
    grid:
      spatialGrid,

    validationBlocks:
      validationBlocks,

    trainingBlocks:
      trainingBlocks,

    trainingPolygons:
      trainingPolygons,

    validationPolygons:
      validationPolygons
  };

}

function balancePixels(
  pixels,
  randomColumn,
  limitCount
) {

  var p0 =
    pixels
      .filter(
        ee.Filter.eq(
          'LULC',
          0
        )
      )
      .limit(
        limitCount,
        randomColumn
      );

  var p1 =
    pixels
      .filter(
        ee.Filter.eq(
          'LULC',
          1
        )
      )
      .limit(
        limitCount,
        randomColumn
      );

  var p2 =
    pixels
      .filter(
        ee.Filter.eq(
          'LULC',
          2
        )
      )
      .limit(
        limitCount,
        randomColumn
      );

  var p3 =
    pixels
      .filter(
        ee.Filter.eq(
          'LULC',
          3
        )
      )
      .limit(
        limitCount,
        randomColumn
      );

  var p4 =
    pixels
      .filter(
        ee.Filter.eq(
          'LULC',
          4
        )
      )
      .limit(
        limitCount,
        randomColumn
      );

  return p0
    .merge(p1)
    .merge(p2)
    .merge(p3)
    .merge(p4);

}

function calculateF1(
  validated,
  yearClassNames
) {

  return ee.FeatureCollection(

    ee.List.sequence(
      0,
      4
    ).map(
      function(classID) {

        classID =
          ee.Number(classID);

        var actual =
          validated
            .filter(
              ee.Filter.eq(
                'LULC',
                classID
              )
            )
            .size();

        var predicted =
          validated
            .filter(
              ee.Filter.eq(
                'classification',
                classID
              )
            )
            .size();

        var truePositive =
          validated
            .filter(

              ee.Filter.and(

                ee.Filter.eq(
                  'LULC',
                  classID
                ),

                ee.Filter.eq(
                  'classification',
                  classID
                )

              )

            )
            .size();

        var producerAccuracy =
          ee.Number(
            ee.Algorithms.If(

              actual.gt(0),

              ee.Number(
                truePositive
              ).divide(
                actual
              ),

              0

            )
          );

        var userAccuracy =
          ee.Number(
            ee.Algorithms.If(

              predicted.gt(0),

              ee.Number(
                truePositive
              ).divide(
                predicted
              ),

              0

            )
          );

        var f1Score =
          ee.Number(
            ee.Algorithms.If(

              producerAccuracy
                .add(
                  userAccuracy
                )
                .gt(0),

              producerAccuracy
                .multiply(
                  userAccuracy
                )
                .multiply(2)
                .divide(
                  producerAccuracy
                    .add(
                      userAccuracy
                    )
                ),

              0

            )
          );

        return ee.Feature(
          null,
          {

            'Class_ID':
              classID,

            'Class_Name':
              ee.List(
                yearClassNames
              ).get(
                classID
              ),

            'Actual_Pixels':
              actual,

            'Predicted_Pixels':
              predicted,

            'True_Positives':
              truePositive,

            'Producer_Accuracy':
              producerAccuracy,

            'User_Accuracy':
              userAccuracy,

            'F1_Score':
              f1Score

          }

        );

      }
    )

  );

}

function processYear(
  year,
  image,
  trainingData,
  bands,
  displayName
) {

  print(
    '=========================================='
  );

  print(
    'PROCESSING YEAR:',
    year
  );

  print(
    '=========================================='
  );

  var split =
    createSpatialSplit(
      trainingData
    );

  var trainingPolygons =
    split.trainingPolygons;

  var validationPolygons =
    split.validationPolygons;

  print(
    year + ' total reference polygons:',
    trainingData.size()
  );

  print(
    year + ' total spatial blocks:',
    split.grid.size()
  );

  print(
    year + ' validation spatial blocks:',
    split.validationBlocks.size()
  );

  print(
    year + ' training spatial blocks:',
    split.trainingBlocks.size()
  );

  print(
    year + ' training polygons:',
    trainingPolygons.size()
  );

  print(
    year + ' validation polygons:',
    validationPolygons.size()
  );

  print(
    year + ' training polygon class distribution:',
    trainingPolygons.aggregate_histogram(
      'LULC'
    )
  );

  print(
    year + ' validation polygon class distribution:',
    validationPolygons.aggregate_histogram(
      'LULC'
    )
  );

  var rawTrainingPixels =
    image
      .select(bands)
      .sampleRegions({

        collection:
          trainingPolygons,

        properties:
          ['LULC'],

        scale:
          30,

        geometries:
          false,

        tileScale:
          4

      })
      .randomColumn(
        'random_train',
        rfSeed
      );

  print(
    year + ' raw training pixels:',
    rawTrainingPixels.size()
  );

  var balancedTraining =
    balancePixels(
      rawTrainingPixels,
      'random_train',
      2000
    );

  print(
    year + ' balanced training pixels:',
    balancedTraining.size()
  );

  print(
    year + ' balanced training class distribution:',
    balancedTraining.aggregate_histogram(
      'LULC'
    )
  );

  var classifier =
    ee.Classifier.smileRandomForest({

      numberOfTrees:
        rfTrees,

      minLeafPopulation:
        rfMinLeaf,

      bagFraction:
        rfBagFraction,

      seed:
        rfSeed

    })
    .train({

      features:
        balancedTraining,

      classProperty:
        'LULC',

      inputProperties:
        bands

    });

  var classified =
    image
      .select(bands)
      .classify(
        classifier
      )
      .rename(
        'classification'
      )
      .toUint8();

  Map.addLayer(
    classified,
    {
      min: 0,
      max: 4,
      palette:
        lulcPalette
    },
    'LULC ' + year
  );

  var areaImage =
    ee.Image.pixelArea()
      .divide(1e6)
      .rename(
        'area_km2'
      )
      .addBands(
        classified
      );

  var areaResults =
    areaImage.reduceRegion({

      reducer:
        ee.Reducer.sum().group({

          groupField:
            1,

          groupName:
            'class'

        }),

      geometry:
        aoi.geometry(),

      scale:
        30,

      maxPixels:
        1e13,

      tileScale:
        4

    });

  var areaTable =
    ee.FeatureCollection(

      ee.List(
        areaResults.get(
          'groups'
        )
      ).map(
        function(item) {

          var dictionary =
            ee.Dictionary(
              item
            );

          var classID =
            ee.Number(
              dictionary.get(
                'class'
              )
            ).int();

          var area =
            ee.Number(
              dictionary.get(
                'sum'
              )
            );

          return ee.Feature(
            null,
            {

              'Year':
                year,

              'Class_ID':
                classID,

              'Class_Name':
                ee.List(
                  classNames
                ).get(
                  classID
                ),

              'Area_km2':
                area

            }

          );

        }
      )

    );

  print(
    year + ' LULC area table:',
    areaTable
  );

  var rawValidationPixels =
    image
      .select(bands)
      .sampleRegions({

        collection:
          validationPolygons,

        properties:
          ['LULC'],

        scale:
          30,

        geometries:
          false,

        tileScale:
          4

      })
      .randomColumn(
        'random_val',
        rfSeed
      );

  var validationPixels =
    balancePixels(
      rawValidationPixels,
      'random_val',
      500
    );

  print(
    year + ' final validation pixels:',
    validationPixels.size()
  );

  print(
    year + ' validation class distribution:',
    validationPixels.aggregate_histogram(
      'LULC'
    )
  );

  var validated =
    validationPixels.classify(
      classifier
    );

  var confusionMatrix =
    validated.errorMatrix(
      'LULC',
      'classification'
    );

  print(
    '------------------------------------------'
  );

  print(
    year + ' CONFUSION MATRIX:',
    confusionMatrix
  );

  print(
    year + ' OVERALL ACCURACY:',
    confusionMatrix.accuracy()
  );

  print(
    year + ' KAPPA:',
    confusionMatrix.kappa()
  );

  print(
    year + ' PRODUCER ACCURACY:',
    confusionMatrix.producersAccuracy()
  );

  print(
    year + ' USER ACCURACY:',
    confusionMatrix.consumersAccuracy()
  );

  var f1Table =
    calculateF1(
      validated,
      classNames
    );

  print(
    year + ' F1 SCORE:',
    f1Table
  );

  var explanation =
    classifier.explain();

  var importance =
    ee.Dictionary(
      explanation.get(
        'importance'
      )
    );

  print(
    year + ' RANDOM FOREST EXPLANATION:',
    explanation
  );

  print(
    year + ' BAND IMPORTANCE:',
    importance
  );

  Map.addLayer(
    split.validationBlocks,
    {
      color:
        'FF0000'
    },
    year + ' Validation Blocks'
  );

  Map.addLayer(
    trainingPolygons,
    {
      color:
        '00FF00'
    },
    year + ' Training Polygons'
  );

  Map.addLayer(
    validationPolygons,
    {
      color:
        '0000FF'
    },
    year + ' Validation Polygons'
  );

  return {

    image:
      image,

    classified:
      classified,

    areaTable:
      areaTable,

    validated:
      validated,

    confusionMatrix:
      confusionMatrix,

    f1Table:
      f1Table,

    importance:
      importance,

    trainingPolygons:
      trainingPolygons,

    validationPolygons:
      validationPolygons,

    trainingPixels:
      balancedTraining,

    validationPixels:
      validationPixels

  };

}

var landsat5_1995 =
  ee.ImageCollection(
    'LANDSAT/LT05/C02/T1_L2'
  )
  .filterBounds(
    aoi
  )
  .filterDate(
    '1995-01-01',
    '1996-01-01'
  )
  .filter(
    ee.Filter.lt(
      'CLOUD_COVER',
      10
    )
  )
  .map(
    maskLandsat57
  );

print(
  'Landsat 5 image count (1995):',
  landsat5_1995.size()
);

var image1995 =
  landsat5_1995
    .median()
    .clip(aoi);

var bands1995 = [
  'BLUE',
  'GREEN',
  'RED',
  'NIR',
  'SWIR1',
  'SWIR2'
];

var landsat5_2005 =
  ee.ImageCollection(
    'LANDSAT/LT05/C02/T1_L2'
  )
  .filterBounds(
    aoi
  )
  .filterDate(
    '2005-01-01',
    '2006-01-01'
  )
  .filter(
    ee.Filter.lt(
      'CLOUD_COVER',
      10
    )
  )
  .map(
    maskLandsat57
  );

var landsat7_2005 =
  ee.ImageCollection(
    'LANDSAT/LE07/C02/T1_L2'
  )
  .filterBounds(
    aoi
  )
  .filterDate(
    '2005-01-01',
    '2006-01-01'
  )
  .filter(
    ee.Filter.lt(
      'CLOUD_COVER',
      10
    )
  )
  .map(
    maskLandsat57
  );

print(
  'Landsat 5 image count (2005):',
  landsat5_2005.size()
);

print(
  'Landsat 7 image count (2005):',
  landsat7_2005.size()
);

var landsat57_2005 =
  landsat5_2005.merge(
    landsat7_2005
  );

print(
  'Combined Landsat 5 + 7 image count (2005):',
  landsat57_2005.size()
);

var image2005 =
  landsat57_2005
    .median()
    .clip(aoi);

var bands2005 = [
  'BLUE',
  'GREEN',
  'RED',
  'NIR',
  'SWIR1',
  'SWIR2'
];

var landsat8_2015 =
  ee.ImageCollection(
    'LANDSAT/LC08/C02/T1_L2'
  )
  .filterBounds(
    aoi
  )
  .filterDate(
    '2015-01-01',
    '2016-01-01'
  )
  .filter(
    ee.Filter.lt(
      'CLOUD_COVER',
      10
    )
  )
  .map(
    maskLandsat89
  );

print(
  'Landsat 8 image count (2015):',
  landsat8_2015.size()
);

var image2015 =
  landsat8_2015
    .median()
    .clip(aoi);

var bands2015 = [
  'BLUE',
  'GREEN',
  'RED',
  'NIR',
  'SWIR1',
  'SWIR2'
];

var landsat8_2025 =
  ee.ImageCollection(
    'LANDSAT/LC08/C02/T1_L2'
  )
  .filterBounds(
    aoi
  )
  .filterDate(
    '2025-01-01',
    '2026-01-01'
  )
  .filter(
    ee.Filter.lt(
      'CLOUD_COVER',
      10
    )
  )
  .map(
    maskLandsat89
  );

var landsat9_2025 =
  ee.ImageCollection(
    'LANDSAT/LC09/C02/T1_L2'
  )
  .filterBounds(
    aoi
  )
  .filterDate(
    '2025-01-01',
    '2026-01-01'
  )
  .filter(
    ee.Filter.lt(
      'CLOUD_COVER',
      10
    )
  )
  .map(
    maskLandsat89
  );

print(
  'Landsat 8 image count (2025):',
  landsat8_2025.size()
);

print(
  'Landsat 9 image count (2025):',
  landsat9_2025.size()
);

var landsat89_2025 =
  landsat8_2025.merge(
    landsat9_2025
  );

print(
  'Combined Landsat 8 + 9 image count (2025):',
  landsat89_2025.size()
);

var image2025 =
  landsat89_2025
    .median()
    .clip(aoi);

var bands2025 = [
  'BLUE',
  'GREEN',
  'RED',
  'NIR',
  'SWIR1',
  'SWIR2'
];

var trainData1995 =
  ee.FeatureCollection(
    trainingAsset1995
  );

var trainData2005 =
  ee.FeatureCollection(
    trainingAsset2005
  );

var trainData2015 =
  ee.FeatureCollection(
    trainingAsset2015
  );

var trainData2025 =
  ee.FeatureCollection(
    trainingAsset2025
  );

print(
  '1995 training geometry asset:',
  trainData1995
);

print(
  '2005 training geometry asset:',
  trainData2005
);

print(
  '2015 training geometry asset:',
  trainData2015
);

print(
  '2025 training geometry asset:',
  trainData2025
);

var result1995 =
  processYear(
    1995,
    image1995,
    trainData1995,
    bands1995,
    '1995'
  );

var result2005 =
  processYear(
    2005,
    image2005,
    trainData2005,
    bands2005,
    '2005'
  );

var result2015 =
  processYear(
    2015,
    image2015,
    trainData2015,
    bands2015,
    '2015'
  );

var result2025 =
  processYear(
    2025,
    image2025,
    trainData2025,
    bands2025,
    '2025'
  );

Map.addLayer(
  image1995,
  {
    bands:
      [
        'RED',
        'GREEN',
        'BLUE'
      ],
    min:
      0.02,
    max:
      0.30
  },
  'RGB 1995',
  false
);

Map.addLayer(
  image2005,
  {
    bands:
      [
        'RED',
        'GREEN',
        'BLUE'
      ],
    min:
      0.02,
    max:
      0.30
  },
  'RGB 2005',
  false
);

Map.addLayer(
  image2015,
  {
    bands:
      [
        'RED',
        'GREEN',
        'BLUE'
      ],
    min:
      0.02,
    max:
      0.30
  },
  'RGB 2015',
  false
);

Map.addLayer(
  image2025,
  {
    bands:
      [
        'RED',
        'GREEN',
        'BLUE'
      ],
    min:
      0.02,
    max:
      0.30
  },
  'RGB 2025',
  false
);

var allAreaTables =
  result1995.areaTable
    .merge(
      result2005.areaTable
    )
    .merge(
      result2015.areaTable
    )
    .merge(
      result2025.areaTable
    );

print(
  'COMBINED LULC AREA TABLE:',
  allAreaTables
);

var allF1Tables =
  result1995.f1Table
    .merge(
      result2005.f1Table
    )
    .merge(
      result2015.f1Table
    )
    .merge(
      result2025.f1Table
    );

print(
  'COMBINED F1 TABLE:',
  allF1Tables
);

var allValidationData =
  result1995.validated
    .map(function(f) {
      return f.set(
        'Year',
        1995
      );
    })
    .merge(
      result2005.validated.map(
        function(f) {
          return f.set(
            'Year',
            2005
          );
        }
      )
    )
    .merge(
      result2015.validated.map(
        function(f) {
          return f.set(
            'Year',
            2015
          );
        }
      )
    )
    .merge(
      result2025.validated.map(
        function(f) {
          return f.set(
            'Year',
            2025
          );
        }
      )
    );

print(
  'COMBINED VALIDATION DATA:',
  allValidationData
);

Export.table.toDrive({

  collection:
    allAreaTables,

  description:
    'Keraniganj_LULC_Area_1995_2005_2015_2025',

  folder:
    'GEE_Exports',

  fileNamePrefix:
    'Keraniganj_LULC_Area_1995_2005_2015_2025',

  fileFormat:
    'CSV'

});

Export.table.toDrive({

  collection:
    allF1Tables,

  description:
    'Keraniganj_LULC_F1_1995_2005_2015_2025',

  folder:
    'GEE_Exports',

  fileNamePrefix:
    'Keraniganj_LULC_F1_1995_2005_2015_2025',

  fileFormat:
    'CSV'

});

Export.table.toDrive({

  collection:
    allValidationData,

  description:
    'Keraniganj_LULC_Validation_1995_2005_2015_2025',

  folder:
    'GEE_Exports',

  fileNamePrefix:
    'Keraniganj_LULC_Validation_1995_2005_2015_2025',

  fileFormat:
    'CSV'

});

Export.image.toDrive({

  image:
    result1995.classified,

  description:
    'Keraniganj_LULC_1995_Final',

  folder:
    'GEE_Exports',

  fileNamePrefix:
    'Keraniganj_LULC_1995_Final',

  region:
    aoi.geometry(),

  scale:
    30,

  maxPixels:
    1e13

});

Export.image.toDrive({

  image:
    result2005.classified,

  description:
    'Keraniganj_LULC_2005_Final',

  folder:
    'GEE_Exports',

  fileNamePrefix:
    'Keraniganj_LULC_2005_Final',

  region:
    aoi.geometry(),

  scale:
    30,

  maxPixels:
    1e13

});

Export.image.toDrive({

  image:
    result2015.classified,

  description:
    'Keraniganj_LULC_2015_Final',

  folder:
    'GEE_Exports',

  fileNamePrefix:
    'Keraniganj_LULC_2015_Final',

  region:
    aoi.geometry(),

  scale:
    30,

  maxPixels:
    1e13

});

Export.image.toDrive({

  image:
    result2025.classified,

  description:
    'Keraniganj_LULC_2025_Final',

  folder:
    'GEE_Exports',

  fileNamePrefix:
    'Keraniganj_LULC_2025_Final',

  region:
    aoi.geometry(),

  scale:
    30,

  maxPixels:
    1e13

});

function makeMasterRow(
  recordType,
  year,
  section,
  metric,
  classID,
  className,
  value,
  unit,
  details,
  actualLULC,
  predictedLULC,
  blue,
  green,
  red,
  nir,
  swir1,
  swir2
) {

  return ee.Feature(null, {

    'Record_Type': ee.String(recordType),

    'Year': ee.String(year),

    'Section': ee.String(section),

    'Metric': ee.String(metric),

    'Class_ID': ee.String(classID),

    'Class_Name': ee.String(className),

    'Value': ee.String(value),

    'Unit': ee.String(unit),

    'Details': ee.String(details),

    'Actual_LULC': ee.String(actualLULC),

    'Predicted_LULC': ee.String(predictedLULC),

    'BLUE': ee.String(blue),

    'GREEN': ee.String(green),

    'RED': ee.String(red),

    'NIR': ee.String(nir),

    'SWIR1': ee.String(swir1),

    'SWIR2': ee.String(swir2)

  });

}

function simpleRow(
  type,
  year,
  section,
  metric,
  value,
  unit,
  details
) {

  return makeMasterRow(
    type,
    year,
    section,
    metric,
    '',
    '',
    value,
    unit,
    details,
    '',
    '',
    '',
    '',
    '',
    '',
    '',
    ''
  );

}

function numericRow(
  type,
  year,
  section,
  metric,
  value,
  unit,
  details
) {

  return simpleRow(
    type,
    year,
    section,
    metric,
    ee.Number(value).format('%.6f'),
    unit,
    details
  );

}

function countRow(
  type,
  year,
  section,
  metric,
  value,
  unit,
  details
) {

  return simpleRow(
    type,
    year,
    section,
    metric,
    ee.Number(value).format('%.0f'),
    unit,
    details
  );

}

function classRow(
  type,
  year,
  section,
  metric,
  classID,
  className,
  value,
  unit,
  details
) {

  return makeMasterRow(
    type,
    year,
    section,
    metric,
    classID,
    className,
    value,
    unit,
    details,
    '',
    '',
    '',
    '',
    '',
    '',
    '',
    ''
  );

}

var globalInfoRows = ee.FeatureCollection([

  simpleRow(
    'METADATA', 'ALL', 'Study',
    'Study_Area',
    'Keraniganj',
    '',
    'Area of interest from the supplied GEE asset'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Study',
    'AOI_Asset',
    'projects/ee-anindo046/assets/Keraniganj',
    '',
    'Earth Engine FeatureCollection'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Temporal',
    'Analysis_Years',
    '1995, 2005, 2015, 2025',
    'years',
    'Four temporal LULC classification periods'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Classifier',
    'Algorithm',
    'Random Forest',
    '',
    'Google Earth Engine smileRandomForest'
  ),

  countRow(
    'METADATA', 'ALL', 'Random Forest',
    'Number_of_Trees',
    rfTrees,
    'trees',
    'Number of decision trees'
  ),

  countRow(
    'METADATA', 'ALL', 'Random Forest',
    'Minimum_Leaf_Population',
    rfMinLeaf,
    'pixels',
    'Minimum leaf population'
  ),

  numericRow(
    'METADATA', 'ALL', 'Random Forest',
    'Bag_Fraction',
    rfBagFraction,
    'proportion',
    'Random Forest bag fraction'
  ),

  countRow(
    'METADATA', 'ALL', 'Random Forest',
    'Random_Seed',
    rfSeed,
    '',
    'Random Forest seed'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Validation',
    'Validation_Method',
    'Spatial-block holdout validation',
    '',
    'No random 70/30 training-validation split'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Validation',
    'Spatial_Grid',
    '5 x 5',
    'blocks',
    'Spatial grid generated from AOI bounding box'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Validation',
    'Validation_Block_Rule',
    '(row + column) mod 4 = 0',
    '',
    'Blocks satisfying this condition are held out'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Validation',
    'Polygon_Assignment',
    'Centroid-based',
    '',
    'Each reference polygon is assigned according to its centroid block'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Validation',
    'Random_Sampling_Role',
    'Pixel subsampling only',
    '',
    'Random sampling is performed within the previously separated polygon groups'
  ),

  countRow(
    'METADATA', 'ALL', 'Training',
    'Maximum_Training_Pixels_Per_Class',
    2000,
    'pixels',
    'Upper sampling limit per class'
  ),

  countRow(
    'METADATA', 'ALL', 'Validation',
    'Maximum_Validation_Pixels_Per_Class',
    500,
    'pixels',
    'Upper sampling limit per class'
  ),

  countRow(
    'METADATA', 'ALL', 'Image Processing',
    'Spatial_Resolution',
    30,
    'metres',
    'Landsat analysis scale'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Image Processing',
    'Composite_Method',
    'Median',
    '',
    'Annual median image composite'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Image Processing',
    'Cloud_Cover_Filter',
    'CLOUD_COVER < 10',
    'percent',
    'Applied to each source image collection'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Preprocessing',
    'QA_PIXEL_Bits_Masked',
    '0, 1, 2, 3, 4, 5',
    '',
    'Fill, dilated cloud, cirrus, cloud, cloud shadow and snow bits'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Preprocessing',
    'Saturation_Mask',
    'QA_RADSAT == 0',
    '',
    'Saturated pixels excluded'
  ),

  numericRow(
    'METADATA', 'ALL', 'Preprocessing',
    'Reflectance_Multiplier',
    0.0000275,
    '',
    'Landsat Collection 2 Level-2 scaling factor'
  ),

  numericRow(
    'METADATA', 'ALL', 'Preprocessing',
    'Reflectance_Offset',
    -0.2,
    '',
    'Landsat Collection 2 Level-2 offset'
  ),

  simpleRow(
    'METADATA', 'ALL', 'Input Features',
    'Spectral_Bands',
    'BLUE, GREEN, RED, NIR, SWIR1, SWIR2',
    '',
    'Common harmonized band names'
  )

]);

var classDefinitionRows = ee.FeatureCollection(

  ee.List.sequence(0, 4).map(function(id) {

    id = ee.Number(id);

    var className = ee.String(
      ee.List(classNames).get(id)
    );

    var palette = ee.String(
      ee.List(lulcPalette).get(id)
    );

    return classRow(
      'CLASS_DEFINITION',
      'ALL',
      'LULC_Legend',
      'Class_Definition',
      id.format('%.0f'),
      className,
      className,
      '',
      ee.String('Map colour: ').cat(palette)
    );

  })

);

var sensorRows = ee.FeatureCollection([

  simpleRow(
    'SENSOR_INFO', '1995', 'Imagery',
    'Sensor',
    'Landsat 5 TM',
    '',
    'Collection: LANDSAT/LT05/C02/T1_L2; Date window: 1995-01-01 to 1996-01-01 (end exclusive)'
  ),

  simpleRow(
    'SENSOR_INFO', '2005', 'Imagery',
    'Sensor',
    'Landsat 5 TM + Landsat 7 ETM+',
    '',
    'Collections: LANDSAT/LT05/C02/T1_L2 and LANDSAT/LE07/C02/T1_L2; Date window: 2005-01-01 to 2006-01-01 (end exclusive)'
  ),

  simpleRow(
    'SENSOR_INFO', '2015', 'Imagery',
    'Sensor',
    'Landsat 8 OLI',
    '',
    'Collection: LANDSAT/LC08/C02/T1_L2; Date window: 2015-01-01 to 2016-01-01 (end exclusive)'
  ),

  simpleRow(
    'SENSOR_INFO', '2025', 'Imagery',
    'Sensor',
    'Landsat 8 OLI + Landsat 9 OLI-2',
    '',
    'Collections: LANDSAT/LC08/C02/T1_L2 and LANDSAT/LC09/C02/T1_L2; Date window: 2025-01-01 to 2026-01-01 (end exclusive)'
  )

]);

var imageCountRows = ee.FeatureCollection([

  countRow(
    'IMAGE_COUNT', '1995', 'Imagery',
    'Landsat_5_Scenes',
    landsat5_1995.size(),
    'scenes',
    'After AOI, date and cloud-cover filtering'
  ),

  countRow(
    'IMAGE_COUNT', '2005', 'Imagery',
    'Landsat_5_Scenes',
    landsat5_2005.size(),
    'scenes',
    'After AOI, date and cloud-cover filtering'
  ),

  countRow(
    'IMAGE_COUNT', '2005', 'Imagery',
    'Landsat_7_Scenes',
    landsat7_2005.size(),
    'scenes',
    'After AOI, date and cloud-cover filtering'
  ),

  countRow(
    'IMAGE_COUNT', '2005', 'Imagery',
    'Combined_Landsat_5_7_Scenes',
    landsat57_2005.size(),
    'scenes',
    'Merged collection used for the median composite'
  ),

  countRow(
    'IMAGE_COUNT', '2015', 'Imagery',
    'Landsat_8_Scenes',
    landsat8_2015.size(),
    'scenes',
    'After AOI, date and cloud-cover filtering'
  ),

  countRow(
    'IMAGE_COUNT', '2025', 'Imagery',
    'Landsat_8_Scenes',
    landsat8_2025.size(),
    'scenes',
    'After AOI, date and cloud-cover filtering'
  ),

  countRow(
    'IMAGE_COUNT', '2025', 'Imagery',
    'Landsat_9_Scenes',
    landsat9_2025.size(),
    'scenes',
    'After AOI, date and cloud-cover filtering'
  ),

  countRow(
    'IMAGE_COUNT', '2025', 'Imagery',
    'Combined_Landsat_8_9_Scenes',
    landsat89_2025.size(),
    'scenes',
    'Merged collection used for the median composite'
  )

]);

function classDistributionRows(
  collection,
  year,
  section,
  metric,
  unit
) {

  var histogram = ee.Dictionary(
    collection.aggregate_histogram('LULC')
  );

  return ee.FeatureCollection(

    ee.List.sequence(0, 4).map(function(id) {

      id = ee.Number(id);

      var key = id.format('%.0f');

      var className = ee.String(
        ee.List(classNames).get(id)
      );

      var count = ee.Number(
        histogram.get(key, 0)
      );

      return classRow(
        'CLASS_DISTRIBUTION',
        year,
        section,
        metric,
        key,
        className,
        count.format('%.0f'),
        unit,
        'Class-wise feature count'
      );

    })

  );

}

function classMetricRows(
  table,
  year,
  metricName,
  propertyName,
  unit,
  isCount
) {

  return ee.FeatureCollection(

    table.map(function(feature) {

      var classID = ee.Number(
        feature.get('Class_ID')
      );

      var className = ee.String(
        feature.get('Class_Name')
      );

      var value = ee.Number(
        feature.get(propertyName)
      );

      var formattedValue = isCount
        ? value.format('%.0f')
        : value.format('%.6f');

      return classRow(
        'CLASS_METRIC',
        year,
        'Validation_Performance',
        metricName,
        classID.format('%.0f'),
        className,
        formattedValue,
        unit,
        'Calculated from the held-out validation samples'
      );

    })

  );

}

function buildYearRows(
  year,
  result,
  trainingGeometry
) {

  var yearText = String(year);

  var split = createSpatialSplit(trainingGeometry);

  var confusionMatrix = result.validated.errorMatrix(
    'LULC',
    'classification',
    [0, 1, 2, 3, 4]
  );

  var summaryRows = ee.FeatureCollection([

    numericRow(
      'OVERALL_METRIC',
      yearText,
      'Validation_Performance',
      'Overall_Accuracy',
      confusionMatrix.accuracy(),
      'proportion',
      'Calculated from the fixed-order confusion matrix'
    ),

    numericRow(
      'OVERALL_METRIC',
      yearText,
      'Validation_Performance',
      'Kappa',
      confusionMatrix.kappa(),
      'coefficient',
      'Calculated from the fixed-order confusion matrix'
    ),

    countRow(
      'SPATIAL_VALIDATION',
      yearText,
      'Spatial_Blocks',
      'Total_Grid_Blocks',
      split.grid.size(),
      'blocks',
      'Grid cells intersecting the AOI'
    ),

    countRow(
      'SPATIAL_VALIDATION',
      yearText,
      'Spatial_Blocks',
      'Training_Blocks',
      split.trainingBlocks.size(),
      'blocks',
      'Blocks not selected for validation'
    ),

    countRow(
      'SPATIAL_VALIDATION',
      yearText,
      'Spatial_Blocks',
      'Validation_Blocks',
      split.validationBlocks.size(),
      'blocks',
      'Blocks satisfying (row + column) mod 4 = 0'
    ),

    countRow(
      'SAMPLE_COUNT',
      yearText,
      'Training',
      'Training_Polygons',
      result.trainingPolygons.size(),
      'polygons',
      'Reference polygons assigned to training blocks'
    ),

    countRow(
      'SAMPLE_COUNT',
      yearText,
      'Validation',
      'Validation_Polygons',
      result.validationPolygons.size(),
      'polygons',
      'Reference polygons assigned to validation blocks'
    ),

    countRow(
      'SAMPLE_COUNT',
      yearText,
      'Training',
      'Balanced_Training_Pixels',
      result.trainingPixels.size(),
      'pixels',
      'After class-wise sampling, maximum 2000 per class'
    ),

    countRow(
      'SAMPLE_COUNT',
      yearText,
      'Validation',
      'Balanced_Validation_Pixels',
      result.validationPixels.size(),
      'pixels',
      'After class-wise sampling, maximum 500 per class'
    ),

    numericRow(
      'AREA_SUMMARY',
      yearText,
      'Area',
      'Total_Classified_Area',
      result.areaTable.aggregate_sum('Area_km2'),
      'km2',
      'Sum of the class-wise mapped areas'
    )

  ]);

  var areaRows = ee.FeatureCollection(

    result.areaTable.map(function(feature) {

      return classRow(
        'CLASS_AREA',
        yearText,
        'LULC_Area',
        'Class_Area',
        ee.Number(feature.get('Class_ID')).format('%.0f'),
        ee.String(feature.get('Class_Name')),
        ee.Number(feature.get('Area_km2')).format('%.6f'),
        'km2',
        'Area derived from pixelArea and classified pixels'
      );

    })

  );

  var f1Table = result.f1Table;

  var f1Rows = ee.FeatureCollection([])

    .merge(
      classMetricRows(
        f1Table,
        yearText,
        'Actual_Validation_Pixels',
        'Actual_Pixels',
        'pixels',
        true
      )
    )

    .merge(
      classMetricRows(
        f1Table,
        yearText,
        'Predicted_Validation_Pixels',
        'Predicted_Pixels',
        'pixels',
        true
      )
    )

    .merge(
      classMetricRows(
        f1Table,
        yearText,
        'True_Positive_Pixels',
        'True_Positives',
        'pixels',
        true
      )
    )

    .merge(
      classMetricRows(
        f1Table,
        yearText,
        'Producer_Accuracy',
        'Producer_Accuracy',
        'proportion',
        false
      )
    )

    .merge(
      classMetricRows(
        f1Table,
        yearText,
        'User_Accuracy',
        'User_Accuracy',
        'proportion',
        false
      )
    )

    .merge(
      classMetricRows(
        f1Table,
        yearText,
        'F1_Score',
        'F1_Score',
        'proportion',
        false
      )
    );

  var matrixList = confusionMatrix.array().toList();

  var matrixRowsList = ee.List.sequence(0, 4).map(
    function(actualID) {

      actualID = ee.Number(actualID);

      var matrixRow = ee.List(
        matrixList.get(actualID)
      );

      var actualName = ee.String(
        ee.List(classNames).get(actualID)
      );

      return ee.List.sequence(0, 4).map(
        function(predictedID) {

          predictedID = ee.Number(predictedID);

          var predictedName = ee.String(
            ee.List(classNames).get(predictedID)
          );

          var cellCount = ee.Number(
            matrixRow.get(predictedID)
          );

          return makeMasterRow(

            'CONFUSION_MATRIX',

            yearText,

            'Validation_Performance',

            'Confusion_Matrix_Cell_Count',

            actualID.format('%.0f'),

            actualName,

            cellCount.format('%.0f'),

            'pixels',

            ee.String('Predicted class: ')
              .cat(predictedName),

            actualID.format('%.0f'),

            predictedID.format('%.0f'),

            '', '', '', '', '', ''

          );

        }
      );

    }
  ).flatten();

  var confusionRows = ee.FeatureCollection(
    matrixRowsList
  );

  var importanceDictionary = ee.Dictionary(
    result.importance
  );

  var bandList = ee.List([
    'BLUE',
    'GREEN',
    'RED',
    'NIR',
    'SWIR1',
    'SWIR2'
  ]);

  var importanceRows = ee.FeatureCollection(

    bandList.map(function(band) {

      band = ee.String(band);

      var importanceValue = ee.Number(
        importanceDictionary.get(band, 0)
      );

      return simpleRow(
        'RF_BAND_IMPORTANCE',
        yearText,
        'Random_Forest',
        ee.String('Importance_').cat(band),
        importanceValue.format('%.6f'),
        'importance',
        ee.String('Input band: ').cat(band)
      );

    })

  );

  var distributionRows = ee.FeatureCollection([])

    .merge(
      classDistributionRows(
        result.trainingPolygons,
        yearText,
        'Training_Polygons',
        'Training_Polygon_Count',
        'polygons'
      )
    )

    .merge(
      classDistributionRows(
        result.validationPolygons,
        yearText,
        'Validation_Polygons',
        'Validation_Polygon_Count',
        'polygons'
      )
    )

    .merge(
      classDistributionRows(
        result.trainingPixels,
        yearText,
        'Training_Pixels',
        'Training_Pixel_Count',
        'pixels'
      )
    )

    .merge(
      classDistributionRows(
        result.validationPixels,
        yearText,
        'Validation_Pixels',
        'Validation_Pixel_Count',
        'pixels'
      )
    );

  return summaryRows

    .merge(areaRows)

    .merge(f1Rows)

    .merge(confusionRows)

    .merge(importanceRows)

    .merge(distributionRows);

}

var allYearRows =

  buildYearRows(
    1995,
    result1995,
    trainData1995
  )

  .merge(
    buildYearRows(
      2005,
      result2005,
      trainData2005
    )
  )

  .merge(
    buildYearRows(
      2015,
      result2015,
      trainData2015
    )
  )

  .merge(
    buildYearRows(
      2025,
      result2025,
      trainData2025
    )
  );

var validationSampleRows = ee.FeatureCollection(

  allValidationData.map(function(feature) {

    var year = ee.Number(
      feature.get('Year')
    ).format('%.0f');

    var actualID = ee.Number(
      feature.get('LULC')
    );

    var predictedID = ee.Number(
      feature.get('classification')
    );

    var actualName = ee.String(
      ee.List(classNames).get(actualID)
    );

    return makeMasterRow(

      'VALIDATION_SAMPLE',

      year,

      'Validation_Sample_Data',

      'Held_Out_Validation_Pixel',

      actualID.format('%.0f'),

      actualName,

      '',

      '',

      'One row represents one sampled validation pixel',

      actualID.format('%.0f'),

      predictedID.format('%.0f'),

      ee.Number(feature.get('BLUE')).format('%.6f'),

      ee.Number(feature.get('GREEN')).format('%.6f'),

      ee.Number(feature.get('RED')).format('%.6f'),

      ee.Number(feature.get('NIR')).format('%.6f'),

      ee.Number(feature.get('SWIR1')).format('%.6f'),

      ee.Number(feature.get('SWIR2')).format('%.6f')

    );

  })

);

var masterLULCCollection = globalInfoRows

  .merge(classDefinitionRows)

  .merge(sensorRows)

  .merge(imageCountRows)

  .merge(allYearRows)

  .merge(validationSampleRows);

print(
  'MASTER CSV — TOTAL RECORDS:',
  masterLULCCollection.size()
);

print(
  'MASTER CSV — RECORD TYPE DISTRIBUTION:',
  masterLULCCollection.aggregate_histogram('Record_Type')
);

print(
  'MASTER CSV — YEAR DISTRIBUTION:',
  masterLULCCollection.aggregate_histogram('Year')
);

print(
  'MASTER CSV — PREVIEW:',
  masterLULCCollection.limit(20)
);

Export.table.toDrive({

  collection: masterLULCCollection,

  description:
    'Keraniganj_LULC_Master_All_Info_1995_2005_2015_2025',

  folder:
    'GEE_Exports',

  fileNamePrefix:
    'Keraniganj_LULC_Master_All_Info_1995_2005_2015_2025',

  fileFormat:
    'CSV',

  selectors: [

    'Record_Type',

    'Year',

    'Section',

    'Metric',

    'Class_ID',

    'Class_Name',

    'Value',

    'Unit',

    'Details',

    'Actual_LULC',

    'Predicted_LULC',

    'BLUE',

    'GREEN',

    'RED',

    'NIR',

    'SWIR1',

    'SWIR2'

  ]

});

                                                                               
