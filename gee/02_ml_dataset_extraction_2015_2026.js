/**
 * haor_step2_gee_ml_dataset_2015_2026.js
 * ============================================================================
 * STEP 2 (GEE): 100% Fresh Multi-Year Real-SAR Event Dataset (2015–2026)
 * Built completely from scratch using public GEE archives (no legacy CSVs!).
 *
 * Extracts bi-weekly (15-day) real multi-sensor observations across the 7-district
 * Haor basin from January to June for every year 2015–2026 (144 windows total):
 *   - Sentinel-1 IW GRD: VV, VH, VV/VH ratio, and upstream Meghalaya/Sylhet VV
 *   - CHIRPS Daily: 7-day and 15-day cumulative basin rainfall + upstream rainfall
 *   - ERA5-Land Daily: volumetric soil moisture (layer 1), 2m temperature, wind speed
 *   - MODIS Terra+Aqua: cropland-masked EVI & NDWI-proxy (SWIR/NIR reflectance)
 *   - Independent historical flood-event labels (documented FFWC/DDM/ReliefWeb
 *     pre-monsoon & early-monsoon Haor flash-flood windows, zero circularity!)
 *
 * Exports 1 CSV to Google Drive folder "Haor_Fresh_Exports":
 *   -> Haor_Fresh_ML_Dataset_2015_2026.csv
 *
 * HOW TO RUN:
 *   1. Open a new script in GEE Code Editor (Project: haoragu2026)
 *   2. Paste this entire code and click "Run"
 *   3. Go to Tasks tab -> Click "Run" on "Haor_Fresh_ML_Dataset_2015_2026"
 */

// ── 1. Study Area: 7 Haor Districts + Upstream Meghalaya/Barak Catchment Box ─
var TARGET_DISTRICTS = [
  'Sunamganj', 'Sylhet', 'Habiganj',
  'Maulvibazar', 'Moulvibazar',
  'Kishoreganj',
  'Netrakona', 'Netrokona',
  'Brahamanbaria', 'Brahmanbaria'
];

var haorDistricts = ee.FeatureCollection('FAO/GAUL/2015/level2')
  .filter(ee.Filter.eq('ADM0_NAME', 'Bangladesh'))
  .filter(ee.Filter.inList('ADM2_NAME', TARGET_DISTRICTS));

var haorUnion = haorDistricts.geometry().dissolve();

// Upstream Meghalaya plateau & Cherrapunji hills (primary flash-flood runoff source)
var upstreamBox = ee.Geometry.Rectangle([90.5, 25.15, 92.6, 25.75]);

// Static cropland mask (WorldCover 2021 Class 40)
var worldcover = ee.ImageCollection('ESA/WorldCover/v200').first().clip(haorUnion);
var croplandMask = worldcover.eq(40);

print('Matched Haor districts (expect 7):', haorDistricts.size());

// ── 2. Independent Historical Haor Flash-Flood Windows (FFWC / DDM / ReliefWeb)
// Each entry: [startDate, endDate] of documented Haor flash-flood episodes.
// Kept strictly independent of SAR thresholds to prevent label circularity.
var DOCUMENTED_FLOOD_WINDOWS = [
  ['2016-04-20', '2016-05-20'], // 2016 pre-monsoon Haor flash flood
  ['2017-03-28', '2017-05-05'], // 2017 catastrophic early Haor flash flood
  ['2018-06-10', '2018-06-30'], // 2018 June Sylhet/Haor flood
  ['2019-05-15', '2019-05-31'], // 2019 May flash flood
  ['2020-05-20', '2020-06-30'], // 2020 Amphan + early monsoon Haor flood
  ['2021-06-05', '2021-06-30'], // 2021 June Haor flood
  ['2022-05-12', '2022-06-30'], // 2022 historic Sylhet/Sunamganj mega-flood
  ['2023-06-12', '2023-06-30'], // 2023 June flash flood
  ['2024-05-28', '2024-06-30'], // 2024 Remal + June Sylhet/Sunamganj flood
  ['2025-05-20', '2025-06-20'], // 2025 late-May/June early-monsoon flood
  ['2026-04-26', '2026-05-20']  // 2026 Haor flash flood (held-out out-of-time test!)
];

function isFloodWindow(midDate) {
  var flags = ee.List(DOCUMENTED_FLOOD_WINDOWS).map(function(win) {
    var w = ee.List(win);
    var s = ee.Date(w.get(0));
    var e = ee.Date(w.get(1));
    return midDate.millis().gte(s.millis()).and(midDate.millis().lte(e.millis()));
  });
  return ee.Algorithms.If(flags.contains(1), 1, 0);
}

// ── 3. Generate Bi-Weekly Windows (Jan–Jun, 2015–2026 = 144 Real Windows) ───
var years = ee.List.sequence(2015, 2026);
var startDays = ee.List([
  [1, 1], [1, 16], [2, 1], [2, 16], [3, 1], [3, 16],
  [4, 1], [4, 16], [5, 1], [5, 16], [6, 1], [6, 16]
]);

var windowList = years.map(function(y) {
  return startDays.map(function(md) {
    var m = ee.Number(ee.List(md).get(0));
    var d = ee.Number(ee.List(md).get(1));
    var sDate = ee.Date.fromYMD(y, m, d);
    var eDate = sDate.advance(15, 'day');
    var midDate = sDate.advance(7, 'day');
    return ee.Feature(null, {
      'year': y,
      'month': m,
      'start_date': sDate.format('YYYY-MM-dd'),
      'end_date': eDate.format('YYYY-MM-dd'),
      'date': midDate.format('YYYY-MM-dd'),
      'doy': midDate.getRelative('day', 'year').add(1),
      'flood_label': isFloodWindow(midDate)
    });
  });
}).flatten();

var windowsFC = ee.FeatureCollection(windowList);
print('Total bi-weekly windows (2015–2026, expect 144):', windowsFC.size());

// ── 4. Extract Real Multi-Sensor Features per Window ────────────────────────
var s1Base = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(haorUnion)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'));

var chirpsBase = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY');
var era5Base   = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR');
var modisBase  = ee.ImageCollection('MODIS/061/MOD13Q1').merge(ee.ImageCollection('MODIS/061/MYD13Q1'));

function safeReduceMean(img, geom, scale, bandName) {
  var dict = img.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: geom,
    scale: scale,
    maxPixels: 1e9,
    tileScale: 4
  });
  return ee.Algorithms.If(dict.contains(bandName), dict.get(bandName), null);
}

var mlDataset = windowsFC.map(function(feat) {
  var sDate = ee.Date(feat.get('start_date'));
  var eDate = ee.Date(feat.get('end_date'));
  var r7Start = eDate.advance(-7, 'day');

  // (a) Sentinel-1 SAR over Haor cropland (250 m reduction for speed & low speckle)
  var s1Win = s1Base.filterDate(sDate, eDate);
  var s1Count = s1Win.size();
  var s1Img = ee.Image(ee.Algorithms.If(
    s1Count.gt(0),
    s1Win.select(['VV', 'VH']).median().updateMask(croplandMask),
    ee.Image.constant([0, 0]).rename(['VV', 'VH']).updateMask(ee.Image(0))
  ));
  var s1Ratio = s1Img.select('VV').subtract(s1Img.select('VH')).rename('vv_vh_diff_db');
  var s1Stats = s1Img.addBands(s1Ratio).reduceRegion({
    reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 250, maxPixels: 1e9, tileScale: 4
  });

  // Upstream SAR VV
  var s1UpWin = ee.ImageCollection('COPERNICUS/S1_GRD')
    .filterBounds(upstreamBox).filterDate(sDate, eDate)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'));
  var s1UpImg = ee.Image(ee.Algorithms.If(
    s1UpWin.size().gt(0),
    s1UpWin.select('VV').median(),
    ee.Image.constant(0).rename('VV').updateMask(ee.Image(0))
  ));
  var upVV = safeReduceMean(s1UpImg, upstreamBox, 500, 'VV');

  // (b) CHIRPS Rainfall (15-day basin, 7-day basin, 15-day upstream Meghalaya)
  var rain15Img = chirpsBase.filterDate(sDate, eDate).select('precipitation').sum().rename('rain_15d_mm');
  var rain7Img  = chirpsBase.filterDate(r7Start, eDate).select('precipitation').sum().rename('rain_7d_mm');
  var rainBasin15 = safeReduceMean(rain15Img, haorUnion, 5566, 'rain_15d_mm');
  var rainBasin7  = safeReduceMean(rain7Img, haorUnion, 5566, 'rain_7d_mm');
  var rainUp15    = safeReduceMean(rain15Img, upstreamBox, 5566, 'rain_15d_mm');

  // (c) ERA5-Land Soil Moisture, Temperature, Wind Speed
  var eraWin = era5Base.filterDate(sDate, eDate);
  var eraImg = ee.Image(ee.Algorithms.If(
    eraWin.size().gt(0),
    eraWin.select([
      'volumetric_soil_water_layer_1',
      'temperature_2m',
      'u_component_of_wind_10m',
      'v_component_of_wind_10m'
    ]).mean(),
    ee.Image.constant([0, 0, 0, 0]).rename([
      'volumetric_soil_water_layer_1', 'temperature_2m',
      'u_component_of_wind_10m', 'v_component_of_wind_10m'
    ]).updateMask(ee.Image(0))
  ));
  var windSpd = eraImg.select('u_component_of_wind_10m').hypot(eraImg.select('v_component_of_wind_10m')).rename('wind_ms');
  var tempC   = eraImg.select('temperature_2m').subtract(273.15).rename('temp_c');
  var eraStack = ee.Image.cat([
    eraImg.select('volumetric_soil_water_layer_1').rename('soil_moisture'),
    tempC, windSpd
  ]);
  var eraStats = eraStack.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 11132, maxPixels: 1e8
  });

  // (d) MODIS Cropland EVI & Surface Moisture Index (Good+Marginal QA <= 1)
  var modWin = modisBase.filterDate(sDate.advance(-8, 'day'), eDate.advance(8, 'day')).filterBounds(haorUnion);
  var modImg = ee.Image(ee.Algorithms.If(
    modWin.size().gt(0),
    modWin.map(function(im) {
      var qa = im.select('SummaryQA');
      var evi = im.select('EVI').multiply(0.0001).updateMask(qa.lte(1)).updateMask(croplandMask).rename('modis_evi');
      // NDWI-like vegetation water index using MODIS NIR (sur_refl_b02) & MIR/SWIR (sur_refl_b07)
      var ndwi = im.normalizedDifference(['sur_refl_b02', 'sur_refl_b07'])
                   .updateMask(qa.lte(1)).updateMask(croplandMask).rename('modis_ndwi');
      return evi.addBands(ndwi);
    }).mean(),
    ee.Image.constant([0, 0]).rename(['modis_evi', 'modis_ndwi']).updateMask(ee.Image(0))
  ));
  var modStats = modImg.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 500, maxPixels: 1e9, tileScale: 4
  });

  return feat.set({
    's1_scene_count': s1Count,
    'VV': s1Stats.get('VV'),
    'VH': s1Stats.get('VH'),
    'vv_vh_diff_db': s1Stats.get('vv_vh_diff_db'),
    'upstream_vv': upVV,
    'rain_15d_mm': rainBasin15,
    'rain_7d_mm': rainBasin7,
    'upstream_rain_15d_mm': rainUp15,
    'soil_moisture': eraStats.get('soil_moisture'),
    'temp_c': eraStats.get('temp_c'),
    'wind_ms': eraStats.get('wind_ms'),
    'modis_evi': modStats.get('modis_evi'),
    'modis_ndwi': modStats.get('modis_ndwi')
  });
});

print('Preview first 2 rows:', mlDataset.limit(2));

Export.table.toDrive({
  collection: mlDataset,
  description: 'Haor_Fresh_ML_Dataset_2015_2026',
  folder: 'Haor_Fresh_Exports',
  fileNamePrefix: 'Haor_Fresh_ML_Dataset_2015_2026',
  fileFormat: 'CSV'
});
