/**
 * haor_step6_gee_supplement_sensitivity.js
 * ============================================================================
 * STEP 6 (GEE): Supplementary Tables S1, S2 & S3 to Close Reviewer R1-M1 & R1-M2
 *
 * Exports 3 Supplementary CSVs to Google Drive folder "Haor_Fresh_Exports":
 *   1. Table_S1_SAR_3x3_Threshold_Sensitivity.csv
 *      - 3x3 grid: post_VV < (-14, -15, -16 dB) x VV_drop >= (2.5, 3.0, 3.5 dB)
 *      - Computes 7-district cropland union flood area for BOTH 2017 & 2026
 *   2. Table_S2_S1_Orbit_Acquisition_Metadata.csv
 *      - Exact Sentinel-1 scene metadata (year, period, ASC/DESC, relative orbit,
 *        platform S1A/S1B, acquisition date, mean incidence angle)
 *   3. Table_S3_NonFlood_Null_Control_Years.csv
 *      - Runs the identical primary SAR rule (VV < -15 dB, drop >= 3 dB) on
 *        non-flood early-April control years (2018, 2021, 2023) as a counterfactual
 *
 * HOW TO RUN:
 *   1. Open GEE Code Editor (Project: haoragu2026) -> New Script
 *   2. Paste this entire code -> Click "Run"
 *   3. Go to Tasks tab -> Click "Run" on all 3 export tasks
 */

// ── 1. Study Area: All 7 Haor Districts + Static Cropland Mask ──────────────
var TARGET_DISTRICTS = [
  'Sunamganj', 'Sylhet', 'Habiganj',
  'Maulvibazar', 'Moulvibazar',
  'Kishoreganj', 'Netrakona', 'Netrokona',
  'Brahamanbaria', 'Brahmanbaria'
];

var haorDistricts = ee.FeatureCollection('FAO/GAUL/2015/level2')
  .filter(ee.Filter.eq('ADM0_NAME', 'Bangladesh'))
  .filter(ee.Filter.inList('ADM2_NAME', TARGET_DISTRICTS));

var haorUnion = haorDistricts.geometry().dissolve();

var worldcover = ee.ImageCollection('ESA/WorldCover/v200').first().clip(haorUnion);
var notPermWater = ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence').unmask(0).lt(80);
var cropFlag = worldcover.eq(40).and(notPermWater).unmask(0);
var pxHa = ee.Image.pixelArea().divide(10000);

var s1Base = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(haorUnion)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'));

// Helper: pre & post smoothed VV per orbit pass
function getOrbitPrePost(preStart, preEnd, postStart, postEnd, pass) {
  var col = s1Base.filter(ee.Filter.eq('orbitProperties_pass', pass));
  var pre  = col.filterDate(preStart, preEnd).select('VV').median().focal_mean(30, 'circle', 'meters');
  var post = col.filterDate(postStart, postEnd).select('VV').min().focal_mean(30, 'circle', 'meters');
  return {pre: pre, post: post, drop: pre.subtract(post)};
}

// ════════════════════════════════════════════════════════════════════════════
// TABLE S1: 3 x 3 SAR Threshold Sensitivity Grid (2017 vs. 2026)
// ════════════════════════════════════════════════════════════════════════════
var asc17  = getOrbitPrePost('2017-03-01', '2017-03-24', '2017-03-25', '2017-04-20', 'ASCENDING');
var desc17 = getOrbitPrePost('2017-03-01', '2017-03-24', '2017-03-25', '2017-04-20', 'DESCENDING');
var asc26  = getOrbitPrePost('2026-04-01', '2026-04-24', '2026-04-25', '2026-05-20', 'ASCENDING');
var desc26 = getOrbitPrePost('2026-04-01', '2026-04-24', '2026-04-25', '2026-05-20', 'DESCENDING');

var vvThresholds   = [-14.0, -15.0, -16.0];
var dropThresholds = [2.5, 3.0, 3.5];

var gridConfigs = [];
vvThresholds.forEach(function(vvT) {
  dropThresholds.forEach(function(drT) {
    gridConfigs.push({vv: vvT, drop: drT});
  });
});

function calcUnionCropHa(ascObj, descObj, vvT, drT) {
  var wA = ascObj.post.lt(vvT).and(ascObj.drop.gte(drT)).and(notPermWater).unmask(0);
  var wD = descObj.post.lt(vvT).and(descObj.drop.gte(drT)).and(notPermWater).unmask(0);
  var unionCropHa = wA.or(wD).and(cropFlag).multiply(pxHa).rename('ha');
  return unionCropHa.reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: haorUnion,
    scale: 100, // 100 m scale keeps all 18 basin-wide sums fast & accurate
    maxPixels: 1e9,
    tileScale: 4
  }).get('ha');
}

var s1SensitivityFC = ee.FeatureCollection(gridConfigs.map(function(cfg) {
  var ha17 = ee.Number(calcUnionCropHa(asc17, desc17, cfg.vv, cfg.drop));
  var ha26 = ee.Number(calcUnionCropHa(asc26, desc26, cfg.vv, cfg.drop));
  var diff = ha17.subtract(ha26);
  return ee.Feature(null, {
    'post_VV_threshold_dB': cfg.vv,
    'vv_drop_threshold_dB': cfg.drop,
    'flood_2017_union_ha': ha17,
    'flood_2026_union_ha': ha26,
    'diff_2017_minus_2026_ha': diff,
    'ratio_2017_to_2026': ha17.divide(ha26),
    'is_primary_protocol': (cfg.vv === -15.0 && cfg.drop === 3.0) ? 1 : 0
  });
}));

print('Table S1 (3x3 Threshold Grid, expect 9 rows):', s1SensitivityFC.size());

Export.table.toDrive({
  collection: s1SensitivityFC,
  description: 'Table_S1_SAR_3x3_Threshold_Sensitivity',
  folder: 'Haor_Fresh_Exports',
  fileNamePrefix: 'Table_S1_SAR_3x3_Threshold_Sensitivity',
  fileFormat: 'CSV'
});

// ════════════════════════════════════════════════════════════════════════════
// TABLE S2: Exact Sentinel-1 Orbit & Acquisition Metadata (2017 & 2026)
// ════════════════════════════════════════════════════════════════════════════
function extractSceneMeta(year, periodLabel, startStr, endStr) {
  return s1Base.filterDate(startStr, endStr).map(function(img) {
    var meanAngle = img.select('angle').reduceRegion({
      reducer: ee.Reducer.mean(),
      geometry: haorUnion,
      scale: 1000,
      maxPixels: 1e7
    }).get('angle');
    return ee.Feature(null, {
      'year': year,
      'period': periodLabel,
      'date': ee.Date(img.get('system:time_start')).format('YYYY-MM-dd'),
      'platform': img.get('platform_number'),
      'orbit_pass': img.get('orbitProperties_pass'),
      'relative_orbit': img.get('relativeOrbitNumber_start'),
      'mean_incidence_angle_deg': meanAngle,
      'scene_id': img.get('system:index')
    });
  });
}

var s2MetaFC = extractSceneMeta(2017, 'pre_flood',  '2017-03-01', '2017-03-24')
  .merge(extractSceneMeta(2017, 'post_flood', '2017-03-25', '2017-04-20'))
  .merge(extractSceneMeta(2026, 'pre_flood',  '2026-04-01', '2026-04-24'))
  .merge(extractSceneMeta(2026, 'post_flood', '2026-04-25', '2026-05-20'));

print('Table S2 (Total S1 scenes across 2017 & 2026 windows):', s2MetaFC.size());

Export.table.toDrive({
  collection: s2MetaFC,
  description: 'Table_S2_S1_Orbit_Acquisition_Metadata',
  folder: 'Haor_Fresh_Exports',
  fileNamePrefix: 'Table_S2_S1_Orbit_Acquisition_Metadata',
  fileFormat: 'CSV'
});

// ════════════════════════════════════════════════════════════════════════════
// TABLE S3: Non-Flood Control Years Counterfactual (2018, 2021, 2023)
// ════════════════════════════════════════════════════════════════════════════
var nullYears = [2018, 2021, 2023]; // Documented non-flood early-April years
var s3NullFC = ee.FeatureCollection(nullYears.map(function(yr) {
  var preS  = yr + '-03-01';
  var preE  = yr + '-03-24';
  var postS = yr + '-03-25';
  var postE = yr + '-04-20';
  var a = getOrbitPrePost(preS, preE, postS, postE, 'ASCENDING');
  var d = getOrbitPrePost(preS, preE, postS, postE, 'DESCENDING');
  var ha = ee.Number(calcUnionCropHa(a, d, -15.0, 3.0));
  return ee.Feature(null, {
    'control_year': yr,
    'window': '25 Mar–20 Apr (Non-Flood Null)',
    'cropland_union_water_ha': ha,
    'pct_of_static_cropland': ha.divide(1213345.3).multiply(100)
  });
}));

print('Table S3 (Non-Flood Null Control Years, expect 3):', s3NullFC.size());

Export.table.toDrive({
  collection: s3NullFC,
  description: 'Table_S3_NonFlood_Null_Control_Years',
  folder: 'Haor_Fresh_Exports',
  fileNamePrefix: 'Table_S3_NonFlood_Null_Control_Years',
  fileFormat: 'CSV'
});