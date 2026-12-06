/**
 * haor_step8_gee_tierA_bulletproof.js
 * ============================================================================
 * STEP 8 (GEE): Complete Tier-A Bulletproof Verification Suite
 * Closes ALL remaining Reviewer 1 & 3 Deal-Breakers in ONE clean run:
 *
 *   1. Table_S5_Window_Truncation_and_EqualLength.csv (Closes R1-M1 & R1-M2)
 *      - Truncated 2026 (25 Apr–10 May, excluding 233.8 mm late-May rain)
 *      - Equal-length 12-day & 24-day post-onset windows (2017 vs 2026)
 *      - Reports ASC, DESC, Consensus, and Union for both years
 *
 *   2. Table_3_Revised_S2_Change_Census_Audit.csv (Closes Deal-Breaker 1 / R1-M4)
 *      - True CHANGE-vs-CHANGE pixel-area census on cloud-free cropland pixels
 *        (post-flood S2 MNDWI > 0 AND pre-flood S2 MNDWI <= 0, Cloud Score+ >= 0.60)
 *      - Eliminates the 50/50 reference-stratification artifact completely!
 *
 *   3. Table_S7_MODIS_SummaryQA_Partition.csv (Closes R1-M6a)
 *      - Exact partition of flooded cropland into MODIS SummaryQA classes:
 *        0 (Good), 1 (Marginal), 2 (Snow/Ice), 3 (Cloudy), NoData
 *
 *   4. Table_S3_Full_2016_2025_Empirical_Null.csv (Closes R1-M3)
 *      - 10-year empirical baseline (2016–2025) for BOTH calendar windows
 *        (25 Mar–20 Apr & 25 Apr–20 May) at a single consistent 100 m scale
 *
 * Exports 4 CSVs to Google Drive folder "Haor_TierA_Exports".
 */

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

function sarWindowMasks(preS, preE, postS, postE) {
  function passMask(pass) {
    var col = s1Base.filter(ee.Filter.eq('orbitProperties_pass', pass));
    var pre  = col.filterDate(preS, preE).select('VV').median().focal_mean(30, 'circle', 'meters');
    var post = col.filterDate(postS, postE).select('VV').min().focal_mean(30, 'circle', 'meters');
    return post.lt(-15.0).and(pre.subtract(post).gte(3.0)).and(notPermWater).unmask(0);
  }
  var asc = passMask('ASCENDING');
  var desc = passMask('DESCENDING');
  return {
    asc: asc,
    desc: desc,
    union: asc.or(desc),
    consensus: asc.and(desc)
  };
}

function sumCropHa(binMask, scale) {
  return binMask.and(cropFlag).multiply(pxHa).rename('ha').reduceRegion({
    reducer: ee.Reducer.sum(), geometry: haorUnion, scale: scale, maxPixels: 1e9, tileScale: 4
  }).get('ha');
}

// ════════════════════════════════════════════════════════════════════════════
// 1. TABLE S5: Window Truncation (2026 to 10 May) & Equal-Length (12d / 24d)
// ════════════════════════════════════════════════════════════════════════════
var winConfigs = [
  {name: 'Primary_Full_Window', yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-25', postE: '2017-04-20'},
  {name: 'Primary_Full_Window', yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-20'},
  {name: 'Truncated_2026_10May', yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-10'},
  {name: 'Equal_12d_PostOnset', yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-28', postE: '2017-04-09'},
  {name: 'Equal_12d_PostOnset', yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-26', postE: '2026-05-08'},
  {name: 'Equal_24d_PostOnset', yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-28', postE: '2017-04-21'},
  {name: 'Equal_24d_PostOnset', yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-26', postE: '2026-05-20'}
];

var s5FC = ee.FeatureCollection(winConfigs.map(function(c) {
  var m = sarWindowMasks(c.preS, c.preE, c.postS, c.postE);
  return ee.Feature(null, {
    'config': c.name, 'year': c.yr,
    'post_start': c.postS, 'post_end': c.postE,
    'asc_ha': sumCropHa(m.asc, 100),
    'desc_ha': sumCropHa(m.desc, 100),
    'union_ha': sumCropHa(m.union, 100),
    'consensus_ha': sumCropHa(m.consensus, 100)
  });
}));

print('1. Table S5 (Window Sensitivity, expect 7 rows):', s5FC.size());
Export.table.toDrive({
  collection: s5FC,
  description: 'Table_S5_Window_Truncation_and_EqualLength',
  folder: 'Haor_TierA_Exports',
  fileNamePrefix: 'Table_S5_Window_Truncation_and_EqualLength',
  fileFormat: 'CSV'
});

// ════════════════════════════════════════════════════════════════════════════
// 2. TABLE 3 REVISED: True CHANGE-vs-CHANGE Census Audit (S1 vs S2 New Water)
// ════════════════════════════════════════════════════════════════════════════
var csPlus = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var s2Col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(haorUnion)
  .linkCollection(csPlus, ['cs_cdf']);

function s2MndwiClear(startStr, endStr) {
  var col = s2Col.filterDate(startStr, endStr).map(function(img) {
    var clear = img.select('cs_cdf').gte(0.60);
    return img.normalizedDifference(['B3', 'B11']).rename('mndwi').updateMask(clear);
  });
  return col;
}

var s2Pre26  = s2MndwiClear('2026-04-01', '2026-04-24').median();
var s2Post26 = s2MndwiClear('2026-04-25', '2026-05-15').max();

// Valid census mask: cropland with BOTH clear pre-event AND clear post-event S2
var validCensus = cropFlag.eq(1).and(s2Pre26.mask()).and(s2Post26.mask());

// Reference NEW WATER: MNDWI > 0 post-flood AND MNDWI <= 0 pre-flood
var refNewWater = s2Post26.gt(0.0).and(s2Pre26.lte(0.0)).unmask(0);

// SAR 2026 truncated (25 Apr–15 May) union & consensus
var sar26_15 = sarWindowMasks('2026-04-01', '2026-04-24', '2026-04-25', '2026-05-15');

function censusConfusion(predMask, labelName) {
  var tpImg = predMask.eq(1).and(refNewWater.eq(1)).and(validCensus).multiply(pxHa).rename('TP_ha');
  var fpImg = predMask.eq(1).and(refNewWater.eq(0)).and(validCensus).multiply(pxHa).rename('FP_ha');
  var fnImg = predMask.eq(0).and(refNewWater.eq(1)).and(validCensus).multiply(pxHa).rename('FN_ha');
  var tnImg = predMask.eq(0).and(refNewWater.eq(0)).and(validCensus).multiply(pxHa).rename('TN_ha');
  var stats = ee.Image.cat([tpImg, fpImg, fnImg, tnImg]).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: haorUnion, scale: 30, maxPixels: 1e10, tileScale: 4
  });
  var tp = ee.Number(stats.get('TP_ha'));
  var fp = ee.Number(stats.get('FP_ha'));
  var fn = ee.Number(stats.get('FN_ha'));
  var tn = ee.Number(stats.get('TN_ha'));
  var tot = tp.add(fp).add(fn).add(tn);
  var ua = tp.divide(tp.add(fp));
  var pa = tp.divide(tp.add(fn));
  var f1 = ua.multiply(pa).multiply(2).divide(ua.add(pa));
  var oa = tp.add(tn).divide(tot);
  return ee.Feature(null, {
    'sar_product': labelName,
    'census_valid_cropland_ha': tot,
    'ref_new_water_ha': tp.add(fn),
    'ref_prevalence_pct': tp.add(fn).divide(tot).multiply(100),
    'TP_ha': tp, 'FP_ha': fp, 'FN_ha': fn, 'TN_ha': tn,
    'overall_accuracy': oa,
    'water_users_accuracy': ua,
    'water_producers_accuracy': pa,
    'water_F1': f1
  });
}

var censusFC = ee.FeatureCollection([
  censusConfusion(sar26_15.union, '2026_SAR_Union_25Apr_15May'),
  censusConfusion(sar26_15.consensus, '2026_SAR_Consensus_25Apr_15May')
]);

print('2. Table 3 Revised (Census S2 Change Audit):', censusFC.size());
Export.table.toDrive({
  collection: censusFC,
  description: 'Table_3_Revised_S2_Change_Census_Audit',
  folder: 'Haor_TierA_Exports',
  fileNamePrefix: 'Table_3_Revised_S2_Change_Census_Audit',
  fileFormat: 'CSV'
});

// ════════════════════════════════════════════════════════════════════════════
// 3. TABLE S7: Exact MODIS SummaryQA Class Partition (0, 1, 2, 3, NoData)
// ════════════════════════════════════════════════════════════════════════════
function modisQaPartition(year, preS, preE, postS, postE, eviS, eviE) {
  var floodCrop = sarWindowMasks(preS, preE, postS, postE).union.and(cropFlag);
  var terra = ee.ImageCollection('MODIS/061/MOD13Q1').filterDate(eviS, eviE).filterBounds(haorUnion);
  var aqua  = ee.ImageCollection('MODIS/061/MYD13Q1').filterDate(eviS, eviE).filterBounds(haorUnion);
  // Best (minimum) SummaryQA across pre-event Terra+Aqua: 0=Good, 1=Marginal, 2=Snow, 3=Cloudy
  var bestQA = terra.merge(aqua).select('SummaryQA').min().unmask(99);

  var qaStack = ee.Image.cat([
    floodCrop.multiply(pxHa).rename('total_flood_crop_ha'),
    floodCrop.and(bestQA.eq(0)).multiply(pxHa).rename('qa0_good_ha'),
    floodCrop.and(bestQA.eq(1)).multiply(pxHa).rename('qa1_marginal_ha'),
    floodCrop.and(bestQA.eq(2)).multiply(pxHa).rename('qa2_snow_ha'),
    floodCrop.and(bestQA.eq(3)).multiply(pxHa).rename('qa3_cloudy_ha'),
    floodCrop.and(bestQA.eq(99)).multiply(pxHa).rename('nodata_ha')
  ]);

  var stats = qaStack.reduceRegion({
    reducer: ee.Reducer.sum(), geometry: haorUnion, scale: 100, maxPixels: 1e9, tileScale: 4
  });
  return ee.Feature(null, stats).set('year', year);
}

var s7FC = ee.FeatureCollection([
  modisQaPartition(2017, '2017-03-01', '2017-03-24', '2017-03-25', '2017-04-20', '2017-02-20', '2017-03-25'),
  modisQaPartition(2026, '2026-04-01', '2026-04-24', '2026-04-25', '2026-05-20', '2026-03-25', '2026-04-25')
]);

print('3. Table S7 (MODIS SummaryQA Partition, expect 2 rows):', s7FC.size());
Export.table.toDrive({
  collection: s7FC,
  description: 'Table_S7_MODIS_SummaryQA_Partition',
  folder: 'Haor_TierA_Exports',
  fileNamePrefix: 'Table_S7_MODIS_SummaryQA_Partition',
  fileFormat: 'CSV'
});

// ════════════════════════════════════════════════════════════════════════════
// 4. TABLE S3 EXPANDED: 10-Year Empirical Distribution (2016–2025, 100 m)
// ════════════════════════════════════════════════════════════════════════════
var years10 = [2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024, 2025];
var nullRows = [];
years10.forEach(function(yr) {
  var mEarly = sarWindowMasks(yr + '-03-01', yr + '-03-24', yr + '-03-25', yr + '-04-20');
  var mLate  = sarWindowMasks(yr + '-04-01', yr + '-04-24', yr + '-04-25', yr + '-05-20');
  nullRows.push(ee.Feature(null, {
    'year': yr, 'window': '25Mar_20Apr',
    'union_ha': sumCropHa(mEarly.union, 100),
    'consensus_ha': sumCropHa(mEarly.consensus, 100)
  }));
  nullRows.push(ee.Feature(null, {
    'year': yr, 'window': '25Apr_20May',
    'union_ha': sumCropHa(mLate.union, 100),
    'consensus_ha': sumCropHa(mLate.consensus, 100)
  }));
});

var s3ExpFC = ee.FeatureCollection(nullRows);
print('4. Table S3 Expanded (2016–2025 x 2 windows, expect 20 rows):', s3ExpFC.size());
Export.table.toDrive({
  collection: s3ExpFC,
  description: 'Table_S3_Full_2016_2025_Empirical_Null',
  folder: 'Haor_TierA_Exports',
  fileNamePrefix: 'Table_S3_Full_2016_2025_Empirical_Null',
  fileFormat: 'CSV'
});