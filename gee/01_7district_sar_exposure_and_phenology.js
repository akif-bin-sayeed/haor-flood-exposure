/**
 * haor_step1_gee_7district_exposure.js
 * ============================================================================
 * STEP 1 (GEE): Fresh 7-District Exposure, MODIS Jan–May Phenology & CHIRPS
 * Fixes FAO GAUL spelling ('Brahamanbaria') so ALL 7 Haor districts match!
 *
 * Exports 4 fresh CSVs to Google Drive folder "Haor_Fresh_Exports":
 *   1. Haor_7District_SAR_Exposure_2017.csv
 *   2. Haor_7District_SAR_Exposure_2026.csv
 *   3. Haor_7District_MODIS_JanMay_Phenology_2017_2026.csv
 *   4. Haor_7District_CHIRPS_Daily_2017_2026.csv
 */

// ── 1. Study Area: ALL 7 Northeastern Haor Districts (FAO GAUL Level 2) ─────
var TARGET_DISTRICTS = [
  'Sunamganj', 'Sylhet', 'Habiganj',
  'Maulvibazar', 'Moulvibazar',
  'Kishoreganj',
  'Netrakona', 'Netrokona',
  'Brahamanbaria', 'Brahmanbaria' // GAUL uses 'Brahamanbaria'
];

var haorDistricts = ee.FeatureCollection('FAO/GAUL/2015/level2')
  .filter(ee.Filter.eq('ADM0_NAME', 'Bangladesh'))
  .filter(ee.Filter.inList('ADM2_NAME', TARGET_DISTRICTS));

var haorUnion = haorDistricts.geometry().dissolve();

print('1. Matched Haor districts (MUST be 7):', haorDistricts.size());
print('   District names:', haorDistricts.aggregate_array('ADM2_NAME'));

Map.centerObject(haorUnion, 8);
Map.addLayer(
  haorDistricts.style({color: '1b4f72', fillColor: '00000000', width: 2}),
  {}, '7 Haor Districts Boundary'
);

// ── 2. Static Cropland & Permanent Water Masks ──────────────────────────────
var worldcover = ee.ImageCollection('ESA/WorldCover/v200').first().clip(haorUnion);
var croplandMask = worldcover.eq(40).selfMask();
var jrcOcc = ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence').unmask(0);
var notPermWater = jrcOcc.lt(80);
var validCropland = croplandMask.updateMask(notPermWater);
var cropFlag = validCropland.unmask(0);

// ── 3. Protocol Thresholds ──────────────────────────────────────────────────
var POST_VV_MAX_DB = -15.0;
var VV_DROP_MIN_DB = 3.0;
var EVI_GREEN_MIN  = 0.30;
var VH_CANOPY_MIN  = -16.0;
var SAR_SCALE      = 30;

// ── 4. PART A: Orbit-Separated Sentinel-1 SAR + MODIS Quality Bounds ────────
function computeOrbitWater(preStart, preEnd, postStart, postEnd, orbitPass) {
  var baseCol = ee.ImageCollection('COPERNICUS/S1_GRD')
    .filterBounds(haorUnion)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.eq('orbitProperties_pass', orbitPass))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'));

  var preCol  = baseCol.filterDate(preStart, preEnd);
  var postCol = baseCol.filterDate(postStart, postEnd);

  var preVV  = preCol.select('VV').median().focal_mean(30, 'circle', 'meters');
  var postVV = postCol.select('VV').min().focal_mean(30, 'circle', 'meters');
  var preVH  = preCol.select('VH').median().focal_mean(30, 'circle', 'meters');

  var vvDrop = preVV.subtract(postVV);
  var newWater = postVV.lt(POST_VV_MAX_DB)
    .and(vvDrop.gte(VV_DROP_MIN_DB))
    .and(notPermWater)
    .unmask(0)
    .rename('water_' + orbitPass);

  return {water: newWater, preVH: preVH, preCount: preCol.size(), postCount: postCol.size()};
}

function computePreEventModisEvi(eviStart, eviEnd) {
  var terra = ee.ImageCollection('MODIS/061/MOD13Q1').filterDate(eviStart, eviEnd).filterBounds(haorUnion);
  var aqua  = ee.ImageCollection('MODIS/061/MYD13Q1').filterDate(eviStart, eviEnd).filterBounds(haorUnion);
  var merged = terra.merge(aqua);

  var eviGood = merged.map(function(img) {
    return img.select('EVI').multiply(0.0001).updateMask(img.select('SummaryQA').eq(0));
  }).max();

  var eviGoodMarg = merged.map(function(img) {
    return img.select('EVI').multiply(0.0001).updateMask(img.select('SummaryQA').lte(1));
  }).max();

  return {good: eviGood, goodMarg: eviGoodMarg, sceneCount: merged.size()};
}

function analyseEventSAR(cfg) {
  var asc   = computeOrbitWater(cfg.preStart, cfg.preEnd, cfg.postStart, cfg.postEnd, 'ASCENDING');
  var desc  = computeOrbitWater(cfg.preStart, cfg.preEnd, cfg.postStart, cfg.postEnd, 'DESCENDING');
  var modis = computePreEventModisEvi(cfg.eviStart, cfg.eviEnd);

  print('2. ' + cfg.label + ' S1 scenes (ASC pre/post, DESC pre/post):',
        asc.preCount, asc.postCount, desc.preCount, desc.postCount);

  var waterUnion     = asc.water.or(desc.water);
  var waterConsensus = asc.water.and(desc.water);

  var cropWaterAsc       = asc.water.and(cropFlag);
  var cropWaterDesc      = desc.water.and(cropFlag);
  var cropWaterUnion     = waterUnion.and(cropFlag);
  var cropWaterConsensus = waterConsensus.and(cropFlag);

  var goodKnown   = modis.good.mask().unmask(0);
  var goodGreen   = modis.good.gte(EVI_GREEN_MIN).unmask(0).and(goodKnown);
  var goodUnknown = goodKnown.not();
  var margGreen   = modis.goodMarg.gte(EVI_GREEN_MIN).unmask(0);

  var preVH = ee.ImageCollection([asc.preVH, desc.preVH]).mean();
  var sarCanopyProxy = preVH.gt(VH_CANOPY_MIN).unmask(0);

  var pxHa = ee.Image.pixelArea().divide(10000);
  var areaStack = ee.Image.cat([
    cropFlag.multiply(pxHa).rename('static_cropland_ha'),
    waterUnion.multiply(pxHa).rename('total_new_water_ha'),
    cropWaterAsc.multiply(pxHa).rename('asc_new_water_crop_ha'),
    cropWaterDesc.multiply(pxHa).rename('desc_new_water_crop_ha'),
    cropWaterUnion.multiply(pxHa).rename('union_new_water_crop_ha'),
    cropWaterConsensus.multiply(pxHa).rename('consensus_new_water_crop_ha'),
    cropWaterUnion.and(goodGreen).multiply(pxHa).rename('good_evi_green_lower_ha'),
    cropWaterUnion.and(goodUnknown).multiply(pxHa).rename('good_evi_unknown_ha'),
    cropWaterUnion.and(goodGreen.or(goodUnknown)).multiply(pxHa).rename('good_evi_green_upper_ha'),
    cropWaterUnion.and(margGreen).multiply(pxHa).rename('good_plus_marginal_green_ha'),
    cropWaterUnion.and(sarCanopyProxy).multiply(pxHa).rename('sar_vh_canopy_exposed_ha')
  ]);

  var districtStats = areaStack.reduceRegions({
    collection: haorDistricts,
    reducer: ee.Reducer.sum(),
    scale: SAR_SCALE,
    tileScale: 4
  }).map(function(feat) {
    var unionHa    = ee.Number(feat.get('union_new_water_crop_ha'));
    var unknownHa  = ee.Number(feat.get('good_evi_unknown_ha'));
    var unknownPct = ee.Algorithms.If(unionHa.gt(0), unknownHa.divide(unionHa).multiply(100), 0);
    return feat.select([
      'ADM2_NAME', 'static_cropland_ha', 'total_new_water_ha',
      'asc_new_water_crop_ha', 'desc_new_water_crop_ha',
      'union_new_water_crop_ha', 'consensus_new_water_crop_ha',
      'good_evi_green_lower_ha', 'good_evi_unknown_ha', 'good_evi_green_upper_ha',
      'good_plus_marginal_green_ha', 'sar_vh_canopy_exposed_ha'
    ]).set({
      'event_year': cfg.year,
      'good_evi_unknown_pct': unknownPct
    });
  });

  Map.addLayer(cropWaterUnion.selfMask(), {palette: [cfg.color]}, cfg.label + ' Cropland Flood (Union)', cfg.showDefault);

  Export.table.toDrive({
    collection: districtStats,
    description: 'Haor_7District_SAR_Exposure_' + cfg.year,
    folder: 'Haor_Fresh_Exports',
    fileNamePrefix: 'Haor_7District_SAR_Exposure_' + cfg.year,
    fileFormat: 'CSV'
  });
  return districtStats;
}

analyseEventSAR({
  year: 2017, label: '2017 Flash Flood',
  preStart:  '2017-03-01', preEnd:  '2017-03-24',
  postStart: '2017-03-25', postEnd: '2017-04-20',
  eviStart:  '2017-02-20', eviEnd:  '2017-03-25',
  color: '#d95f02', showDefault: true
});

analyseEventSAR({
  year: 2026, label: '2026 Flash Flood',
  preStart:  '2026-04-01', preEnd:  '2026-04-24',
  postStart: '2026-04-25', postEnd: '2026-05-20',
  eviStart:  '2026-03-25', eviEnd:  '2026-04-25',
  color: '#1b9e77', showDefault: false
});

// ── 5. PART B: MODIS Jan–May Phenology (2017 & 2026) ────────────────────────
function buildModisPhenologyFC(year) {
  var startDate = year + '-01-01';
  var endDate   = year + '-06-01';
  var terra = ee.ImageCollection('MODIS/061/MOD13Q1').filterDate(startDate, endDate).filterBounds(haorUnion)
    .map(function(img) { return img.set('platform', 'Terra'); });
  var aqua  = ee.ImageCollection('MODIS/061/MYD13Q1').filterDate(startDate, endDate).filterBounds(haorUnion)
    .map(function(img) { return img.set('platform', 'Aqua'); });

  return terra.merge(aqua).sort('system:time_start').map(function(img) {
    var qa = img.select('SummaryQA');
    var stack = ee.Image.cat([
      img.select('EVI').multiply(0.0001).updateMask(qa.eq(0)).updateMask(validCropland).rename('evi_good'),
      img.select('EVI').multiply(0.0001).updateMask(qa.lte(1)).updateMask(validCropland).rename('evi_good_marg'),
      img.select('NDVI').multiply(0.0001).updateMask(qa.eq(0)).updateMask(validCropland).rename('ndvi_good'),
      qa.eq(0).unmask(0).updateMask(validCropland).rename('good_qa_fraction')
    ]);
    var stats = stack.reduceRegion({
      reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 250, maxPixels: 1e9, tileScale: 4
    });
    var dt = ee.Date(img.get('system:time_start'));
    return ee.Feature(null, stats).set({
      'year': year, 'date': dt.format('YYYY-MM-dd'),
      'doy': dt.getRelative('day', 'year').add(1), 'platform': img.get('platform')
    });
  });
}

var phenoAll = buildModisPhenologyFC(2017).merge(buildModisPhenologyFC(2026));
Export.table.toDrive({
  collection: phenoAll,
  description: 'Haor_7District_MODIS_JanMay_Phenology_2017_2026',
  folder: 'Haor_Fresh_Exports',
  fileNamePrefix: 'Haor_7District_MODIS_JanMay_Phenology_2017_2026',
  fileFormat: 'CSV'
});

// ── 6. PART C: CHIRPS Daily Rainfall (7-District Basin Mean) ────────────────
function buildChirpsDailyFC(year, startStr, endExclusiveStr) {
  var col = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY')
    .filterDate(startStr, endExclusiveStr).filterBounds(haorUnion);

  var totalMean = col.select('precipitation').sum().reduceRegion({
    reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 5566, maxPixels: 1e8
  }).get('precipitation');
  print('3. CHIRPS 7-district total (' + year + '):', totalMean);

  return col.map(function(img) {
    var dt = ee.Date(img.get('system:time_start')).format('YYYY-MM-dd');
    var basinMean = img.select('precipitation').reduceRegion({
      reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 5566, maxPixels: 1e8
    }).get('precipitation');
    return ee.Feature(null, {'year': year, 'date': dt, 'basin_mean_rain_mm': basinMean});
  });
}

var chirpsAll = buildChirpsDailyFC(2017, '2017-03-25', '2017-04-21')
  .merge(buildChirpsDailyFC(2026, '2026-04-25', '2026-05-21'));

Export.table.toDrive({
  collection: chirpsAll,
  description: 'Haor_7District_CHIRPS_Daily_2017_2026',
  folder: 'Haor_Fresh_Exports',
  fileNamePrefix: 'Haor_7District_CHIRPS_Daily_2017_2026',
  fileFormat: 'CSV'
});
