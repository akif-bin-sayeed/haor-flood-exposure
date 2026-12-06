/**
 * haor_step9_gee_gold_standard_checks.js
 * ============================================================================
 * STEP 9 (GEE): Gold-Standard Reviewer Defense Suite (Closes R1.2, R1.3, R1.4, R1.5, R1.7, R2.7)
 * NOTE: Zero heavy print() calls so it NEVER hits "Too many concurrent aggregations".
 * Click RUN -> go to Tasks tab -> click RUN on all 4 tasks (~2-3 min total).
 *
 * Exports 4 CSVs to Google Drive folder "Haor_Gold_Exports":
 *   1. Table_S8_30m_Scale_Order_and_Compositing.csv
 *      - Native 30 m Truncated 2026 (10 May), 30/50/100 m scale curve,
 *        Filter-then-Min vs Min-then-Filter, 10th-percentile composite,
 *        and Wetland-inclusive upper-bound mask (WorldCover 40 + 90).
 *   2. Table_S9_S2_Domain_and_Strict_Ref.csv
 *      - In-domain vs Out-of-domain SAR prevalence (78%/89% flood enrichment audit),
 *        Stricter S2 optical reference (post MNDWI>0 & NDVI<0.25 & pre MNDWI<=-0.05),
 *        and Dynamic World (water + flooded_vegetation) cross-check at 30 m.
 *   3. Table_S10_MODIS_DetailedQA_Decode.csv
 *      - Bit-level DetailedQA decode of MODIS SummaryQA=1 (Marginal) flooded pixels
 *        in 2017 & 2026 (Aerosol high, Adjacent cloud, Mixed cloud, Shadow).
 *   4. Table_S11_Upstream_and_MultiProduct_Rain.csv
 *      - 7-district Haor basin vs Meghalaya-Barak upstream box rainfall across
 *        CHIRPS & ERA5-Land (9-day event, full window, post-event, 30-day antecedent).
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
var upstreamBox = ee.Geometry.Rectangle([90.5, 24.8, 93.0, 25.8]);

var worldcover = ee.ImageCollection('ESA/WorldCover/v200').first().clip(haorUnion);
var notPermWater = ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence').unmask(0).lt(80);
var cropFlag = worldcover.eq(40).and(notPermWater).unmask(0);
var cropWetFlag = worldcover.eq(40).or(worldcover.eq(90)).and(notPermWater).unmask(0);
var pxHa = ee.Image.pixelArea().divide(10000);

var s1Base = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(haorUnion)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'));

function sarMasks(preS, preE, postS, postE, mode) {
  function passMask(pass) {
    var col = s1Base.filter(ee.Filter.eq('orbitProperties_pass', pass));
    var pre, post;
    if (mode === 'filter_then_min') {
      pre  = col.filterDate(preS, preE).select('VV')
        .map(function(i){ return i.focal_mean(30, 'circle', 'meters'); }).median();
      post = col.filterDate(postS, postE).select('VV')
        .map(function(i){ return i.focal_mean(30, 'circle', 'meters'); }).min();
    } else if (mode === 'p10') {
      pre  = col.filterDate(preS, preE).select('VV').median().focal_mean(30, 'circle', 'meters');
      post = col.filterDate(postS, postE).select('VV').reduce(ee.Reducer.percentile([10]))
        .rename('VV').focal_mean(30, 'circle', 'meters');
    } else {
      // Primary: min_then_filter
      pre  = col.filterDate(preS, preE).select('VV').median().focal_mean(30, 'circle', 'meters');
      post = col.filterDate(postS, postE).select('VV').min().focal_mean(30, 'circle', 'meters');
    }
    return post.lt(-15.0).and(pre.subtract(post).gte(3.0)).and(notPermWater).unmask(0);
  }
  var asc = passMask('ASCENDING');
  var desc = passMask('DESCENDING');
  return { asc: asc, desc: desc, union: asc.or(desc), consensus: asc.and(desc) };
}

function sumHa(binMask, baseMask, scale) {
  return binMask.and(baseMask).multiply(pxHa).rename('ha').reduceRegion({
    reducer: ee.Reducer.sum(), geometry: haorUnion, scale: scale, maxPixels: 1e10, tileScale: 8
  }).get('ha');
}

// ============================================================================
// 1. TABLE S8: 30m Native Truncation, Scale Curve, Order-of-Ops, P10 & Wetland Mask
// ============================================================================
var s8Configs = [
  // Scale curve + native 30m 10-May truncation
  {tag: 'Primary_2017_30m',       yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-25', postE: '2017-04-20', mode: 'min_then_filter', mask: 'crop', sc: 30},
  {tag: 'Primary_2017_50m',       yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-25', postE: '2017-04-20', mode: 'min_then_filter', mask: 'crop', sc: 50},
  {tag: 'Primary_2017_100m',      yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-25', postE: '2017-04-20', mode: 'min_then_filter', mask: 'crop', sc: 100},
  {tag: 'Primary_2026_30m',       yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-20', mode: 'min_then_filter', mask: 'crop', sc: 30},
  {tag: 'Primary_2026_50m',       yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-20', mode: 'min_then_filter', mask: 'crop', sc: 50},
  {tag: 'Primary_2026_100m',      yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-20', mode: 'min_then_filter', mask: 'crop', sc: 100},
  {tag: 'Trunc10May_2026_30m',    yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-10', mode: 'min_then_filter', mask: 'crop', sc: 30},
  // Order of operations: Filter-then-Min at 30m
  {tag: 'FilterThenMin_2017_30m', yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-25', postE: '2017-04-20', mode: 'filter_then_min', mask: 'crop', sc: 30},
  {tag: 'FilterThenMin_2026_30m', yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-20', mode: 'filter_then_min', mask: 'crop', sc: 30},
  // 10th-percentile composite at 30m
  {tag: 'P10_Composite_2017_30m', yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-25', postE: '2017-04-20', mode: 'p10',             mask: 'crop', sc: 30},
  {tag: 'P10_Composite_2026_30m', yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-20', mode: 'p10',             mask: 'crop', sc: 30},
  // Wetland-inclusive upper-bound mask (WC 40 + 90) at 30m
  {tag: 'CropPlusWet_2017_30m',   yr: 2017, preS: '2017-03-01', preE: '2017-03-24', postS: '2017-03-25', postE: '2017-04-20', mode: 'min_then_filter', mask: 'cropwet', sc: 30},
  {tag: 'CropPlusWet_2026_30m',   yr: 2026, preS: '2026-04-01', preE: '2026-04-24', postS: '2026-04-25', postE: '2026-05-20', mode: 'min_then_filter', mask: 'cropwet', sc: 30}
];

var s8FC = ee.FeatureCollection(s8Configs.map(function(c) {
  var m = sarMasks(c.preS, c.preE, c.postS, c.postE, c.mode);
  var bm = (c.mask === 'cropwet') ? cropWetFlag : cropFlag;
  return ee.Feature(null, {
    'config': c.tag, 'year': c.yr, 'scale_m': c.sc, 'mode': c.mode, 'mask': c.mask,
    'union_ha': sumHa(m.union, bm, c.sc),
    'consensus_ha': sumHa(m.consensus, bm, c.sc)
  });
}));

Export.table.toDrive({
  collection: s8FC,
  description: 'Table_S8_30m_Scale_Order_and_Compositing',
  folder: 'Haor_Gold_Exports',
  fileNamePrefix: 'Table_S8_30m_Scale_Order_and_Compositing',
  fileFormat: 'CSV'
});

// ============================================================================
// 2. TABLE S9: S2 Domain Enrichment, Strict Optical Reference & Dynamic World
// ============================================================================
var csPlus = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var s2Col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(haorUnion)
  .linkCollection(csPlus, ['cs_cdf']);

function s2Indices(startStr, endStr) {
  var col = s2Col.filterDate(startStr, endStr).map(function(img) {
    var clear = img.select('cs_cdf').gte(0.60);
    var mndwi = img.normalizedDifference(['B3', 'B11']).rename('mndwi');
    var ndvi  = img.normalizedDifference(['B8', 'B4']).rename('ndvi');
    return mndwi.addBands(ndvi).updateMask(clear);
  });
  return {
    mndwi_max: col.select('mndwi').max(),
    mndwi_med: col.select('mndwi').median(),
    ndvi_min:  col.select('ndvi').min(),
    valid:     col.select('mndwi').count().gt(0)
  };
}

var s2Pre  = s2Indices('2026-04-01', '2026-04-24');
var s2Post = s2Indices('2026-04-25', '2026-05-15');
var s2Domain = cropFlag.and(s2Pre.valid).and(s2Post.valid).unmask(0);
var outDomain = cropFlag.and(s2Domain.not()).unmask(0);

// Strict optical reference: post MNDWI > 0, post NDVI < 0.25, pre MNDWI <= -0.05
var refStrict = s2Post.mndwi_max.gt(0).and(s2Post.ndvi_min.lt(0.25))
  .and(s2Pre.mndwi_med.lte(-0.05)).and(s2Domain).unmask(0);

// Dynamic World cross-check: new water (class 0) or flooded_vegetation (class 3)
var dw = ee.ImageCollection('GOOGLE/DYNAMICWORLD/V1').filterBounds(haorUnion);
var dwPre  = dw.filterDate('2026-04-01', '2026-04-24').select('label').mode();
var dwPost = dw.filterDate('2026-04-25', '2026-05-15').select('label').mode();
var dwValid = dwPre.mask().and(dwPost.mask()).and(cropFlag).unmask(0);
var dwPreW  = dwPre.eq(0).or(dwPre.eq(3));
var dwPostW = dwPost.eq(0).or(dwPost.eq(3));
var refDW   = dwPostW.and(dwPreW.not()).and(dwValid).unmask(0);

var sar26 = sarMasks('2026-04-01', '2026-04-24', '2026-04-25', '2026-05-20', 'min_then_filter');

function evalConfusion(tag, predMask, refMask, domainMask) {
  var tp = predMask.and(refMask).and(domainMask);
  var fp = predMask.and(refMask.not()).and(domainMask);
  var fn = predMask.not().and(refMask).and(domainMask);
  var tn = predMask.not().and(refMask.not()).and(domainMask);
  var stacked = ee.Image.cat([
    tp.multiply(pxHa).rename('TP_ha'),
    fp.multiply(pxHa).rename('FP_ha'),
    fn.multiply(pxHa).rename('FN_ha'),
    tn.multiply(pxHa).rename('TN_ha'),
    domainMask.multiply(pxHa).rename('Domain_ha')
  ]);
  var stats = stacked.reduceRegion({
    reducer: ee.Reducer.sum(), geometry: haorUnion, scale: 30, maxPixels: 1e10, tileScale: 8
  });
  return ee.Feature(null, stats).set('audit_tag', tag);
}

var s9FC = ee.FeatureCollection([
  evalConfusion('Strict_S2_vs_SAR_Consensus', sar26.consensus, refStrict, s2Domain),
  evalConfusion('Strict_S2_vs_SAR_Union',     sar26.union,     refStrict, s2Domain),
  evalConfusion('DynamicWorld_vs_SAR_Consensus', sar26.consensus, refDW, dwValid),
  evalConfusion('DynamicWorld_vs_SAR_Union',     sar26.union,     refDW, dwValid),
  ee.Feature(null, {
    'audit_tag': 'OutOfDomain_SAR_Prevalence',
    'Domain_ha': outDomain.multiply(pxHa).reduceRegion({reducer: ee.Reducer.sum(), geometry: haorUnion, scale: 30, maxPixels: 1e10, tileScale: 8}).get('area'),
    'TP_ha': sumHa(sar26.union, outDomain, 30),      // SAR Union outside S2 domain
    'FP_ha': sumHa(sar26.consensus, outDomain, 30),  // SAR Consensus outside S2 domain
    'FN_ha': 0, 'TN_ha': 0
  })
]);

Export.table.toDrive({
  collection: s9FC,
  description: 'Table_S9_S2_Domain_and_Strict_Ref',
  folder: 'Haor_Gold_Exports',
  fileNamePrefix: 'Table_S9_S2_Domain_and_Strict_Ref',
  fileFormat: 'CSV'
});

// ============================================================================
// 3. TABLE S10: MODIS DetailedQA Bit-Decode inside SummaryQA = 1 (Marginal)
// ============================================================================
var modisCol = ee.ImageCollection('MODIS/061/MOD13Q1').filterBounds(haorUnion);

function decodeModisMarginal(yr, preS, preE, postS, postE, modS, modE) {
  var sar = sarMasks(preS, preE, postS, postE, 'min_then_filter');
  var floodedCrop = sar.union.and(cropFlag);
  // Most recent pre-event composite (matching primary pipeline)
  var mImg = modisCol.filterDate(modS, modE).sort('system:time_start', false).first();
  var sqa = mImg.select('SummaryQA');
  var dqa = mImg.select('DetailedQA').toInt();
  var margFlood = floodedCrop.and(sqa.eq(1));

  // MOD13Q1 DetailedQA bit definitions (USGS LP DAAC v6.1):
  // Bits 6-7: Aerosol quantity (00=Climatology, 01=Low, 10=Intermediate, 11=High)
  // Bit 8:    Adjacent cloud detected (1=Yes)
  // Bit 10:   Mixed clouds (1=Yes)
  // Bit 15:   Possible shadow (1=Yes)
  var aeroHigh  = dqa.rightShift(6).bitwiseAnd(3).eq(3);
  var aeroInt   = dqa.rightShift(6).bitwiseAnd(3).eq(2);
  var adjCloud  = dqa.rightShift(8).bitwiseAnd(1).eq(1);
  var mixCloud  = dqa.rightShift(10).bitwiseAnd(1).eq(1);
  var shadow    = dqa.rightShift(15).bitwiseAnd(1).eq(1);
  var anyCloud  = adjCloud.or(mixCloud).or(shadow);

  var stacked = ee.Image.cat([
    floodedCrop.multiply(pxHa).rename('total_flooded_ha'),
    margFlood.multiply(pxHa).rename('marginal_qa1_ha'),
    margFlood.and(adjCloud).multiply(pxHa).rename('adj_cloud_ha'),
    margFlood.and(mixCloud).multiply(pxHa).rename('mixed_cloud_ha'),
    margFlood.and(shadow).multiply(pxHa).rename('shadow_ha'),
    margFlood.and(anyCloud).multiply(pxHa).rename('any_cloud_or_shadow_ha'),
    margFlood.and(aeroHigh).multiply(pxHa).rename('aerosol_high_ha'),
    margFlood.and(aeroInt).multiply(pxHa).rename('aerosol_interm_ha')
  ]);
  var stats = stacked.reduceRegion({
    reducer: ee.Reducer.sum(), geometry: haorUnion, scale: 100, maxPixels: 1e9, tileScale: 4
  });
  return ee.Feature(null, stats).set({'year': yr, 'modis_window': modS + '_to_' + modE});
}

var s10FC = ee.FeatureCollection([
  decodeModisMarginal(2017, '2017-03-01', '2017-03-24', '2017-03-25', '2017-04-20', '2017-02-20', '2017-03-25'),
  decodeModisMarginal(2026, '2026-04-01', '2026-04-24', '2026-04-25', '2026-05-20', '2026-03-25', '2026-04-25')
]);

Export.table.toDrive({
  collection: s10FC,
  description: 'Table_S10_MODIS_DetailedQA_Decode',
  folder: 'Haor_Gold_Exports',
  fileNamePrefix: 'Table_S10_MODIS_DetailedQA_Decode',
  fileFormat: 'CSV'
});

// ============================================================================
// 4. TABLE S11: Multi-Product Rainfall (CHIRPS & ERA5-Land) — Basin vs Upstream
// ============================================================================
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY');
var era5   = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR');

function rainStats(tag, yr, startS, endS, geom, geomName) {
  var cSum = chirps.filterDate(startS, endS).select('precipitation').sum()
    .reduceRegion({reducer: ee.Reducer.mean(), geometry: geom, scale: 5000, maxPixels: 1e9})
    .get('precipitation');
  var eSum = era5.filterDate(startS, endS).select('total_precipitation_sum').sum().multiply(1000)
    .reduceRegion({reducer: ee.Reducer.mean(), geometry: geom, scale: 11000, maxPixels: 1e9})
    .get('total_precipitation_sum');
  var smMean = era5.filterDate(startS, endS).select('volumetric_soil_water_layer_1').mean()
    .reduceRegion({reducer: ee.Reducer.mean(), geometry: geom, scale: 11000, maxPixels: 1e9})
    .get('volumetric_soil_water_layer_1');
  return ee.Feature(null, {
    'window_tag': tag, 'year': yr, 'region': geomName,
    'start': startS, 'end': endS,
    'chirps_mm': cSum, 'era5_mm': eSum, 'era5_soil_moisture': smMean
  });
}

var rainJobs = [
  {t: 'Event_9d',      y: 2017, s: '2017-03-28', e: '2017-04-06'},
  {t: 'Event_9d',      y: 2026, s: '2026-04-26', e: '2026-05-05'},
  {t: 'Full_Window',   y: 2017, s: '2017-03-25', e: '2017-04-21'},
  {t: 'Full_Window',   y: 2026, s: '2026-04-25', e: '2026-05-21'},
  {t: 'PostEvent',     y: 2017, s: '2017-04-06', e: '2017-04-21'},
  {t: 'PostEvent',     y: 2026, s: '2026-05-05', e: '2026-05-21'},
  {t: 'Antecedent_30d',y: 2017, s: '2017-02-26', e: '2017-03-28'},
  {t: 'Antecedent_30d',y: 2026, s: '2026-03-27', e: '2026-04-26'}
];

var s11List = [];
rainJobs.forEach(function(j) {
  s11List.push(rainStats(j.t, j.y, j.s, j.e, haorUnion, 'Haor_7Districts'));
  s11List.push(rainStats(j.t, j.y, j.s, j.e, upstreamBox, 'Meghalaya_Barak_Upstream'));
});

Export.table.toDrive({
  collection: ee.FeatureCollection(s11List),
  description: 'Table_S11_Upstream_and_MultiProduct_Rain',
  folder: 'Haor_Gold_Exports',
  fileNamePrefix: 'Table_S11_Upstream_and_MultiProduct_Rain',
  fileFormat: 'CSV'
});

print('Step 9 Gold-Standard GEE script loaded. Go to Tasks tab and click RUN on all 4 tasks!');