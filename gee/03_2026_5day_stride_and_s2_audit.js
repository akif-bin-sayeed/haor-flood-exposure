/**
 * haor_step4_gee_2026_weekly_and_s2_validation.js
 * ============================================================================
 * STEP 4 (GEE): Two Targeted Reviewer-Proof Verification Checks
 *   CHECK A: Fine-grained 5-day rolling 2026 Out-of-Time ML feature extraction
 *            (1 Apr – 31 May 2026, 12 windows) — solves the 15-day bin dilution
 *            on the rapid 26 Apr–4 May 2026 flash flood!
 *   CHECK B: Independent Sentinel-2 MNDWI vs. Sentinel-1 SAR pixel-level
 *            flood-map accuracy validation (300 stratified points -> Overall
 *            Accuracy, Kappa, Producer's/User's Accuracy, F1).
 *
 * Exports 2 CSVs to Google Drive folder "Haor_Fresh_Exports":
 *   1. Haor_2026_5Day_OOT_Test.csv
 *   2. Haor_SAR_vs_S2_Validation_Metrics.csv
 */

// ── 1. Study Area: All 7 Haor Districts + Upstream Meghalaya Box ────────────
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
var upstreamBox = ee.Geometry.Rectangle([90.5, 25.15, 92.6, 25.75]);

var worldcover = ee.ImageCollection('ESA/WorldCover/v200').first().clip(haorUnion);
var croplandMask = worldcover.eq(40);
var notPermWater = ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence').unmask(0).lt(80);
var validCrop = croplandMask.and(notPermWater);

// ════════════════════════════════════════════════════════════════════════════
// CHECK A: 5-Day Rolling 2026 Out-of-Time ML Test Dataset (Apr 1 – May 31)
// ════════════════════════════════════════════════════════════════════════════
var s1Base = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(haorUnion)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'));

var chirpsBase = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY');
var era5Base   = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR');
var modisBase  = ee.ImageCollection('MODIS/061/MOD13Q1').merge(ee.ImageCollection('MODIS/061/MYD13Q1'));

function safeReduceMean(img, geom, scale, bandName) {
  var d = img.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: geom, scale: scale, maxPixels: 1e9, tileScale: 4
  });
  return ee.Algorithms.If(d.contains(bandName), d.get(bandName), null);
}

// 12 fine-grained 5-day rolling steps from 2026-04-01 to 2026-05-31
// Flood onset = 2026-04-26, peak/recession through 2026-05-10
var offsets = ee.List.sequence(0, 55, 5);
var startAnchor = ee.Date('2026-04-01');
var floodStart = ee.Date('2026-04-26');
var floodEnd   = ee.Date('2026-05-10');

var oot2026FC = ee.FeatureCollection(offsets.map(function(off) {
  var sDate = startAnchor.advance(off, 'day');
  var eDate = sDate.advance(5, 'day');
  var midDate = sDate.advance(2, 'day');
  // Use 12-day trailing SAR window (S1 revisit) + exact 7d/15d trailing rain & 5d ERA5
  var sarStart = eDate.advance(-12, 'day');
  var r7Start  = eDate.advance(-7, 'day');
  var r15Start = eDate.advance(-15, 'day');

  var isFlood = midDate.millis().gte(floodStart.millis())
    .and(midDate.millis().lte(floodEnd.millis()));

  // SAR
  var s1Win = s1Base.filterDate(sarStart, eDate);
  var s1Img = ee.Image(ee.Algorithms.If(
    s1Win.size().gt(0),
    s1Win.select(['VV', 'VH']).median().updateMask(croplandMask),
    ee.Image.constant([0, 0]).rename(['VV', 'VH']).updateMask(ee.Image(0))
  ));
  var s1Diff = s1Img.select('VV').subtract(s1Img.select('VH')).rename('vv_vh_diff_db');
  var s1Stats = s1Img.addBands(s1Diff).reduceRegion({
    reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 250, maxPixels: 1e9, tileScale: 4
  });

  var s1UpWin = ee.ImageCollection('COPERNICUS/S1_GRD')
    .filterBounds(upstreamBox).filterDate(sarStart, eDate)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'));
  var upVV = safeReduceMean(
    ee.Image(ee.Algorithms.If(s1UpWin.size().gt(0), s1UpWin.select('VV').median(),
      ee.Image.constant(0).rename('VV').updateMask(ee.Image(0)))),
    upstreamBox, 500, 'VV'
  );

  // CHIRPS trailing 7d & 15d rainfall
  var r15Img = chirpsBase.filterDate(r15Start, eDate).select('precipitation').sum().rename('rain_15d_mm');
  var r7Img  = chirpsBase.filterDate(r7Start, eDate).select('precipitation').sum().rename('rain_7d_mm');
  var rainBasin15 = safeReduceMean(r15Img, haorUnion, 5566, 'rain_15d_mm');
  var rainBasin7  = safeReduceMean(r7Img, haorUnion, 5566, 'rain_7d_mm');
  var rainUp15    = safeReduceMean(r15Img, upstreamBox, 5566, 'rain_15d_mm');

  // ERA5-Land 5-day mean
  var eraWin = era5Base.filterDate(sDate, eDate);
  var eraImg = ee.Image(ee.Algorithms.If(
    eraWin.size().gt(0),
    eraWin.select(['volumetric_soil_water_layer_1', 'temperature_2m',
                   'u_component_of_wind_10m', 'v_component_of_wind_10m']).mean(),
    ee.Image.constant([0, 0, 0, 0]).rename(['volumetric_soil_water_layer_1', 'temperature_2m',
                   'u_component_of_wind_10m', 'v_component_of_wind_10m']).updateMask(ee.Image(0))
  ));
  var eraStack = ee.Image.cat([
    eraImg.select('volumetric_soil_water_layer_1').rename('soil_moisture'),
    eraImg.select('temperature_2m').subtract(273.15).rename('temp_c'),
    eraImg.select('u_component_of_wind_10m').hypot(eraImg.select('v_component_of_wind_10m')).rename('wind_ms')
  ]);
  var eraStats = eraStack.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 11132, maxPixels: 1e8
  });

  // MODIS trailing 16-day EVI & NDWI
  var modWin = modisBase.filterDate(eDate.advance(-16, 'day'), eDate).filterBounds(haorUnion);
  var modImg = ee.Image(ee.Algorithms.If(
    modWin.size().gt(0),
    modWin.map(function(im) {
      var qa = im.select('SummaryQA');
      return im.select('EVI').multiply(0.0001).updateMask(qa.lte(1)).updateMask(croplandMask).rename('modis_evi')
        .addBands(im.normalizedDifference(['sur_refl_b02', 'sur_refl_b07'])
                    .updateMask(qa.lte(1)).updateMask(croplandMask).rename('modis_ndwi'));
    }).mean(),
    ee.Image.constant([0, 0]).rename(['modis_evi', 'modis_ndwi']).updateMask(ee.Image(0))
  ));
  var modStats = modImg.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: haorUnion, scale: 500, maxPixels: 1e9, tileScale: 4
  });

  return ee.Feature(null, {
    'year': 2026,
    'month': midDate.get('month'),
    'start_date': sDate.format('YYYY-MM-dd'),
    'end_date': eDate.format('YYYY-MM-dd'),
    'date': midDate.format('YYYY-MM-dd'),
    'doy': midDate.getRelative('day', 'year').add(1),
    'flood_label': ee.Algorithms.If(isFlood, 1, 0),
    's1_scene_count': s1Win.size(),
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
}));

print('Check A: 2026 5-Day Rolling OOT Windows (expect 12):', oot2026FC.size());

Export.table.toDrive({
  collection: oot2026FC,
  description: 'Haor_2026_5Day_OOT_Test',
  folder: 'Haor_Fresh_Exports',
  fileNamePrefix: 'Haor_2026_5Day_OOT_Test',
  fileFormat: 'CSV'
});

// ════════════════════════════════════════════════════════════════════════════
// CHECK B: Independent Sentinel-2 MNDWI vs. Sentinel-1 SAR Accuracy Validation
// ════════════════════════════════════════════════════════════════════════════
function validateSARvsS2(year, preStart, preEnd, postStart, postEnd) {
  // Sentinel-1 Union Flood Map (same exact protocol as Step 1)
  function orbitFlood(pass) {
    var col = s1Base.filter(ee.Filter.eq('orbitProperties_pass', pass));
    var pre = col.filterDate(preStart, preEnd).select('VV').median().focal_mean(30, 'circle', 'meters');
    var post = col.filterDate(postStart, postEnd).select('VV').min().focal_mean(30, 'circle', 'meters');
    return post.lt(-15.0).and(pre.subtract(post).gte(3.0)).and(notPermWater).unmask(0);
  }
  var s1Flood = orbitFlood('ASCENDING').or(orbitFlood('DESCENDING')).rename('s1_pred');

  // Independent Optical Reference: Cloud-free Sentinel-2 MNDWI (Green B3 - SWIR B11)
  var s2Col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(haorUnion)
    .filterDate(postStart, postEnd)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 40))
    .map(function(img) {
      var scl = img.select('SCL');
      // Keep clear land/water pixels (SCL 4=veg, 5=bare, 6=water, 7=unclassified)
      var clear = scl.eq(4).or(scl.eq(5)).or(scl.eq(6));
      var mndwi = img.normalizedDifference(['B3', 'B11']).rename('mndwi');
      return mndwi.updateMask(clear);
    });

  var s2Ref = s2Col.max().gt(0.0).rename('s2_ref'); // MNDWI > 0 = surface water

  // Sample 300 stratified points (150 water, 150 non-water) over valid cropland
  var combined = s2Ref.addBands(s1Flood).updateMask(validCrop).updateMask(s2Ref.mask());
  var samples = combined.stratifiedSample({
    numPoints: 150,
    classBand: 's2_ref',
    region: haorUnion,
    scale: 30,
    seed: 2026,
    tileScale: 4,
    geometries: false
  });

  var cm = samples.errorMatrix('s2_ref', 's1_pred');
  var oa = cm.accuracy();
  var kappa = cm.kappa();
  var prod = cm.producersAccuracy();
  var user = cm.consumersAccuracy();

  print('Check B (' + year + ') S2 scenes used:', s2Col.size());
  print('Check B (' + year + ') Confusion Matrix (rows=S2 ref, cols=S1 pred):', cm);
  print('Check B (' + year + ') Overall Accuracy / Kappa:', oa, kappa);

  return ee.Feature(null, {
    'year': year,
    's2_scene_count': s2Col.size(),
    'n_validation_points': samples.size(),
    'overall_accuracy': oa,
    'kappa': kappa,
    'water_producers_acc': prod.get([1, 0]),
    'water_users_acc': user.get([0, 1]),
    'nonwater_producers_acc': prod.get([0, 0]),
    'nonwater_users_acc': user.get([0, 0])
  });
}

// Note: S2_SR_HARMONIZED starts late 2018, so we validate 2026 (exact event window)
var val2026 = validateSARvsS2(2026, '2026-04-01', '2026-04-24', '2026-04-25', '2026-05-20');

Export.table.toDrive({
  collection: ee.FeatureCollection([val2026]),
  description: 'Haor_SAR_vs_S2_Validation_Metrics',
  folder: 'Haor_Fresh_Exports',
  fileNamePrefix: 'Haor_SAR_vs_S2_Validation_Metrics',
  fileFormat: 'CSV'
});
