/*******************************************************************
 * ASPRS GeoChallenge 2026 - Chip Fire, Florida (test fire)
 * Download pre- and post-fire Sentinel-2 images (12 bands)
 * Extent: MTBS burn boundary, event FL2751908119020180204
 *         (27.519 N, 81.190 W; ignition 2018-02-04)
 *******************************************************************/

// ================= 1. SETTINGS =================
var FIRE_ASSET = 'projects/saz001/assets/chip_mtbs';   // <-- your uploaded asset
var SITE       = 'chip';
var IGNITION   = '2018-02-04';                         // from the MTBS event ID
var CONTAINED  = '2018-02-11';                         // estimate: ignition + 7 days
var USE_L1C    = false;  // true = top-of-atmosphere (L1C) if L2A has no scenes

var PRE_DAYS   = 35;                   // pre-fire window length, days
var POST_DAYS  = 30;                   // post-fire window length, days
var BUFFER_M   = 2000;                 // margin around the perimeter, metres
var MAX_CLOUD  = 40;                   // scene-level cloud filter, percent
var CRS        = 'EPSG:32617';         // WGS 84 / UTM zone 17N
var SCALE_M    = 20;                   // output pixel size, metres
var DRIVE_DIR  = 'GeoChallenge';

// Date windows (end dates are exclusive)
var ign        = ee.Date(IGNITION);
var PRE_START  = ign.advance(-PRE_DAYS, 'day');
var PRE_END    = ign;
var POST_START = ee.Date(CONTAINED).advance(1, 'day');
var POST_END   = POST_START.advance(POST_DAYS, 'day');

// ================= 2. AREA OF INTEREST =================
var fire = ee.FeatureCollection(FIRE_ASSET);
var aoi  = fire.geometry().bounds().buffer(BUFFER_M).bounds();
print('Features in shapefile (expect 1):', fire.size());
print('Bounding box:', aoi);

// ================= 3. SENTINEL-2 COMPOSITES =================
var BANDS = ['B1','B2','B3','B4','B5','B6','B7','B8','B8A','B9','B11','B12'];
var COLLECTION = USE_L1C ? 'COPERNICUS/S2_HARMONIZED' : 'COPERNICUS/S2_SR_HARMONIZED';
print('Collection:', COLLECTION);

// L2A: clear pixels from the scene classification layer (SCL)
function maskL2A(img) {
  var scl = img.select('SCL');
  var clear = scl.neq(0)     // no data
    .and(scl.neq(1))         // saturated or defective
    .and(scl.neq(3))         // cloud shadow
    .and(scl.neq(8))         // cloud, medium probability
    .and(scl.neq(9))         // cloud, high probability
    .and(scl.neq(10))        // thin cirrus
    .and(scl.neq(11));       // snow or ice
  return img.updateMask(clear).select(BANDS);
}

// L1C: clear pixels from the QA60 band (bit 10 = opaque cloud, bit 11 = cirrus)
function maskL1C(img) {
  var qa = img.select('QA60');
  var clear = qa.bitwiseAnd(1 << 10).eq(0).and(qa.bitwiseAnd(1 << 11).eq(0));
  return img.updateMask(clear).select(BANDS);
}

// Median of all clear observations in a date window
function composite(start, end, label) {
  var col = ee.ImageCollection(COLLECTION)
    .filterBounds(aoi)
    .filterDate(start, end)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', MAX_CLOUD));
  print(label + ' window:', start.format('YYYY-MM-dd'), end.format('YYYY-MM-dd'));
  print(label + ' scenes:', col.size());
  return col.map(USE_L1C ? maskL1C : maskL2A).median().clip(aoi);
}

var pre  = composite(PRE_START,  PRE_END,  'Pre-fire');
var post = composite(POST_START, POST_END, 'Post-fire');

// ================= 4. VISUAL CHECK =================
var swirVis = {bands: ['B12','B8A','B4'], min: 0, max: 4000};
Map.centerObject(aoi, 11);
Map.addLayer(pre,  swirVis, 'Pre-fire (SWIR-NIR-Red)');
Map.addLayer(post, swirVis, 'Post-fire (SWIR-NIR-Red)');
Map.addLayer(fire.style({color: 'red', fillColor: '00000000', width: 2}), {}, 'MTBS perimeter');
Map.addLayer(ee.Image().paint(aoi, 1, 2), {palette: ['yellow']}, 'Bounding box');

// ================= 5. EXPORT TO GOOGLE DRIVE =================
function exportImage(img, label) {
  Export.image.toDrive({
    image: img.toUint16(),
    description: SITE + '_S2_' + label,
    folder: DRIVE_DIR,
    region: aoi,
    scale: SCALE_M,
    crs: CRS,
    maxPixels: 1e10
  });
}
exportImage(pre,  'pre');
exportImage(post, 'post');