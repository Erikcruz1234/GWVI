// ============================================================
//  ESTUDIO DE GLACIARES PERÚ — Google Earth Engine v2
//  LST MODIS · NDVI Landsat · Precipitación ERA5-Land · DEM SRTM
// ============================================================

var DRIVE_FOLDER = 'GEE_Glaciares_Peru';
var YEAR_START   = 2000;
var YEAR_END     = 2024;
var SCALE_LST    = 1000;
var SCALE_NDVI_CSV = 500;
var SCALE_PRECIP = 27830;
var SCALE_DEM    = 30;
var CRS          = 'EPSG:32718';

// Requiere subir como assets los shapefiles de cuencas por vertiente
// generados por 01_filtrar_exportar_vertientes.R
var amazonas = ee.FeatureCollection('projects/TU_PROYECTO/assets/cuencas_amazonas_utm18s');
var pacifico = ee.FeatureCollection('projects/TU_PROYECTO/assets/cuencas_pacifico_utm18s');
var titicaca = ee.FeatureCollection('projects/TU_PROYECTO/assets/cuencas_titicaca_utm18s');
var allBasins = amazonas.merge(pacifico).merge(titicaca);
var roi = allBasins.geometry().bounds();

// ── LST MODIS (MOD11A2 v061) ──────────────────────────────────
var lstC = ee.ImageCollection('MODIS/061/MOD11A2')
  .select('LST_Day_1km')
  .filterDate(YEAR_START + '-01-01', YEAR_END + '-12-31')
  .filterBounds(roi)
  .map(function(img) {
    return img.multiply(0.02).subtract(273.15).rename('LST_C')
      .copyProperties(img, ['system:time_start']);
  });

var lstAnnual = ee.ImageCollection(
  ee.List.sequence(YEAR_START, YEAR_END).map(function(y) {
    var yr = ee.Number(y);
    var mean = lstC.filterDate(ee.Date.fromYMD(yr, 1, 1), ee.Date.fromYMD(yr.add(1), 1, 1))
      .mean().rename('LST_C');
    return mean.addBands(ee.Image.constant(yr.subtract(YEAR_START)).float().rename('t'))
      .select(['t', 'LST_C']).set('year', yr);
  })
);
var lstTrend = lstAnnual.reduce(ee.Reducer.linearFit());

var lstTrendByBasin = lstTrend.select('scale').rename('LST_tendencia_C_anio')
  .reduceRegions({collection: allBasins.select(['CODIGO','NOMBRE','VERTIENTE','AREA_KM2']),
                  reducer: ee.Reducer.mean(), scale: SCALE_LST, crs: CRS});

Export.table.toDrive({collection: lstTrendByBasin, description: 'LST_tendencia_por_cuenca',
  folder: DRIVE_FOLDER, fileNamePrefix: 'LST_MODIS_tendencia_por_cuenca', fileFormat: 'CSV'});

// ── NDVI Landsat 5/7/8/9, estación seca (mayo-sep) ────────────
function maskQA(img) {
  var qa = img.select('QA_PIXEL');
  return img.updateMask(qa.bitwiseAnd(1 << 3).eq(0).and(qa.bitwiseAnd(1 << 4).eq(0)));
}
function ndviL57(img) {
  return maskQA(img).addBands(img.normalizedDifference(['SR_B4','SR_B3']).rename('NDVI'))
    .select('NDVI').copyProperties(img, ['system:time_start']);
}
function ndviL89(img) {
  return maskQA(img).addBands(img.normalizedDifference(['SR_B5','SR_B4']).rename('NDVI'))
    .select('NDVI').copyProperties(img, ['system:time_start']);
}
function drySeasonFilter(col) {
  return col.filter(ee.Filter.calendarRange(5, 9, 'month')).filterBounds(roi);
}

var allLandsat = drySeasonFilter(ee.ImageCollection('LANDSAT/LT05/C02/T1_L2').filterDate('2000-01-01','2013-01-01')).map(ndviL57)
  .merge(drySeasonFilter(ee.ImageCollection('LANDSAT/LE07/C02/T1_L2').filterDate('2000-01-01','2013-06-01')).map(ndviL57))
  .merge(drySeasonFilter(ee.ImageCollection('LANDSAT/LC08/C02/T1_L2').filterDate('2013-04-01','2022-01-01')).map(ndviL89))
  .merge(drySeasonFilter(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2').filterDate('2021-10-01', YEAR_END + '-12-31')).map(ndviL89));

var ndviAnnualStats = ee.ImageCollection(
  ee.List.sequence(YEAR_START, YEAR_END).map(function(y) {
    var yr = ee.Number(y);
    return allLandsat.filterDate(ee.Date.fromYMD(yr, 5, 1), ee.Date.fromYMD(yr, 10, 1))
      .median().rename('NDVI').set('year', yr);
  })
).map(function(img) {
  var red = img.reduceRegions({collection: allBasins.select(['CODIGO','NOMBRE','VERTIENTE','AREA_KM2']),
    reducer: ee.Reducer.mean(), scale: SCALE_NDVI_CSV, crs: CRS});
  return red.map(function(f) { return f.set('year', img.get('year')); });
}).flatten();

Export.table.toDrive({collection: ndviAnnualStats, description: 'NDVI_anual_por_cuenca',
  folder: DRIVE_FOLDER, fileNamePrefix: 'NDVI_Landsat_anual_por_cuenca', fileFormat: 'CSV'});

var ndviAnnual = ee.ImageCollection(
  ee.List.sequence(YEAR_START, YEAR_END).map(function(y) {
    var yr = ee.Number(y);
    var median = allLandsat.filterDate(ee.Date.fromYMD(yr, 5, 1), ee.Date.fromYMD(yr, 10, 1)).median().rename('NDVI');
    return median.addBands(ee.Image.constant(yr.subtract(YEAR_START)).float().rename('t'))
      .select(['t','NDVI']).set('year', yr);
  })
);
var ndviTrend = ndviAnnual.reduce(ee.Reducer.linearFit());
var ndviTrendByBasin = ndviTrend.select('scale').rename('NDVI_tendencia_anio')
  .reduceRegions({collection: allBasins.select(['CODIGO','NOMBRE','VERTIENTE','AREA_KM2']),
    reducer: ee.Reducer.mean(), scale: SCALE_NDVI_CSV, crs: CRS});

Export.table.toDrive({collection: ndviTrendByBasin, description: 'NDVI_tendencia_por_cuenca',
  folder: DRIVE_FOLDER, fileNamePrefix: 'NDVI_Landsat_tendencia_por_cuenca', fileFormat: 'CSV'});

// ── Precipitación ERA5-Land mensual ───────────────────────────
var era5mm = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR')
  .select('total_precipitation_sum')
  .filterDate(YEAR_START + '-01-01', YEAR_END + '-12-31').filterBounds(roi)
  .map(function(img) {
    return img.multiply(1000).rename('precip_mm').copyProperties(img, ['system:time_start']);
  });

var precipAnnual = ee.ImageCollection(
  ee.List.sequence(YEAR_START, YEAR_END).map(function(y) {
    var yr = ee.Number(y);
    var sum = era5mm.filterDate(ee.Date.fromYMD(yr, 1, 1), ee.Date.fromYMD(yr.add(1), 1, 1)).sum().rename('precip_mm');
    return sum.addBands(ee.Image.constant(yr.subtract(YEAR_START)).float().rename('t'))
      .select(['t','precip_mm']).set('year', yr);
  })
);
var precipTrend = precipAnnual.reduce(ee.Reducer.linearFit());
var precipTrendByBasin = precipTrend.select('scale').rename('precip_tendencia_mm_anio')
  .reduceRegions({collection: allBasins.select(['CODIGO','NOMBRE','VERTIENTE','AREA_KM2']),
    reducer: ee.Reducer.mean(), scale: SCALE_PRECIP, crs: CRS});

Export.table.toDrive({collection: precipTrendByBasin, description: 'ERA5_precip_tendencia',
  folder: DRIVE_FOLDER, fileNamePrefix: 'ERA5_precip_tendencia_por_cuenca', fileFormat: 'CSV'});

// ── DEM SRTM: pendiente, aspecto, exposición N/S ──────────────
var srtm = ee.Image('USGS/SRTMGL1_003').clip(roi);
var slope = ee.Terrain.slope(srtm);
var aspect = ee.Terrain.aspect(srtm);

var aspectClass = ee.Image(0)
  .where(aspect.lte(22.5).or(aspect.gt(337.5)), 1)
  .where(aspect.gt(22.5).and(aspect.lte(67.5)), 2)
  .where(aspect.gt(67.5).and(aspect.lte(112.5)), 3)
  .where(aspect.gt(112.5).and(aspect.lte(157.5)), 4)
  .where(aspect.gt(157.5).and(aspect.lte(202.5)), 5)
  .where(aspect.gt(202.5).and(aspect.lte(247.5)), 6)
  .where(aspect.gt(247.5).and(aspect.lte(292.5)), 7)
  .where(aspect.gt(292.5).and(aspect.lte(337.5)), 8)
  .rename('aspecto_clase');

var maskSur = aspectClass.eq(4).or(aspectClass.eq(5)).or(aspectClass.eq(6)).rename('exp_sur');

var demStack = srtm.rename('elev_m')
  .addBands(slope.rename('pendiente_grados'))
  .addBands(maskSur);

var demStats = demStack.reduceRegions({
  collection: allBasins.select(['CODIGO','NOMBRE','VERTIENTE','AREA_KM2']),
  reducer: ee.Reducer.mean(), scale: SCALE_DEM, crs: CRS});

Export.table.toDrive({collection: demStats, description: 'DEM_topografia_por_cuenca',
  folder: DRIVE_FOLDER, fileNamePrefix: 'SRTM_topografia_por_cuenca', fileFormat: 'CSV'});
