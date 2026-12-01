// ============================================================
//  ERA5-Land RUNOFF por cuenca glaciarizada — GWVI (fuente hidroclimática alternativa)
// ============================================================

// ── 1. COLECCIÓN ERA5-Land mensual corregida ─────────────────
var era5 = ee.ImageCollection("ECMWF/ERA5_LAND/MONTHLY_AGGR")
  .filterDate("2000-01-01", "2024-12-31")
  .select([
    "runoff_sum",
    "surface_runoff_sum",
    "total_precipitation_sum"
  ]);

// ── 2. Cargar cuencas glaciarizadas del estudio ─────────────────
// (Sustituir por el asset real de las 29 cuencas, p. ej.:
//  ee.FeatureCollection("users/TU_USUARIO/cuencas_estudio"))
var cuencas = ee.FeatureCollection("users/TU_USUARIO/IVHG_29_cuencas");

print("ERA5-Land: imágenes disponibles =", era5.size());
print("Cuencas cargadas:", cuencas.size());

// ── 3. Función: extraer runoff mensual por cuenca ─────────────
var extraerRunoff = function(img) {
  var fecha = img.date().format("YYYY-MM");
  var runoff_mm = img.select("runoff_sum").multiply(1000);
  var precip_mm = img.select("total_precipitation_sum").multiply(1000);

  var stats = runoff_mm.addBands(precip_mm)
    .reduceRegions({
      collection: cuencas,
      reducer: ee.Reducer.mean(),
      scale: 11132
    })
    .map(function(f) {
      return f.set("fecha", fecha,
                   "anio",  img.date().get("year"),
                   "mes",   img.date().get("month"));
    });
  return stats;
};

var runoff_series = era5.map(extraerRunoff).flatten();

// ── 4. Exportar a Google Drive ───────────────────────────────
Export.table.toDrive({
  collection: runoff_series,
  description: "ERA5_runoff_cuencas_2000_2024",
  folder: "GWVI_runoff",
  fileNamePrefix: "era5_runoff_cuencas",
  fileFormat: "CSV",
  selectors: ["CODIGO", "NOMBRE", "fecha", "anio", "mes",
               "runoff_sum", "total_precipitation_sum"]
});

// ── 5. Tendencia de runoff 2000-2024 por cuenca (linearFit) ──
var calcularTendencia = function(cuenca) {
  var geom = cuenca.geometry();
  var serie = era5.select("runoff_sum").map(function(img) {
    var valor = img.select("runoff_sum").multiply(1000)
      .reduceRegion({reducer: ee.Reducer.mean(), geometry: geom, scale: 11132})
      .get("runoff_sum");
    return ee.Feature(null, {
      "t": img.date().difference("2000-01-01", "month"),
      "runoff_mm": valor
    });
  });
  var tendencia = serie.reduceColumns({
    reducer: ee.Reducer.linearFit(),
    selectors: ["t", "runoff_mm"]
  });
  return cuenca.set({
    "tend_runoff_mm_mes": tendencia.get("scale"),
    "tend_runoff_mm_anio": ee.Number(tendencia.get("scale")).multiply(12)
  });
};

var cuencas_tendencia = cuencas.map(calcularTendencia);

Export.table.toDrive({
  collection: cuencas_tendencia,
  description: "ERA5_tendencia_runoff",
  folder: "GWVI_runoff",
  fileNamePrefix: "era5_tendencia_runoff",
  fileFormat: "CSV",
  selectors: ["CODIGO", "NOMBRE", "tend_runoff_mm_mes", "tend_runoff_mm_anio"]
});
