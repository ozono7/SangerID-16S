# ==============================================================================
#  SangerID-16S — EJECUCIÓN EN RSTUDIO
#  Autor: Dr. José Juan Torres Martínez (@ozono7 | ORCID: 0009-0002-0033-2286)
# ==============================================================================
#
#  INSTRUCCIONES PARA ESTUDIANTES (SIN USAR TERMINAL):
#    1) Pega tus archivos (.ab1 y/o .fasta) dentro de la carpeta:
#         entrada_secuencias/
#    2) (Opcional) Cambia el nombre de tu proyecto en la línea 16 de abajo.
#    3) Haz clic en el botón "Source" (arriba a la derecha de este panel).
#    4) Al finalizar, abre el archivo 'Reporte_Final_Identificacion_16S.html'
#       que se creará dentro de una subcarpeta nueva en 'resultados/'.
# ==============================================================================

# --- SOLO SI LO DESEAS, PERSONALIZA ESTAS 3 LÍNEAS ----------------------------
NOMBRE_DEL_PROYECTO  <- ""      # Ej.: "Aislados BAL queso artesanal" (vacío = automático con fecha)
USAR_DATOS_DE_PRUEBA <- FALSE   # Cambia a TRUE para correr el ejemplo incluido (datos_ejemplo_BAL)
REPLICAS_BOOTSTRAP   <- 1000L   # 1000 = análisis final | 200 = prueba rápida en clase
# ------------------------------------------------------------------------------

# Detectar la carpeta donde está este archivo y ejecutar el pipeline maestro
args_extra <- c(paste0("--bootstrap=", REPLICAS_BOOTSTRAP))
if (nzchar(trimws(NOMBRE_DEL_PROYECTO))) {
  args_extra <- c(args_extra, paste0("--project-name=", NOMBRE_DEL_PROYECTO))
}
if (isTRUE(USAR_DATOS_DE_PRUEBA)) args_extra <- c(args_extra, "--demo")

# Pasar opciones al script maestro mediante variable de entorno limpia
Sys.setenv(SANGERID_RSTUDIO_ARGS = paste(args_extra, collapse = "||"))

script_maestro <- if (file.exists("scripts/SangerID_16S_Pipeline_Universal.R")) {
  "scripts/SangerID_16S_Pipeline_Universal.R"
} else if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  file.path(dirname(rstudioapi::getActiveDocumentContext()$path), "scripts", "SangerID_16S_Pipeline_Universal.R")
} else {
  stop("Por favor abre este archivo dentro del proyecto SangerID-16S en RStudio.")
}

source(script_maestro, encoding = "UTF-8")
Sys.unsetenv("SANGERID_RSTUDIO_ARGS")
