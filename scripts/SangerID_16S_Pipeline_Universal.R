#!/usr/bin/env Rscript
# ==============================================================================
#   SangerID-16S v1.0 — PIPELINE UNIVERSAL DE IDENTIFICACIÓN MOLECULAR
#   Y FILOGENÉTICA DE PROCARIOTAS (GEN 16S rRNA) EN R
# ==============================================================================
#
#   AUTOR:
#     Dr. José Juan Torres Martínez
#     Biotecnología Molecular, Bioinformática e IA Aplicada
#     Laboratorio de Biotecnología Molecular (FCQ-UASLP) /
#     Unidad de Genómica Aplicada (FCB-UAdeC)
#     ORCID  : https://orcid.org/0009-0002-0033-2286
#     GitHub : https://github.com/ozono7
#     Email  : josejuan.torres@uaslp.mx | juan-torres@uadec.edu.mx
#     Licencia: MIT (Uso libre académico y científico citando la autoría)
#
#   ¿QUÉ HACE ESTE SCRIPT? (EXPLICACIÓN PARA PRINCIPIANTES)
#     Este flujo bioinformático automatizado recibe 1, 5, 10 o cualquier número
#     de secuencias del gen 16S rRNA depositadas en UNA SOLA CARPETA (archivos
#     crudos de secuenciación Sanger .ab1 —pares Forward/Reverse o individuales—
#     y/o secuencias pre-ensambladas .fasta/.fa/.fna) y ejecuta el análisis
#     completo de principio a fin:
#
#       MÓDULO 0 : Verificación e instalación automática de paquetes R/Bioconductor.
#       MÓDULO 1 : Detección inteligente de entradas (pares .ab1, .ab1 sueltos, FASTA).
#       MÓDULO 2 : Control de calidad (QC) Sanger (Phred, S/N%, picos secundarios)
#                  y electroferogramas vectoriales de diagnóstico (Figuras 1 y 2).
#       MÓDULO 3 : Recorte adaptativo, ensamblaje consenso bidireccional ponderado
#                  por calidad Phred y corrección automática de orientación 5'->3'
#                  (Figura 3 y Tabla 1).
#       MÓDULO 4 : Identificación taxonómica consensuada contra 4 BASES DE DATOS
#                  CURADAS INDEPENDIENTES (566,500+ secuencias):
#                    1) NCBI RefSeq Targeted Loci 16S (Bacteria + Archaea Cepas Tipo)
#                       + linaje oficial NCBI Taxonomy (rentrez)
#                    2) RDP Release 19 (Ribosomal Database Project, Zenodo)
#                    3) GTDB Release 220 (Genome Taxonomy Database, Zenodo)
#                    4) SILVA SSU v138.2 (Zenodo)
#                  Calcula concordancia multi-base (X/4), detecta sinónimos
#                  taxonómicos históricos y complejos crípticos (Figuras 4 y 5;
#                  Tablas 2 y 3).
#       MÓDULO 5 : Alineamiento múltiple (DECIPHER), selección dinámica de géneros
#                  hermanos y grupo externo (outgroup), selección automática de
#                  modelo evolutivo por BIC, filogenia de Máxima Verosimilitud (ML)
#                  con bootstrap no paramétrico, matriz Identidad/K80 y análisis
#                  de entropía nucleotídica + ordenación PCoA/MDS (Figuras 6, 7 y 8).
#       MÓDULO 6 : Redacción automática de conclusiones, recomendaciones
#                  experimentales y compilación del reporte HTML autocontenido
#                  con notas de interpretación para cada figura.
#
#   CÓMO EJECUTAR (DESDE TERMINAL O RSTUDIO):
#     1) Uso inmediato (usa la carpeta 'entrada_secuencias/' por defecto):
#          Rscript scripts/SangerID_16S_Pipeline_Universal.R
#
#     2) Analizar cualquier otro proyecto pasando su carpeta:
#          Rscript scripts/SangerID_16S_Pipeline_Universal.R \
#            --input "/ruta/a/mis_secuencias" \
#            --output "/ruta/a/resultados_proyecto" \
#            --project-name "Aislados_Suelo_2026"
#
#     3) Opciones útiles adicionales:
#          --bootstrap 1000     Número de réplicas bootstrap ML (defecto: 1000;
#                               en prácticas rápidas de clase puede usar 200)
#          --force-recompute    Recalcula desde cero ignorando cachés del proyecto
#          --skip-silva         Omite descarga/búsqueda en SILVA (70 MB) si hay
#                               internet muy lento (usa RefSeq + RDP + GTDB)
#          --help               Muestra ayuda rápida de argumentos
#
#     4) En RStudio (sin usar terminal):
#          Abra este archivo y presione el botón "Source" (o ejecute:
#          source("scripts/SangerID_16S_Pipeline_Universal.R"))
# ==============================================================================

# ==============================================================================
# ZONA DE CONFIGURACIÓN DEL USUARIO (EDITA SOLO ESTAS LÍNEAS SI LO DESEAS)
# ==============================================================================
# ¿CÓMO USARLO?
#   1) Escribe aquí el nombre de tu proyecto (o déjalo vacío "" para que se
#      asigne automáticamente con la fecha y hora del análisis).
#   2) Pega tus archivos (.ab1 y/o .fasta) dentro de 'entrada_secuencias/'.
#   3) Ejecuta el script (Source en RStudio o doble clic en el lanzador).
#   Nota: si ejecutas desde terminal con --project-name, esa opción tiene prioridad.

NOMBRE_PROYECTO    <- ""      # Ej.: "Aislados BAL queso artesanal" (vacío = automático con fecha)
REPLICAS_BOOTSTRAP <- 1000L   # 1000 para análisis final | 200 para pruebas rápidas en clase
USAR_BASE_SILVA    <- TRUE    # FALSE solo si el internet del aula es muy lento

# ==============================================================================
# MÓDULO 0: CONFIGURACIÓN, ARGUMENTOS CLI, RUTAS Y AUTO-INSTALACIÓN
# ==============================================================================
# ¿QUÉ HACE ESTE BLOQUE?
#   Lee las opciones ingresadas por el usuario (si las hay), ubica la carpeta
#   del proyecto sin importar desde dónde se ejecute el script, crea una
#   subcarpeta fechada exclusiva para cada análisis (sin borrar proyectos
#   previos) e instala automáticamente cualquier librería faltante de R/Bioconductor.
#
# [PASO 0.1] Semilla reproducible y lectura de opciones de ejecución
#   -> Qué hace: Fija un estado aleatorio reproducible (set.seed) y lee banderas
#      pasadas desde terminal o desde EJECUTAR_AQUI_EN_RSTUDIO.R.
#   -> Por qué importa: Permite repetir el bootstrap filogenético obteniendo
#      exactamente los mismos resultados numéricos en cualquier computadora.

t_start <- Sys.time()
set.seed(20261207) # Semilla fija: garantiza resultados idénticos al replicar

# --- 0.1 Parseo limpio de argumentos de línea de comandos / RStudio -----------
parse_cli_args <- function(raw_args) {
  opts <- list(
    input           = NULL,
    output          = NULL,
    project_name    = NULL,
    bootstrap       = REPLICAS_BOOTSTRAP,
    demo            = FALSE,
    force_recompute = FALSE,
    skip_silva      = !isTRUE(USAR_BASE_SILVA),
    help            = FALSE
  )
  i <- 1L
  while (i <= length(raw_args)) {
    a <- raw_args[i]
    if (a %in% c("-h", "--help")) {
      opts$help <- TRUE
    } else if (a == "--demo") {
      opts$demo <- TRUE
    } else if (a == "--force-recompute") {
      opts$force_recompute <- TRUE
    } else if (a == "--skip-silva") {
      opts$skip_silva <- TRUE
    } else if (a %in% c("-i", "--input") && i < length(raw_args)) {
      i <- i + 1L; opts$input <- raw_args[i]
    } else if (a %in% c("-o", "--output") && i < length(raw_args)) {
      i <- i + 1L; opts$output <- raw_args[i]
    } else if (a %in% c("-p", "--project-name") && i < length(raw_args)) {
      i <- i + 1L; opts$project_name <- raw_args[i]
    } else if (a %in% c("-b", "--bootstrap") && i < length(raw_args)) {
      i <- i + 1L; opts$bootstrap <- as.integer(raw_args[i])
    } else if (grepl("^--input=", a)) {
      opts$input <- sub("^--input=", "", a)
    } else if (grepl("^--output=", a)) {
      opts$output <- sub("^--output=", "", a)
    } else if (grepl("^--project-name=", a)) {
      opts$project_name <- sub("^--project-name=", "", a)
    } else if (grepl("^--bootstrap=", a)) {
      opts$bootstrap <- as.integer(sub("^--bootstrap=", "", a))
    }
    i <- i + 1L
  }
  opts
}

# Combinar argumentos de terminal con los enviados opcionalmente desde RStudio
rstudio_env <- Sys.getenv("SANGERID_RSTUDIO_ARGS", unset = "")
raw_cli <- commandArgs(trailingOnly = TRUE)
if (nzchar(rstudio_env)) raw_cli <- c(raw_cli, strsplit(rstudio_env, "\\|\\|")[[1]])
CLI <- parse_cli_args(raw_cli)

if (isTRUE(CLI$help)) {
  cat("
SangerID-16S v1.0 — Identificación molecular y filogenética 16S rRNA
Autor: Dr. José Juan Torres Martínez (@ozono7 | ORCID: 0009-0002-0033-2286)

Uso:
  Rscript scripts/SangerID_16S_Pipeline_Universal.R [opciones]

Opciones:
  -i, --input <ruta>          Carpeta con archivos .ab1 y/o .fasta/.fa/.fna
                              (defecto: ./entrada_secuencias)
  -o, --output <ruta>         Carpeta de salida específica (si se omite, se crea
                              automáticamente una subcarpeta fechada en ./resultados/
                              sin sobrescribir proyectos previos)
  -p, --project-name <texto>  Nombre descriptivo del proyecto para títulos/reporte
  -b, --bootstrap <entero>    Réplicas bootstrap ML (defecto: 1000; rápido: 200)
      --demo                  Ejecuta con los datos de ejemplo en ./datos_ejemplo_BAL
      --skip-silva            Omitir base SILVA (141 MB) y usar RefSeq + RDP + GTDB
      --force-recompute       Ignorar cachés de resultados y recalcular todo
  -h, --help                  Mostrar esta ayuda y salir
\n")
  quit(save = "no", status = 0)
}

# [PASO 0.2] Detección automática de rutas y creación de carpeta aislada por corrida
#   -> Qué hace: Ubica la raíz del repositorio y genera una subcarpeta única
#      con fecha y hora dentro de 'resultados/' si no se especificó --output.
#   -> Por qué importa: Permite analizar múltiples proyectos sucesivos sin
#      borrar ni mezclar resultados anteriores, compartiendo la caché de bases.
detect_repo_root <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    # En macOS/Linux, Rscript codifica espacios en --file= como '~+~'
    raw_p <- gsub("~\\+~", " ", sub("^--file=", "", file_arg[1]))
    sp <- normalizePath(raw_p, mustWork = FALSE)
    sd <- dirname(sp)
    if (basename(sd) == "scripts") return(dirname(sd))
    return(sd)
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    sp <- rstudioapi::getActiveDocumentContext()$path
    if (nzchar(sp)) {
      sd <- dirname(normalizePath(sp, mustWork = FALSE))
      if (basename(sd) == "scripts") return(dirname(sd))
      return(sd)
    }
  }
  normalizePath(".", mustWork = FALSE)
}

REPO_ROOT <- detect_repo_root()
INPUT_DIR <- if (isTRUE(CLI$demo)) {
  file.path(REPO_ROOT, "datos_ejemplo_BAL")
} else if (!is.null(CLI$input)) {
  normalizePath(CLI$input, mustWork = TRUE)
} else {
  file.path(REPO_ROOT, "entrada_secuencias")
}
REF_DIR   <- file.path(REPO_ROOT, "bases_datos_referencia")
PROJ_NAME <- if (!is.null(CLI$project_name) && nzchar(trimws(CLI$project_name))) {
  trimws(CLI$project_name)
} else if (nzchar(trimws(NOMBRE_PROYECTO))) {
  trimws(NOMBRE_PROYECTO)
} else if (isTRUE(CLI$demo)) {
  "Identificación molecular de aislados BAL (ejemplo)"
} else {
  paste0("Análisis 16S rRNA (", format(t_start, "%Y-%m-%d %H:%M"), ")")
}
# Título limpio sin guiones bajos para encabezados de figuras y reportes
PROJ_TITLE <- gsub("_+", " ", PROJ_NAME)
safe_proj_dir <- gsub("[^A-Za-z0-9._-]", "_", iconv(PROJ_NAME, to = "ASCII//TRANSLIT"))
safe_proj_dir <- gsub("_+", "_", gsub("^_|_$", "", safe_proj_dir))
if (!nzchar(safe_proj_dir)) safe_proj_dir <- "Analisis_16S"
OUT_ROOT  <- if (!is.null(CLI$output)) {
  normalizePath(CLI$output, mustWork = FALSE)
} else {
  file.path(REPO_ROOT, "resultados", paste0(safe_proj_dir, "_", format(t_start, "%Y%m%d_%H%M%S")))
}

DIRS <- list(
  input   = INPUT_DIR,
  ref     = REF_DIR,
  out     = OUT_ROOT,
  qc      = file.path(OUT_ROOT, "qc"),
  seqs    = file.path(OUT_ROOT, "secuencias"),
  tables  = file.path(OUT_ROOT, "tablas"),
  figures = file.path(OUT_ROOT, "figuras")
)
invisible(lapply(DIRS[names(DIRS) != "input"], dir.create, recursive = TRUE, showWarnings = FALSE))

# --- 0.3 Parámetros científicos centralizados (editables para docencia) -------
CONFIG <- list(
  # Autoría y metadatos del software
  SOFTWARE_NAME         = "SangerID-16S",
  SOFTWARE_VERSION      = "1.0.0",
  AUTHOR_NAME           = "Dr. José Juan Torres Martínez",
  AUTHOR_AFFIL          = "Laboratorio de Biotecnología Molecular (FCQ-UASLP) · Unidad de Genómica Aplicada (FCB-UAdeC)",
  AUTHOR_ORCID          = "0009-0002-0033-2286",
  AUTHOR_GITHUB         = "https://github.com/ozono7",
  AUTHOR_EMAIL          = "josejuan.torres@uaslp.mx",

  # Control de calidad y ensamblaje Sanger
  TRIM_WINDOW_BP        = 20L,     # Tamaño de ventana deslizante (pb)
  TRIM_MIN_MEAN_Q       = 13.0,    # Phred medio mínimo por ventana (p_error <= 5%)
  TRIM_EDGE_MIN_Q       = 10.0,    # Phred mínimo aceptado en los bordes exactos
  SEC_PEAK_RATIO        = 0.33,    # Umbral de pico secundario (>=33% del primario)
  CONSENSUS_DIFF_Q      = 5.0,     # Diferencia Phred para desempatar hebras
  INDEL_STUTTER_MARGIN  = 3.0,     # Margen Phred para suprimir inserciones stutter
  MIN_CONSENSUS_END_Q   = 12.0,    # Recorte fino de extremos < Q12 en consenso
  MIN_SEQ_LEN_WARN      = 350L,    # Alerta si una secuencia curada < 350 pb

  # Bases de datos curadas (URLs permanentes oficiales / Zenodo DOIs)
  DB_URLS = list(
    refseq_bac = "https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz",
    refseq_arc = "https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Archaea/archaea.16SrRNA.fna.gz",
    rdp19      = "https://zenodo.org/api/records/14168771/files/rdp_19_toSpecies_trainset.fa.gz/content",
    gtdb220    = "https://zenodo.org/api/records/13984843/files/GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz/content",
    silva138   = "https://zenodo.org/api/records/14169026/files/silva_nr99_v138.2_toSpecies_trainset.fa.gz/content"
  ),
  DB_FILES = list(
    refseq_bac = file.path(REF_DIR, "bacteria.16SrRNA.fna.gz"),
    refseq_arc = file.path(REF_DIR, "archaea.16SrRNA.fna.gz"),
    rdp19      = file.path(REF_DIR, "rdp_19_toSpecies_trainset.fa.gz"),
    gtdb220    = file.path(REF_DIR, "GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz"),
    silva138   = file.path(REF_DIR, "silva_nr99_v138.2_toSpecies_trainset.fa.gz")
  ),
  USE_SILVA             = !isTRUE(CLI$skip_silva),
  KMER_CHUNK_SIZE       = 25000L,  # Tamaño de bloque RAM-seguro (<250 MB)
  KMER_TOP_REFSEQ       = 60L,     # Candidatas RefSeq para alineamiento exacto
  KMER_TOP_OTHER_DB     = 35L,     # Candidatas RDP/GTDB/SILVA para alineamiento exacto
  HITLIST_REPORT        = 15L,     # Número de hits guardados en TablaS1

  # Criterios taxonómicos internacionales (IJSEM)
  SPECIES_THRESHOLD_PCT = 98.65,   # Kim et al. (2014) — demarcación de especie
  GENUS_THRESHOLD_PCT   = 95.00,   # Yarza et al. (2014) — demarcación de género
  CRYPTIC_DELTA_PCT     = 0.50,    # Ventana para detectar complejos crípticos

  # Filogenia y exportación gráfica
  BOOTSTRAP_REPS        = max(50L, ifelse(is.na(CLI$bootstrap), 1000L, CLI$bootstrap)),
  FORCE_RECOMPUTE       = isTRUE(CLI$force_recompute),
  DPI_EXPORT            = 300L
)

cat("\n==========================================================================\n")
cat(" ", CONFIG$SOFTWARE_NAME, "v", CONFIG$SOFTWARE_VERSION, " — PIPELINE UNIVERSAL 16S rRNA (MULTI-BD)\n", sep = "")
cat("  Autor    :", CONFIG$AUTHOR_NAME, "(@ozono7)\n")
cat("  Proyecto :", PROJ_NAME, "\n")
cat("  Entrada  :", DIRS$input, "\n")
cat("  Salida   :", DIRS$out, "\n")
cat("  Inicio   :", format(t_start, "%Y-%m-%d %H:%M:%S"), "\n")
cat("==========================================================================\n\n")

# --- 0.4 Auto-instalación y carga silenciosa de paquetes ----------------------
install_if_missing <- function(cran_pkgs, bioc_pkgs) {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
  inst <- rownames(installed.packages())

  miss_cran <- setdiff(cran_pkgs, inst)
  if (length(miss_cran) > 0) {
    cat("[MÓDULO 0] Instalando paquetes CRAN faltantes:", paste(miss_cran, collapse = ", "), "\n")
    install.packages(miss_cran, dependencies = TRUE)
  }
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  inst <- rownames(installed.packages())
  miss_bioc <- setdiff(bioc_pkgs, inst)
  if (length(miss_bioc) > 0) {
    cat("[MÓDULO 0] Instalando paquetes Bioconductor faltantes:", paste(miss_bioc, collapse = ", "), "\n")
    BiocManager::install(miss_bioc, ask = FALSE, update = FALSE)
  }
}

CRAN_PKGS <- c(
  "tidyverse", "patchwork", "scales", "ggrepel", "ggsci", "RColorBrewer",
  "viridis", "gt", "httr", "xml2", "jsonlite", "rentrez", "ape",
  "phangorn", "ggnewscale"
)
BIOC_PKGS <- c("Biostrings", "pwalign", "sangerseqR", "DECIPHER", "ggtree")
install_if_missing(CRAN_PKGS, BIOC_PKGS)

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(ggsci)
  library(RColorBrewer)
  library(viridis)
  library(gt)
  library(httr)
  library(xml2)
  library(jsonlite)
  library(rentrez)
  library(Biostrings)
  library(pwalign)
  library(sangerseqR)
  library(DECIPHER)
  library(ape)
  library(phangorn)
  library(ggtree)
  library(ggnewscale)
})
cat("[MÓDULO 0] Dependencias cargadas correctamente (", R.version.string, ").\n\n", sep = "")

# --- 0.5 Sistema visual EVA-01 (ozono7) y guardado dual (PNG 300 DPI + PDF) ---
# Paleta oficial EVA-01 Publication Light (ESTILO_EVANGELION_MASTER.md)
PAL_EVA01 <- list(
  control  = "#90EE90", # Verde neón EVA-01
  verde_ok = "#2E8B57", # Verde oscuro legible sobre fondo blanco
  purpura  = "#8E7CC3", # Púrpura firma EVA-01
  magenta  = "#FF1493", # Magenta EVA-01 (resaltado principal)
  violeta  = "#5E4396", # Violeta armadura profundo
  lavanda  = "#C5B4E3", # Lavanda suave (bandas IC / fondos)
  lav_pale = "#F7F5FC", # Lavanda muy pálido
  ambar    = "#FF9F1C", # Ámbar visor EVA-01
  naranja  = "#FF6B00", # Naranja táctico EVA-02
  rojo     = "#E63946", # Rojo bermellón EVA-02
  gris     = "#BDBDBD", # Gris metálico NERV
  tinta    = "#1A1A1A", # Negro nítido para ejes, bordes y títulos
  subtxt   = "#4A4A4A", # Tinta secundaria para subtítulos
  seq_grad = c("#F7F5FC", "#D8CEEE", "#8E7CC3", "#D81B7A", "#880E4F")
)

theme_pub <- function(base_size = 10.5, base_family = "sans") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      plot.title.position = "plot",
      plot.title       = element_text(face = "bold", size = base_size + 2, color = PAL_EVA01$tinta, hjust = 0.5, margin = margin(b = 4)),
      plot.subtitle    = element_text(size = base_size - 0.5, color = PAL_EVA01$subtxt, hjust = 0.5, margin = margin(b = 8)),
      plot.caption     = element_text(size = base_size - 2.3, color = "#666666", hjust = 0, margin = margin(t = 8)),
      axis.title       = element_text(face = "bold", size = base_size, color = PAL_EVA01$tinta),
      axis.text        = element_text(size = base_size - 1, color = PAL_EVA01$tinta),
      axis.line        = element_line(color = PAL_EVA01$tinta, linewidth = 0.5),
      axis.ticks       = element_line(color = PAL_EVA01$tinta, linewidth = 0.45),
      panel.grid.major = element_line(color = "#DCD6EB", linewidth = 0.35, linetype = "dotted"),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "#F3EFFA", color = PAL_EVA01$violeta, linewidth = 0.45),
      strip.text       = element_text(face = "bold", size = base_size - 0.5, color = PAL_EVA01$tinta),
      legend.title     = element_text(face = "bold", size = base_size - 0.5, color = PAL_EVA01$tinta),
      legend.text      = element_text(size = base_size - 1, color = PAL_EVA01$tinta),
      legend.key       = element_blank(),
      plot.background  = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.margin      = margin(10, 14, 10, 12)
    )
}

save_pub_figure <- function(plot_obj, filename_base, width, height, dpi = CONFIG$DPI_EXPORT) {
  png_path <- file.path(DIRS$figures, paste0(filename_base, ".png"))
  pdf_path <- file.path(DIRS$figures, paste0(filename_base, ".pdf"))
  ggsave(png_path, plot = plot_obj, width = width, height = height, dpi = dpi, bg = "white")
  if (isTRUE(capabilities("aqua"))) {
    grDevices::quartz(type = "pdf", file = pdf_path, width = width, height = height)
    print(plot_obj)
    grDevices::dev.off()
  } else if (isTRUE(capabilities("cairo"))) {
    ggsave(pdf_path, plot = plot_obj, width = width, height = height, device = cairo_pdf, bg = "white")
  } else {
    ggsave(pdf_path, plot = plot_obj, width = width, height = height, device = pdf, bg = "white")
  }
  cat("  -> Figura exportada:", basename(png_path), "&", basename(pdf_path), "\n")
}

# ==============================================================================
# MÓDULO 1: DETECCIÓN UNIVERSAL E INTELIGENTE DE ARCHIVOS DE ENTRADA
# ==============================================================================
# ¿QUÉ HACE ESTE BLOQUE?
#   Escanea la carpeta de entrada buscando archivos .ab1 (Sanger) y/o archivos
#   .fasta/.fa/.fna (secuencias ya ensambladas). Empareja automáticamente
#   lecturas Forward y Reverse de cualquier centro de secuenciación (LANBAMA,
#   Macrogen, Eurofins, Azenta, etc.) y también acepta lecturas individuales
#   sin pareja o lotes de 1 sola secuencia hasta decenas de aislados.

cat("[MÓDULO 1] Escaneando carpeta de entrada:", DIRS$input, "\n")

# [PASO 1.1] Escaneo automático de archivos compatibles (.ab1 y/o .fasta/.fa/.fna)
#   -> Qué hace: Lista únicamente los archivos de secuenciación válidos e ignora
#      archivos de texto, PDF o Word (.txt, .docx, etc.) presentes en la carpeta.
#   -> Por qué importa: Permite pegar resultados tal cual llegan del laboratorio
#      sin que archivos informativos rompan el flujo de trabajo.
if (!dir.exists(DIRS$input)) stop("La carpeta de entrada no existe: ", DIRS$input)

ab1_files   <- sort(list.files(DIRS$input, pattern = "\\.ab1$", full.names = TRUE, ignore.case = TRUE))
fasta_files <- sort(list.files(DIRS$input, pattern = "\\.(fasta|fa|fna|fas|seq)$", full.names = TRUE, ignore.case = TRUE))

if (length(ab1_files) == 0 && length(fasta_files) == 0) {
  stop(paste0(
    "La carpeta de entrada está vacía de secuencias (.ab1 o .fasta/.fa/.fna):\n  ", DIRS$input, "\n\n",
    "¿QUÉ DEBES HACER?\n",
    "  1) Copia y pega tus archivos .ab1 o .fasta dentro de 'entrada_secuencias/' y vuelve a ejecutar, O\n",
    "  2) Prueba primero con el lote de ejemplo ejecutando:\n",
    "       Rscript scripts/SangerID_16S_Pipeline_Universal.R --demo"
  ))
}

# [PASO 1.2] Validación de huella digital MD5 de los archivos de entrada
#   -> Qué hace: Calcula una firma MD5 única de los archivos de entrada y la
#      compara con la de cualquier corrida previa guardada en la misma carpeta
#      de salida. Si cambiaste, agregaste o quitaste un solo archivo, invalida
#      automáticamente las cachés antiguas para nunca mezclar proyectos.
all_in_files <- sort(c(ab1_files, fasta_files))
current_fp <- paste(paste(basename(all_in_files), tools::md5sum(all_in_files), sep = ":"), collapse = "\n")
fp_file <- file.path(DIRS$out, ".input_fingerprint.txt")
if (file.exists(fp_file)) {
  prev_fp <- paste(readLines(fp_file, warn = FALSE), collapse = "\n")
  if (!identical(prev_fp, current_fp)) {
    cat("  [CONTROL] Se detectaron archivos de entrada nuevos o modificados -> recalculando caché desde cero.\n")
    CONFIG$FORCE_RECOMPUTE <- TRUE
  }
}
writeLines(current_fp, fp_file)

# [PASO 1.3] Renombrado limpio y emparejamiento automático Forward + Reverse
#   -> Qué hace: Lee el nombre de cada .ab1, identifica la etiqueta del cebador
#      (U1/U2, 27F/1492R, 515F/806R, Fwd/Rev, F/R, R1/R2) y extrae el ID limpio
#      del aislado para emparejar automáticamente su lectura Forward y Reverse.
classify_ab1_filename <- function(filepath) {
  fname <- basename(filepath)
  stem  <- sub("\\.ab1$", "", fname, ignore.case = TRUE)

  # Patrones comunes de cebadores Forward y Reverse en secuenciación 16S rRNA
  # Ordenados de más específicos a más generales
  fwd_regex <- "(?i)([-_\\.])(U1|27F|8F|9F|16SF|338F|341F|515F|530F|533F|785F|799F|968F|Forward|Fwd|For|Sense|R1|F)(?:[-_\\.]|$)"
  rev_regex <- "(?i)([-_\\.])(U2|1492R|1541R|1525R|1510R|1401R|1391R|1100R|907R|806R|785R|534R|518R|Reverse|Rev|Antisense|R2|R)(?:[-_\\.]|$)"

  m_fwd <- str_match(stem, fwd_regex)
  m_rev <- str_match(stem, rev_regex)

  if (!is.na(m_fwd[, 1])) {
    # El ID del aislado es todo lo que precede al identificador del cebador
    idx <- regexpr(fwd_regex, stem, perl = TRUE)[1]
    iso <- str_trim(substr(stem, 1, idx - 1L))
    if (!nzchar(iso)) iso <- stem
    return(tibble(File = fname, Path = filepath, Isolate = iso, Primer = toupper(m_fwd[, 3]), Direction = "Forward"))
  } else if (!is.na(m_rev[, 1])) {
    idx <- regexpr(rev_regex, stem, perl = TRUE)[1]
    iso <- str_trim(substr(stem, 1, idx - 1L))
    if (!nzchar(iso)) iso <- stem
    return(tibble(File = fname, Path = filepath, Isolate = iso, Primer = toupper(m_rev[, 3]), Direction = "Reverse"))
  } else {
    # Archivo .ab1 sin etiqueta estándar F/R -> se trata como lectura individual
    iso <- str_split(stem, "_")[[1]][1]
    return(tibble(File = fname, Path = filepath, Isolate = iso, Primer = "SINGLE", Direction = "Single"))
  }
}

manifest_ab1 <- if (length(ab1_files) > 0) bind_rows(lapply(ab1_files, classify_ab1_filename)) else tibble()

# Leer eventuales archivos FASTA (soporta single-FASTA o multi-FASTA)
fasta_inputs <- list()
if (length(fasta_files) > 0) {
  for (fp in fasta_files) {
    ds <- Biostrings::readDNAStringSet(fp)
    for (k in seq_along(ds)) {
      raw_nm <- names(ds)[k]
      clean_id <- str_extract(raw_nm, "^[^\\s]+")
      clean_id <- gsub("[^A-Za-z0-9._-]", "_", clean_id)
      if (is.na(clean_id) || !nzchar(clean_id)) clean_id <- paste0(tools::file_path_sans_ext(basename(fp)), "_", k)
      fasta_inputs[[clean_id]] <- list(
        isolate = clean_id,
        file    = basename(fp),
        seq     = toupper(as.character(ds[[k]]))
      )
    }
  }
}

cat(sprintf("  -> Detectados: %d archivo(s) Sanger (.ab1) | %d secuencia(s) FASTA.\n",
            length(ab1_files), length(fasta_inputs)))
if (nrow(manifest_ab1) > 0) {
  ab1_summary <- manifest_ab1 %>%
    group_by(Isolate) %>%
    summarise(
      Lecturas = n(),
      Modo = ifelse(any(Direction == "Forward") & any(Direction == "Reverse"),
                    "Bidireccional (F+R)", "Unidireccional (1 hebra)"),
      Cebadores = paste(Primer, collapse = " + "),
      .groups = "drop"
    )
  print(ab1_summary, n = 50)
}
cat("\n")

# ==============================================================================
# MÓDULO 2: LECTURA DE CROMATOGRAMAS ABIF Y CONTROL DE CALIDAD (FIGURAS 1 Y 2)
# ==============================================================================
# ¿QUÉ HACE ESTE BLOQUE?
#   Extrae directamente de los archivos binarios .ab1 la secuencia, la calidad
#   Phred base por base (Q = -10 * log10(P_error)), la relación señal/ruido
#   (S/N%) por canal fluorescente y la proporción de picos secundarios (índice
#   de pureza del cultivo o heterogeneidad entre copias del operón 16S rRNA).
#
# [PASO 2.1] Algoritmo de recorte adaptativo por ventana deslizante
#   -> Qué hace: Desliza una ventana de 20 pb sobre la lectura buscando dónde
#      el Phred medio alcanza >= Q13 (error <= 5%) y recorta las colas 5'/3'
#      ruidosas donde los picos capilares pierden resolución.
#   -> Por qué importa: Un recorte demasiado estricto (Q20 fijo) puede destruir
#      lecturas útiles con heterogeneidad leve; el recorte adaptativo rescata
#      todo el núcleo informativo para el ensamblaje bidireccional posterior.
#   -> Salidas generadas: qc/QC_lecturas_Sanger_individuales.csv, Fig1 y Fig2.

sliding_window_trim <- function(phred_vec, seq_chars, win = CONFIG$TRIM_WINDOW_BP,
                                min_mean_q = CONFIG$TRIM_MIN_MEAN_Q,
                                edge_min_q = CONFIG$TRIM_EDGE_MIN_Q) {
  n <- length(phred_vec)
  if (n <= win) return(c(start = 1L, end = n, len = n))
  cs <- c(0, cumsum(phred_vec))
  win_means <- (cs[(win + 1):(n + 1)] - cs[1:(n - win + 1)]) / win
  good_wins <- which(win_means >= min_mean_q)
  if (length(good_wins) == 0) {
    # Si toda la lectura tiene Phred muy bajo, conservar el tercio de mejor calidad
    best_i <- which.max(win_means)
    return(c(start = max(1L, best_i - 50L), end = min(n, best_i + win + 50L),
             len = min(n, best_i + win + 50L) - max(1L, best_i - 50L) + 1L))
  }
  s <- good_wins[1]
  e <- good_wins[length(good_wins)] + win - 1L
  while (s < e && (phred_vec[s] < edge_min_q || seq_chars[s] == "N")) s <- s + 1L
  while (e > s && (phred_vec[e] < edge_min_q || seq_chars[e] == "N")) e <- e - 1L
  c(start = as.integer(s), end = as.integer(e), len = as.integer(e - s + 1L))
}

mott_trim_len <- function(phred_vec, p_cutoff = 0.01) {
  scores <- p_cutoff - 10^(-phred_vec / 10)
  bs <- 0; cs <- 0; bi <- 1L; bj <- 0L; ci <- 1L
  for (i in seq_along(scores)) {
    cs <- cs + scores[i]
    if (cs < 0) { cs <- 0; ci <- i + 1L } else if (cs > bs) { bs <- cs; bi <- ci; bj <- i }
  }
  max(0L, bj - bi + 1L)
}

parse_single_ab1 <- function(row_df) {
  ab <- suppressWarnings(read.abif(row_df$Path))
  ss <- suppressWarnings(sangerseq(ab))

  raw_seq <- as.character(ab@data$PBAS.2)
  if (length(raw_seq) == 0 || is.na(raw_seq)) raw_seq <- as.character(ab@data$PBAS.1)
  seq_chars <- strsplit(toupper(raw_seq), "")[[1]]

  phred <- as.numeric(ab@data$PCON.2)
  if (length(phred) == 0) phred <- as.numeric(ab@data$PCON.1)
  if (length(phred) == 0) phred <- rep(20, length(seq_chars)) # Respaldo si falta PCON

  ploc <- as.integer(ab@data$PLOC.2)
  if (length(ploc) == 0) ploc <- as.integer(ab@data$PLOC.1)

  # Relación señal/ruido por fluoróforo (A, C, G, T)
  sn_ordered <- c(A = NA_real_, C = NA_real_, G = NA_real_, T = NA_real_)
  if (!is.null(ab@data[["SN%.1"]]) && !is.null(ab@data$FWO.1)) {
    fwo <- strsplit(as.character(ab@data$FWO.1), "")[[1]]
    sn_v <- as.numeric(ab@data[["SN%.1"]])
    if (length(fwo) == length(sn_v)) {
      names(sn_v) <- fwo
      sn_ordered <- sn_v[c("A", "C", "G", "T")]
    }
  }

  # Razón pico secundario / pico primario en la región central (50..700 pb)
  trace_mat <- ss@traceMatrix
  valid_ploc <- ploc[ploc >= 1L & ploc <= nrow(trace_mat)]
  peak_ratios <- sapply(valid_ploc, function(pos) {
    vals <- sort(as.numeric(trace_mat[pos, ]), decreasing = TRUE)
    if (vals[1] <= 0) return(NA_real_)
    vals[2] / vals[1]
  })
  c_start <- min(50L, length(peak_ratios))
  c_end   <- min(700L, length(peak_ratios))
  core_ratios <- if (c_end >= c_start && c_end > 0) peak_ratios[c_start:c_end] else peak_ratios
  pct_mixed_core <- mean(core_ratios >= CONFIG$SEC_PEAK_RATIO, na.rm = TRUE) * 100

  sw <- sliding_window_trim(phred, seq_chars)
  trimmed_seq   <- substr(toupper(raw_seq), sw["start"], sw["end"])
  trimmed_phred <- phred[sw["start"]:sw["end"]]

  list(
    meta = tibble(
      File                 = row_df$File,
      Isolate              = row_df$Isolate,
      Primer               = row_df$Primer,
      Direction            = row_df$Direction,
      Instrument           = ifelse(is.null(ab@data$MODL.1), "ABI", as.character(ab@data$MODL.1)),
      Raw_Length_bp        = length(phred),
      Raw_Mean_Q           = mean(phred, na.rm = TRUE),
      Raw_Median_Q         = median(phred, na.rm = TRUE),
      Bases_Q20            = sum(phred >= 20, na.rm = TRUE),
      Bases_Q30            = sum(phred >= 30, na.rm = TRUE),
      Pct_Q20              = mean(phred >= 20, na.rm = TRUE) * 100,
      SN_A                 = sn_ordered["A"],
      SN_C                 = sn_ordered["C"],
      SN_G                 = sn_ordered["G"],
      SN_T                 = sn_ordered["T"],
      SN_Mean              = mean(sn_ordered, na.rm = TRUE),
      Core_Mixed_Peaks_Pct = pct_mixed_core,
      Mott_Q20_Len         = mott_trim_len(phred, 0.01),
      Trim_Start           = sw["start"],
      Trim_End             = sw["end"],
      Trim_Len_bp          = sw["len"],
      Trim_Mean_Q          = mean(trimmed_phred, na.rm = TRUE)
    ),
    per_base = tibble(
      Isolate   = row_df$Isolate,
      Primer    = row_df$Primer,
      Direction = row_df$Direction,
      Position  = seq_along(phred),
      Base      = seq_chars,
      Phred     = phred,
      Retained  = seq_along(phred) >= sw["start"] & seq_along(phred) <= sw["end"]
    ),
    raw_seq       = toupper(raw_seq),
    raw_phred     = phred,
    trimmed_seq   = trimmed_seq,
    trimmed_phred = trimmed_phred,
    trace_matrix  = trace_mat,
    ploc          = ploc
  )
}

has_sanger <- nrow(manifest_ab1) > 0
ab1_parsed <- list()
qc_read_df <- tibble()
per_base_df <- tibble()

if (has_sanger) {
  cat("[MÓDULO 2] Analizando calidad de", nrow(manifest_ab1), "cromatograma(s) Sanger (.ab1)...\n")
  ab1_parsed <- lapply(seq_len(nrow(manifest_ab1)), function(i) parse_single_ab1(manifest_ab1[i, ]))
  names(ab1_parsed) <- paste0(manifest_ab1$Isolate, "__", manifest_ab1$Direction, "__", seq_len(nrow(manifest_ab1)))
  qc_read_df  <- bind_rows(lapply(ab1_parsed, `[[`, "meta"))
  per_base_df <- bind_rows(lapply(ab1_parsed, `[[`, "per_base"))
  write_csv(qc_read_df, file.path(DIRS$qc, "QC_lecturas_Sanger_individuales.csv"))

  # Cálculo dinámico de dimensiones según número de aislados (funciona con 1, 5, 10, 50+)
  n_ab1_iso <- length(unique(qc_read_df$Isolate))
  ncol_qc   <- ifelse(n_ab1_iso == 1, 1L, ifelse(n_ab1_iso <= 4, 2L, ifelse(n_ab1_iso <= 12, 3L, 4L)))
  nrow_qc   <- ceiling(n_ab1_iso / ncol_qc)

  # --- FIGURA 1: Panel de control de calidad Sanger (paleta EVA-01) -----------
  p1a <- ggplot(per_base_df, aes(x = Position, y = Phred, color = Direction, fill = Direction)) +
    geom_hline(yintercept = 13, linetype = "dotted",  color = PAL_EVA01$ambar,    linewidth = 0.45) +
    geom_hline(yintercept = 20, linetype = "dashed",  color = PAL_EVA01$violeta,  linewidth = 0.45) +
    geom_hline(yintercept = 30, linetype = "dotdash", color = PAL_EVA01$verde_ok, linewidth = 0.45) +
    geom_smooth(method = "loess", span = 0.15, se = TRUE, alpha = 0.20, linewidth = 0.9) +
    facet_wrap(~ paste0("Aislado ", Isolate), ncol = ncol_qc) +
    scale_color_manual(values = c("Forward" = PAL_EVA01$purpura, "Reverse" = PAL_EVA01$magenta, "Single" = PAL_EVA01$violeta), name = "Hebra") +
    scale_fill_manual(values  = c("Forward" = PAL_EVA01$lavanda, "Reverse" = PAL_EVA01$magenta, "Single" = PAL_EVA01$purpura), name = "Hebra") +
    coord_cartesian(ylim = c(0, max(42, max(per_base_df$Phred, na.rm = TRUE) * 0.85))) +
    labs(
      title    = "A. Perfiles de calidad Phred por posición nucleotídica",
      subtitle = "Suavizado LOESS (±IC 95%). Umbrales: Q13 (ámbar, p = 0.05), Q20 (violeta, p = 0.01) y Q30 (verde, p = 0.001)",
      x = "Posición en la lectura (pb)", y = "Calidad Phred (Q)"
    ) +
    theme_pub(base_size = 9.5) +
    theme(legend.position = "top")

  sn_long <- qc_read_df %>%
    dplyr::select(Isolate, Primer, SN_A, SN_C, SN_G, SN_T) %>%
    pivot_longer(starts_with("SN_"), names_to = "Channel", values_to = "SN") %>%
    mutate(Channel = sub("SN_", "", Channel), Read_ID = paste0(Isolate, "-", Primer))

  p1b <- ggplot(sn_long, aes(x = Read_ID, y = SN, fill = Channel)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.72, color = PAL_EVA01$tinta, linewidth = 0.25) +
    scale_fill_manual(values = c("A" = PAL_EVA01$control, "C" = PAL_EVA01$purpura, "G" = PAL_EVA01$violeta, "T" = PAL_EVA01$magenta), name = "Canal") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(title = "B. Relación señal/ruido (S/N%) por fluoróforo",
         subtitle = "Intensidad de señal capilar por canal",
         x = "Lectura", y = "S/N%") +
    theme_pub(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")

  p1c <- ggplot(qc_read_df, aes(x = reorder(paste0(Isolate, "-", Primer), Core_Mixed_Peaks_Pct),
                                y = Core_Mixed_Peaks_Pct, fill = Direction)) +
    geom_col(width = 0.7, color = PAL_EVA01$tinta, linewidth = 0.3, alpha = 0.92) +
    geom_text(aes(label = sprintf("%.1f%%", Core_Mixed_Peaks_Pct)), hjust = -0.14, size = 2.7, fontface = "bold", color = PAL_EVA01$tinta) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
    coord_flip() +
    scale_fill_manual(values = c("Forward" = PAL_EVA01$purpura, "Reverse" = PAL_EVA01$magenta, "Single" = PAL_EVA01$violeta), name = "Hebra") +
    labs(title = "C. Diagnóstico de picos secundarios (región 50–700 pb)",
         subtitle = "Porcentaje de sitios con pico secundario >=33% (pureza o heterogeneidad 16S)",
         x = NULL, y = "Posiciones con pico secundario (%)") +
    theme_pub(base_size = 9) +
    theme(legend.position = "top")

  fig1_h <- max(7.5, 3.6 + nrow_qc * 2.2 + min(4.5, nrow(qc_read_df) * 0.22))
  fig1 <- p1a / (p1b | p1c) +
    plot_layout(heights = c(max(1.1, nrow_qc * 0.65), 1)) +
    plot_annotation(
      title   = paste0("Control de calidad de secuenciación Sanger (gen 16S rRNA) — ", PROJ_TITLE),
      caption = paste0("Generado automáticamente con ", CONFIG$SOFTWARE_NAME, " v", CONFIG$SOFTWARE_VERSION,
                       " (", CONFIG$AUTHOR_NAME, ", @ozono7)."),
      theme   = theme(plot.title = element_text(face = "bold", size = 13, color = PAL_EVA01$tinta, hjust = 0.5),
                      plot.caption = element_text(size = 8.2, color = "#666666", hjust = 0))
    )
  save_pub_figure(fig1, "Fig1_Control_Calidad_Sanger", width = 12, height = fig1_h)

  # --- FIGURA 2: Electroferogramas vectoriales seleccionados automáticamente --
  plot_chromatogram_window <- function(parsed_obj, base_start, base_end, panel_title) {
    ploc <- parsed_obj$ploc; trace <- parsed_obj$trace_matrix
    seq_chars <- strsplit(parsed_obj$raw_seq, "")[[1]]; phred <- parsed_obj$raw_phred
    base_start <- max(1L, min(base_start, length(ploc) - 10L))
    base_end   <- min(base_end, length(ploc))
    x_min <- max(1L, ploc[base_start] - 8L); x_max <- min(nrow(trace), ploc[base_end] + 8L)

    trace_df <- as_tibble(trace[x_min:x_max, , drop = FALSE], .name_repair = "minimal") %>%
      setNames(c("A", "C", "G", "T")) %>%
      mutate(Scan = seq(x_min, x_max)) %>%
      pivot_longer(c("A", "C", "G", "T"), names_to = "Base", values_to = "Intensity")

    max_int <- max(trace_df$Intensity, na.rm = TRUE)
    base_df <- tibble(
      Base_Pos = seq(base_start, base_end),
      Scan     = ploc[base_start:base_end],
      Call     = seq_chars[base_start:base_end],
      Phred    = phred[base_start:base_end],
      Bar_H    = (phred[base_start:base_end] / 60) * max_int * 0.95
    )
    ggplot() +
      geom_col(data = base_df, aes(x = Scan, y = Bar_H), width = 7, fill = "#F3EFFA", color = "#D8CEEE", linewidth = 0.18) +
      geom_line(data = trace_df, aes(x = Scan, y = Intensity, color = Base), linewidth = 0.65, alpha = 0.92) +
      geom_text(data = base_df, aes(x = Scan, y = max_int * 1.07, label = Call, color = Call),
                size = 2.55, fontface = "bold", show.legend = FALSE) +
      geom_text(data = base_df %>% filter(Base_Pos %% 5 == 0),
                aes(x = Scan, y = -max_int * 0.08, label = Base_Pos), size = 2.2, color = PAL_EVA01$subtxt) +
      scale_color_manual(values = c("A" = "#2CA02C", "C" = PAL_EVA01$violeta, "G" = PAL_EVA01$tinta, "T" = PAL_EVA01$magenta, "N" = "#718096"),
                         name = "Base") +
      coord_cartesian(ylim = c(-max_int * 0.14, max_int * 1.16)) +
      labs(title = panel_title, x = "Índice de escaneo capilar (inferior = posición de base)", y = "Fluorescencia (RFU)") +
      theme_pub(base_size = 9.2) +
      theme(panel.grid.major.x = element_blank(), legend.position = "right")
  }

  # Selección automática de 3 regiones representativas (funciona incluso con 1 solo .ab1)
  ord_q <- order(qc_read_df$Raw_Mean_Q, decreasing = TRUE)
  best_i  <- ord_q[1]
  mid_i   <- ord_q[ceiling(length(ord_q) / 2)]
  worst_i <- ord_q[length(ord_q)]

  b_meta <- qc_read_df[best_i, ]; m_meta <- qc_read_df[mid_i, ]; w_meta <- qc_read_df[worst_i, ]
  w_tail_start <- max(50L, min(w_meta$Raw_Length_bp - 55L, w_meta$Trim_End + 10L))

  p2a <- plot_chromatogram_window(ab1_parsed[[best_i]], 180L, 230L,
           sprintf("A. Mejor calidad central: %s-%s (Q medio crudo = %.1f; bases 180–230)", b_meta$Isolate, b_meta$Primer, b_meta$Raw_Mean_Q))
  p2b <- plot_chromatogram_window(ab1_parsed[[mid_i]], 220L, 270L,
           sprintf("B. Calidad intermedia: %s-%s (Q medio crudo = %.1f; picos sec. = %.1f%%; bases 220–270)", m_meta$Isolate, m_meta$Primer, m_meta$Raw_Mean_Q, m_meta$Core_Mixed_Peaks_Pct))
  p2c <- plot_chromatogram_window(ab1_parsed[[worst_i]], w_tail_start, w_tail_start + 50L,
           sprintf("C. Región terminal descartada: %s-%s (bases %d–%d; pérdida de resolución capilar)", w_meta$Isolate, w_meta$Primer, w_tail_start, w_tail_start + 50L))

  fig2 <- p2a / p2b / p2c +
    plot_layout(guides = "collect") +
    plot_annotation(
      title    = paste0("Diagnóstico electroferográfico automático — ", PROJ_TITLE),
      subtitle = "Ejemplos representativos seleccionados automáticamente (mejor núcleo, caso intermedio y cola 3' recortada)",
      caption  = "Barras lavanda de fondo = calidad Phred (escala 0–60). Trazas: A (verde), C (violeta), G (negro), T (magenta).",
      theme    = theme(plot.title = element_text(face = "bold", size = 13, color = PAL_EVA01$tinta, hjust = 0.5),
                       plot.subtitle = element_text(size = 9.5, color = PAL_EVA01$subtxt, hjust = 0.5),
                       plot.caption = element_text(size = 8.2, color = "#718096", hjust = 0))
    )
  save_pub_figure(fig2, "Fig2_Electroferogramas_Diagnostico", width = 12, height = 8.8)
} else {
  cat("[MÓDULO 2] Entrada exclusivamente FASTA detectada: se omiten trazas Sanger (.ab1) y se aplicará QC de secuencias.\n")
}

# ==============================================================================
# MÓDULO 3: ENSAMBLAJE CONSENSO BIDIRECCIONAL Y NORMALIZACIÓN DE ORIENTACIÓN
# ==============================================================================
# ¿QUÉ HACE ESTE BLOQUE?
#   - Si un aislado tiene lecturas Forward + Reverse (.ab1), ensambla una
#     secuencia consenso ponderada por calidad Phred (modelo Ewing & Green /
#     Phrap), corrigiendo discrepancias y suprimiendo indeles stutter.
#   - Si un aislado tiene solo 1 lectura .ab1 o proviene de FASTA, conserva la
#     secuencia recortada/curada.
#   - En TODOS los casos verifica automáticamente la orientación 5' -> 3'
#     (sentido canónico del gen 16S rRNA) y la corrige si está invertida.
#
# [PASO 3.1] Alineamiento por solapamiento y llamado consenso columna a columna
#   -> Qué hace: Invierte y complementa la hebra Reverse (y su vector Phred),
#      alinea Forward vs revcomp(Reverse) y suma Q_F + Q_R cuando coinciden.
#      Si hay discrepancia, elige la base con mayor calidad Phred; si hay una
#      inserción en una sola hebra (stutter capilar), la suprime salvo que su
#      calidad supere claramente (+3) a la hebra opuesta.
#   -> Por qué importa: Duplica la confianza estadística (pasa de Q15-20 a Q30+)
#      y elimina errores de secuenciación antes de consultar bases taxonómicas.
#   -> Salidas generadas: Tabla 1 (CSV/TSV/HTML), archivos FASTA curados y Fig3.

cat("\n[MÓDULO 3] Construyendo secuencias curadas/consenso para todos los aislados...\n")

iupac_pair <- function(b1, b2) {
  pair <- paste(sort(c(b1, b2)), collapse = "")
  switch(pair, "AG" = "R", "CT" = "Y", "CG" = "S", "AT" = "W", "GT" = "K", "AC" = "M", b1)
}

assemble_bidirectional_sanger <- function(fwd_obj, rev_obj, isolate_id) {
  fwd_seq_str <- fwd_obj$trimmed_seq; fwd_q <- fwd_obj$trimmed_phred
  rev_rc_str  <- as.character(reverseComplement(DNAString(rev_obj$trimmed_seq)))
  rev_rc_q    <- rev(rev_obj$trimmed_phred)

  sub_mat <- pwalign::nucleotideSubstitutionMatrix(match = 2, mismatch = -1, baseOnly = FALSE, type = "DNA")
  aln <- pwalign::pairwiseAlignment(DNAString(fwd_seq_str), DNAString(rev_rc_str),
                                    type = "overlap", substitutionMatrix = sub_mat, gapOpening = 5, gapExtension = 1)
  if (nchar(as.character(alignedPattern(aln))) < 150L) {
    aln <- pwalign::pairwiseAlignment(DNAString(fwd_seq_str), DNAString(rev_rc_str),
                                      type = "local", substitutionMatrix = sub_mat, gapOpening = 5, gapExtension = 1)
  }

  p_start <- start(pattern(aln)); p_end <- end(pattern(aln))
  s_start <- start(subject(aln)); s_end <- end(subject(aln))
  fwd_chars <- strsplit(fwd_seq_str, "")[[1]]; rev_chars <- strsplit(rev_rc_str, "")[[1]]
  aln_p <- strsplit(as.character(alignedPattern(aln)), "")[[1]]
  aln_s <- strsplit(as.character(alignedSubject(aln)), "")[[1]]

  left_f <- p_start - 1L; left_r <- s_start - 1L
  right_f <- length(fwd_chars) - p_end; right_r <- length(rev_chars) - s_end

  full_f <- character(0); full_fq <- numeric(0)
  full_r <- character(0); full_rq <- numeric(0)

  if (left_f > 0 && left_f >= left_r) {
    full_f <- c(full_f, fwd_chars[1:left_f]); full_fq <- c(full_fq, fwd_q[1:left_f])
    full_r <- c(full_r, rep("-", left_f));    full_rq <- c(full_rq, rep(0, left_f))
  } else if (left_r > 0) {
    full_f <- c(full_f, rep("-", left_r));    full_fq <- c(full_fq, rep(0, left_r))
    full_r <- c(full_r, rev_chars[1:left_r]); full_rq <- c(full_rq, rev_rc_q[1:left_r])
  }

  ov_fq <- numeric(length(aln_p)); ov_rq <- numeric(length(aln_s))
  fi <- p_start; ri <- s_start
  for (k in seq_along(aln_p)) {
    if (aln_p[k] != "-") { ov_fq[k] <- fwd_q[fi]; fi <- fi + 1L }
    if (aln_s[k] != "-") { ov_rq[k] <- rev_rc_q[ri]; ri <- ri + 1L }
  }
  ov_s_col <- length(full_f) + 1L
  full_f <- c(full_f, aln_p); full_fq <- c(full_fq, ov_fq)
  full_r <- c(full_r, aln_s); full_rq <- c(full_rq, ov_rq)
  ov_e_col <- length(full_f)

  if (right_r > 0 && right_r >= right_f) {
    ir <- (s_end + 1L):length(rev_chars)
    full_f <- c(full_f, rep("-", length(ir))); full_fq <- c(full_fq, rep(0, length(ir)))
    full_r <- c(full_r, rev_chars[ir]);        full_rq <- c(full_rq, rev_rc_q[ir])
  } else if (right_f > 0) {
    ifw <- (p_end + 1L):length(fwd_chars)
    full_f <- c(full_f, fwd_chars[ifw]);        full_fq <- c(full_fq, fwd_q[ifw])
    full_r <- c(full_r, rep("-", length(ifw))); full_rq <- c(full_rq, rep(0, length(ifw)))
  }

  local_q <- function(qv, pos) {
    v <- qv[max(1L, pos - 3L):min(length(qv), pos + 3L)]
    v <- v[v > 0]
    if (length(v) == 0) 0 else mean(v)
  }

  cons_b <- character(0); cons_q <- numeric(0); cons_cov <- integer(0)
  n_agree <- 0L; n_mism <- 0L; n_iupac <- 0L; n_indel <- 0L

  for (k in seq_along(full_f)) {
    bf <- full_f[k]; qf <- full_fq[k]; br <- full_r[k]; qr <- full_rq[k]
    in_ov <- (k >= ov_s_col && k <= ov_e_col)
    if (bf != "-" && br != "-") {
      if (bf == br) {
        cons_b <- c(cons_b, bf); cons_q <- c(cons_q, min(60, qf + qr)); cons_cov <- c(cons_cov, 2L)
        n_agree <- n_agree + 1L
      } else if (abs(qf - qr) >= CONFIG$CONSENSUS_DIFF_Q) {
        cons_b <- c(cons_b, ifelse(qf > qr, bf, br))
        cons_q <- c(cons_q, max(5, abs(qf - qr))); cons_cov <- c(cons_cov, 2L)
        n_mism <- n_mism + 1L
      } else {
        if (min(qf, qr) >= 15 && bf %in% c("A","C","G","T") && br %in% c("A","C","G","T")) {
          cons_b <- c(cons_b, iupac_pair(bf, br)); cons_q <- c(cons_q, min(qf, qr)); n_iupac <- n_iupac + 1L
        } else {
          cons_b <- c(cons_b, ifelse(qf >= qr, bf, br)); cons_q <- c(cons_q, max(qf, qr)); n_mism <- n_mism + 1L
        }
        cons_cov <- c(cons_cov, 2L)
      }
    } else if (bf != "-" && br == "-") {
      if (!in_ov || qf >= local_q(full_rq, k) + CONFIG$INDEL_STUTTER_MARGIN) {
        cons_b <- c(cons_b, bf); cons_q <- c(cons_q, ifelse(in_ov, max(5, qf - 5), qf)); cons_cov <- c(cons_cov, 1L)
      } else { n_indel <- n_indel + 1L }
    } else if (bf == "-" && br != "-") {
      if (!in_ov || qr >= local_q(full_fq, k) + CONFIG$INDEL_STUTTER_MARGIN) {
        cons_b <- c(cons_b, br); cons_q <- c(cons_q, ifelse(in_ov, max(5, qr - 5), qr)); cons_cov <- c(cons_cov, 1L)
      } else { n_indel <- n_indel + 1L }
    }
  }

  si <- 1L; ei <- length(cons_b)
  while (si < ei && (cons_q[si] < CONFIG$MIN_CONSENSUS_END_Q || cons_b[si] == "N")) si <- si + 1L
  while (ei > si && (cons_q[ei] < CONFIG$MIN_CONSENSUS_END_Q || cons_b[ei] == "N")) ei <- ei - 1L
  cons_b <- cons_b[si:ei]; cons_q <- cons_q[si:ei]; cons_cov <- cons_cov[si:ei]

  list(
    isolate   = isolate_id,
    mode      = "Bidireccional (F+R)",
    consensus = paste(cons_b, collapse = ""),
    cons_q    = cons_q,
    cons_cov  = cons_cov,
    summary = tibble(
      Isolate              = isolate_id,
      Input_Mode           = "Bidireccional (F+R)",
      Fwd_Trim_bp          = nchar(fwd_seq_str),
      Fwd_Mean_Q           = mean(fwd_q),
      Rev_Trim_bp          = nchar(rev_rc_str),
      Rev_Mean_Q           = mean(rev_rc_q),
      Consensus_bp         = length(cons_b),
      Overlap_2x_bp        = sum(cons_cov == 2L),
      Overlap_Pct          = mean(cons_cov == 2L) * 100,
      Overlap_Identity_Pct = ifelse((n_agree + n_mism + n_iupac) > 0, n_agree / (n_agree + n_mism + n_iupac) * 100, NA_real_),
      Indels_Resolved      = n_indel,
      IUPAC_Ambiguities    = sum(!cons_b %in% c("A","C","G","T")),
      Consensus_Mean_Q     = mean(cons_q),
      GC_Content_Pct       = sum(cons_b %in% c("G","C","S")) / length(cons_b) * 100,
      Max_Mixed_Peaks_Pct  = max(fwd_obj$meta$Core_Mixed_Peaks_Pct, rev_obj$meta$Core_Mixed_Peaks_Pct, na.rm = TRUE)
    )
  )
}

assemblies <- list()

# 3.1 Procesar aislados provenientes de .ab1 (bidireccionales o unidireccionales)
if (has_sanger) {
  ab1_isos <- sort(unique(manifest_ab1$Isolate))
  for (iso in ab1_isos) {
    idx_iso <- which(manifest_ab1$Isolate == iso)
    idx_f   <- idx_iso[manifest_ab1$Direction[idx_iso] == "Forward"]
    idx_r   <- idx_iso[manifest_ab1$Direction[idx_iso] == "Reverse"]

    if (length(idx_f) >= 1 && length(idx_r) >= 1) {
      # Si hubiera réplicas técnicas, seleccionar automáticamente la de mayor Q medio
      best_f <- idx_f[which.max(qc_read_df$Trim_Mean_Q[idx_f])]
      best_r <- idx_r[which.max(qc_read_df$Trim_Mean_Q[idx_r])]
      assemblies[[iso]] <- assemble_bidirectional_sanger(ab1_parsed[[best_f]], ab1_parsed[[best_r]], iso)
    } else {
      # Aislado con 1 sola lectura .ab1 (Forward, Reverse o Single)
      best_s <- idx_iso[which.max(qc_read_df$Trim_Mean_Q[idx_iso])]
      obj_s  <- ab1_parsed[[best_s]]
      seq_s  <- obj_s$trimmed_seq
      q_s    <- obj_s$trimmed_phred
      if (obj_s$meta$Direction == "Reverse") {
        seq_s <- as.character(reverseComplement(DNAString(seq_s)))
        q_s   <- rev(q_s)
      }
      ch <- strsplit(seq_s, "")[[1]]
      assemblies[[iso]] <- list(
        isolate = iso, mode = paste0("Unidireccional (", obj_s$meta$Primer, ")"),
        consensus = seq_s, cons_q = q_s, cons_cov = rep(1L, length(ch)),
        summary = tibble(
          Isolate = iso, Input_Mode = paste0("Unidireccional (", obj_s$meta$Primer, ")"),
          Fwd_Trim_bp = ifelse(obj_s$meta$Direction != "Reverse", length(ch), NA_integer_),
          Fwd_Mean_Q  = ifelse(obj_s$meta$Direction != "Reverse", mean(q_s), NA_real_),
          Rev_Trim_bp = ifelse(obj_s$meta$Direction == "Reverse", length(ch), NA_integer_),
          Rev_Mean_Q  = ifelse(obj_s$meta$Direction == "Reverse", mean(q_s), NA_real_),
          Consensus_bp = length(ch), Overlap_2x_bp = 0L, Overlap_Pct = 0,
          Overlap_Identity_Pct = NA_real_, Indels_Resolved = 0L,
          IUPAC_Ambiguities = sum(!ch %in% c("A","C","G","T")),
          Consensus_Mean_Q = mean(q_s),
          GC_Content_Pct = sum(ch %in% c("G","C","S")) / length(ch) * 100,
          Max_Mixed_Peaks_Pct = obj_s$meta$Core_Mixed_Peaks_Pct
        )
      )
    }
  }
}

# 3.2 Incorporar eventuales secuencias FASTA pre-ensambladas
if (length(fasta_inputs) > 0) {
  for (nm in names(fasta_inputs)) {
    iso <- if (nm %in% names(assemblies)) paste0(nm, "_FASTA") else nm
    seq_s <- gsub("[^ACGTURYSWKMBDHVN]", "", fasta_inputs[[nm]]$seq)
    seq_s <- gsub("U", "T", seq_s)
    ch <- strsplit(seq_s, "")[[1]]
    assemblies[[iso]] <- list(
      isolate = iso, mode = "FASTA pre-ensamblado",
      consensus = seq_s, cons_q = rep(NA_real_, length(ch)), cons_cov = rep(1L, length(ch)),
      summary = tibble(
        Isolate = iso, Input_Mode = "FASTA pre-ensamblado",
        Fwd_Trim_bp = NA_integer_, Fwd_Mean_Q = NA_real_,
        Rev_Trim_bp = NA_integer_, Rev_Mean_Q = NA_real_,
        Consensus_bp = length(ch), Overlap_2x_bp = NA_integer_, Overlap_Pct = NA_real_,
        Overlap_Identity_Pct = NA_real_, Indels_Resolved = 0L,
        IUPAC_Ambiguities = sum(!ch %in% c("A","C","G","T")),
        Consensus_Mean_Q = NA_real_,
        GC_Content_Pct = sum(ch %in% c("G","C","S")) / length(ch) * 100,
        Max_Mixed_Peaks_Pct = NA_real_
      )
    )
  }
}

isolates <- names(assemblies)
n_iso    <- length(isolates)
assembly_df <- bind_rows(lapply(assemblies, `[[`, "summary"))

# ==============================================================================
# MÓDULO 4: DESCARGA DE 4 BASES DE DATOS CURADAS + ORIENTACIÓN + CONSENSO MULTI-BD
# ==============================================================================
# ¿QUÉ HACE ESTE BLOQUE?
#   1. Verifica/descarga (una sola vez en 'bases_datos_referencia/') 4 bases
#      independientes de 16S rRNA de estándar internacional:
#        - NCBI RefSeq Targeted Loci (Bacteria + Archaea Cepas Tipo)
#        - RDP Release 19 (Ribosomal Database Project)
#        - GTDB Release 220 (Genome Taxonomy Database)
#        - SILVA SSU NR99 v138.2 (si no se pasó --skip-silva)
#   2. Verifica automáticamente que todas las secuencias estén en orientación
#      canónica 5'->3' usando un perfil de referencia 16S (y corrige si están
#      en hebra antisentido).
#   3. Ejecuta cribado por 5-mers en bloques (RAM < 250 MB incluso sobre 452k
#      secuencias de SILVA) + alineamiento local exacto Smith-Waterman (pwalign)
#      en las 4 bases y calcula el Consenso Taxonómico Multi-Base (concordancia X/4).
#
# [PASO 4.1 -> 4.4] Descarga única en caché -> Auto-orientación -> 4 Bases -> Consenso
#   -> Qué hace: Descarga cada base solo si no existe en 'bases_datos_referencia/'
#      (las futuras corridas reutilizan el caché local sin volver a descargar),
#      alinea cada aislado contra las 4 bases y reconcilia sinonimias históricas.
#   -> Por qué importa: Evita depender de una sola base o de secuencias sin curar;
#      la concordancia entre las cuatro bases aumenta la confianza de la asignación.
#   -> Salidas generadas: Tablas 2, 3 y S1 (CSV/TSV/HTML), Fig4 y Fig5.

cat("\n[MÓDULO 4] Preparando las 4 bases de datos curadas de referencia 16S rRNA...\n")

ensure_database <- function(url, dest_path, label, min_bytes = 50000) {
  if (file.exists(dest_path) && file.info(dest_path)$size >= min_bytes) {
    cat(sprintf("  [OK] Caché local: %-24s (%.2f MB)\n", label, file.info(dest_path)$size / 1e6))
    return(TRUE)
  }
  cat(sprintf("  [DL] Descargando %-24s desde servidor oficial...\n", label))
  ok <- tryCatch({
    resp <- httr::GET(url, httr::write_disk(dest_path, overwrite = TRUE), httr::timeout(300))
    httr::stop_for_status(resp)
    file.exists(dest_path) && file.info(dest_path)$size >= min_bytes
  }, error = function(e) {
    warning("No se pudo descargar ", label, ": ", conditionMessage(e))
    if (file.exists(dest_path)) unlink(dest_path)
    FALSE
  })
  if (ok) cat(sprintf("  [OK] Descargada  : %-24s (%.2f MB)\n", label, file.info(dest_path)$size / 1e6))
  ok
}

db_ok <- list(
  refseq_bac = ensure_database(CONFIG$DB_URLS$refseq_bac, CONFIG$DB_FILES$refseq_bac, "NCBI RefSeq Bacteria 16S"),
  refseq_arc = ensure_database(CONFIG$DB_URLS$refseq_arc, CONFIG$DB_FILES$refseq_arc, "NCBI RefSeq Archaea 16S"),
  rdp19      = ensure_database(CONFIG$DB_URLS$rdp19,      CONFIG$DB_FILES$rdp19,      "RDP Release 19"),
  gtdb220    = ensure_database(CONFIG$DB_URLS$gtdb220,    CONFIG$DB_FILES$gtdb220,    "GTDB Release 220"),
  silva138   = if (CONFIG$USE_SILVA) ensure_database(CONFIG$DB_URLS$silva138, CONFIG$DB_FILES$silva138, "SILVA SSU v138.2") else FALSE
)
if (!db_ok$refseq_bac) stop("Se requiere al menos la base NCBI RefSeq Bacteria 16S para continuar.")

# Cargar NCBI RefSeq (Bacteria + Archaea)
refseq_db <- Biostrings::readDNAStringSet(CONFIG$DB_FILES$refseq_bac)
if (db_ok$refseq_arc) refseq_db <- c(refseq_db, Biostrings::readDNAStringSet(CONFIG$DB_FILES$refseq_arc))
cat("  -> NCBI RefSeq 16S cargada:", format(length(refseq_db), big.mark = ","), "cepas tipo (Bacteria + Archaea).\n")

# --- 4.1 Auto-verificación y corrección de orientación 5' -> 3' ---------------
sample_ref_idx <- seq(1L, length(refseq_db), length.out = min(600L, length(refseq_db))) %>% round() %>% unique()
ref_centroid_k5 <- colMeans(Biostrings::oligonucleotideFrequency(refseq_db[sample_ref_idx], width = 5, as.prob = TRUE))
ref_centroid_k5 <- ref_centroid_k5 / sqrt(sum(ref_centroid_k5^2))

orientation_status <- character(n_iso)
for (i in seq_along(isolates)) {
  iso <- isolates[i]
  d_fwd <- DNAString(assemblies[[iso]]$consensus)
  d_rev <- reverseComplement(d_fwd)
  k5_f  <- as.numeric(Biostrings::oligonucleotideFrequency(d_fwd, width = 5, as.prob = TRUE))
  k5_r  <- as.numeric(Biostrings::oligonucleotideFrequency(d_rev, width = 5, as.prob = TRUE))
  sim_f <- sum((k5_f / max(1e-9, sqrt(sum(k5_f^2)))) * ref_centroid_k5)
  sim_r <- sum((k5_r / max(1e-9, sqrt(sum(k5_r^2)))) * ref_centroid_k5)
  if (sim_r > sim_f + 0.025) {
    assemblies[[iso]]$consensus <- as.character(d_rev)
    if (!all(is.na(assemblies[[iso]]$cons_q))) {
      assemblies[[iso]]$cons_q   <- rev(assemblies[[iso]]$cons_q)
      assemblies[[iso]]$cons_cov <- rev(assemblies[[iso]]$cons_cov)
    }
    orientation_status[i] <- "Invertida -> Corregida a 5'->3'"
    cat("  [ORIENTACIÓN] Aislado", iso, "estaba en cadena antisentido; invertido automáticamente a 5'->3'.\n")
  } else {
    orientation_status[i] <- "5'->3' verificada"
  }
}
assembly_df$Orientation <- orientation_status

# Guardar Tabla 1 y FASTAs curados ya orientados 5'->3'
write_csv(assembly_df, file.path(DIRS$tables, "Tabla1_QC_y_Ensamblaje_Consenso.csv"))
write_tsv(assembly_df, file.path(DIRS$tables, "Tabla1_QC_y_Ensamblaje_Consenso.tsv"))

cons_set <- DNAStringSet(setNames(sapply(assemblies, `[[`, "consensus"),
                                  paste0("ISO_", isolates, "_16S")))
writeXStringSet(cons_set, file.path(DIRS$seqs, "Consensos_16S_todos_los_aislados.fasta"))
for (iso in isolates) {
  s1 <- DNAStringSet(setNames(assemblies[[iso]]$consensus,
                              paste0(iso, " 16S ribosomal RNA gene, partial sequence [", PROJ_NAME, "]")))
  writeXStringSet(s1, file.path(DIRS$seqs, paste0("Aislado_", iso, "_16S_curado.fasta")))
}

# --- FIGURA 3: Ensamblaje bidireccional (paleta EVA-01) -----------------------
bidir_isos <- assembly_df %>% filter(Input_Mode == "Bidireccional (F+R)") %>% pull(Isolate)
if (length(bidir_isos) > 0) {
  cons_prof_df <- bind_rows(lapply(assemblies[bidir_isos], function(a) {
    tibble(
      Isolate = a$isolate, Position = seq_along(a$cons_q), Phred = a$cons_q,
      Coverage = factor(ifelse(a$cons_cov == 2L, "Cobertura 2x (F+R)", "Cobertura 1x (extremo)"),
                        levels = c("Cobertura 2x (F+R)", "Cobertura 1x (extremo)"))
    )
  }))
  ncol_3 <- ifelse(length(bidir_isos) == 1, 1L, ifelse(length(bidir_isos) <= 4, 2L, 3L))
  p3a <- ggplot(cons_prof_df, aes(x = Position, y = Phred, color = Coverage)) +
    geom_hline(yintercept = 20, linetype = "dashed",  color = PAL_EVA01$violeta,  linewidth = 0.45) +
    geom_hline(yintercept = 30, linetype = "dotdash", color = PAL_EVA01$verde_ok, linewidth = 0.45) +
    geom_point(alpha = 0.28, size = 0.6) +
    geom_smooth(aes(group = 1), method = "loess", span = 0.14, se = FALSE, color = PAL_EVA01$magenta, linewidth = 0.9) +
    facet_wrap(~ paste0("Aislado ", Isolate), ncol = ncol_3) +
    scale_color_manual(values = c("Cobertura 2x (F+R)" = PAL_EVA01$violeta, "Cobertura 1x (extremo)" = PAL_EVA01$ambar), name = "Profundidad") +
    coord_cartesian(ylim = c(0, 62)) +
    labs(title = "A. Calidad Phred efectiva tras consenso bidireccional",
         subtitle = "En solapamiento 2x concordante: Q consenso = min(60, Q Forward + Q Reverse) (modelo Ewing y Green / Phrap)",
         x = "Posición en secuencia consenso (pb)", y = "Phred efectivo (Q)") +
    theme_pub(base_size = 9.5) + theme(legend.position = "top")

  q_gain_df <- assembly_df %>% filter(Isolate %in% bidir_isos) %>%
    dplyr::select(Isolate, `Forward` = Fwd_Mean_Q, `Reverse` = Rev_Mean_Q, `Consenso (F+R)` = Consensus_Mean_Q) %>%
    pivot_longer(-Isolate, names_to = "Stage", values_to = "Mean_Q") %>%
    mutate(Stage = factor(Stage, levels = c("Forward", "Reverse", "Consenso (F+R)")))

  p3b <- ggplot(q_gain_df, aes(x = Isolate, y = Mean_Q, fill = Stage)) +
    geom_hline(yintercept = 20, linetype = "dashed",  color = PAL_EVA01$violeta,  linewidth = 0.45) +
    geom_hline(yintercept = 30, linetype = "dotdash", color = PAL_EVA01$verde_ok, linewidth = 0.45) +
    geom_col(position = position_dodge(width = 0.78), width = 0.72, color = PAL_EVA01$tinta, linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.1f", Mean_Q)), position = position_dodge(width = 0.78), vjust = -0.35, size = 2.8, fontface = "bold", color = PAL_EVA01$tinta) +
    scale_fill_manual(values = c("Forward" = PAL_EVA01$lavanda, "Reverse" = PAL_EVA01$magenta, "Consenso (F+R)" = PAL_EVA01$violeta), name = "Etapa") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(title = "B. Ganancia de calidad Phred por consenso",
         subtitle = sprintf("Rango Phred del consenso: Q%.1f a Q%.1f",
                            min(assembly_df$Consensus_Mean_Q[assembly_df$Isolate %in% bidir_isos], na.rm = TRUE),
                            max(assembly_df$Consensus_Mean_Q[assembly_df$Isolate %in% bidir_isos], na.rm = TRUE)),
         x = "Aislado", y = "Phred medio (Q)") +
    theme_pub(base_size = 9.5) + theme(legend.position = "top")

  p3c <- ggplot(assembly_df %>% filter(Isolate %in% bidir_isos), aes(x = Isolate)) +
    geom_col(aes(y = Consensus_bp, fill = "Longitud total consenso"), width = 0.65, color = PAL_EVA01$tinta, linewidth = 0.3) +
    geom_col(aes(y = Overlap_2x_bp, fill = "Región solapada 2x (F+R)"), width = 0.65, color = PAL_EVA01$tinta, linewidth = 0.3) +
    geom_text(aes(y = Consensus_bp, label = paste0(Consensus_bp, " pb\n(", round(Overlap_Pct, 0), "% 2x)")),
              vjust = -0.25, size = 2.7, fontface = "bold", color = PAL_EVA01$tinta) +
    scale_fill_manual(values = c("Longitud total consenso" = PAL_EVA01$control, "Región solapada 2x (F+R)" = PAL_EVA01$purpura), name = "Cobertura") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.24))) +
    labs(title = "C. Longitud ensamblada y soporte 2x",
         subtitle = "Amplicón 16S curado listo para identificación",
         x = "Aislado", y = "Longitud (pb)") +
    theme_pub(base_size = 9.5) + theme(legend.position = "top")

  fig3 <- p3a / (p3b | p3c) + plot_layout(heights = c(1.25, 1)) +
    plot_annotation(
      title   = paste0("Ensamblaje bidireccional consenso y ganancia de calidad — ", PROJ_TITLE),
      caption = "Alineamiento por solapamiento (pwalign) con supresión conservadora de indeles stutter y desempate ponderado por Phred.",
      theme   = theme(plot.title = element_text(face = "bold", size = 13, color = PAL_EVA01$tinta, hjust = 0.5),
                      plot.caption = element_text(size = 8.2, color = "#666666", hjust = 0))
    )
  save_pub_figure(fig3, "Fig3_Ensamblaje_Bidireccional_Consenso", width = 12, height = 9.0)
} else {
  p3_alt <- ggplot(assembly_df, aes(x = reorder(Isolate, Consensus_bp), y = Consensus_bp, fill = GC_Content_Pct)) +
    geom_col(width = 0.65, color = PAL_EVA01$tinta, linewidth = 0.35) +
    geom_text(aes(label = sprintf("%d pb (%.1f%% GC)", Consensus_bp, GC_Content_Pct)), hjust = -0.1, size = 3.1, fontface = "bold", color = PAL_EVA01$tinta) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.28))) +
    coord_flip() +
    scale_fill_gradientn(colors = PAL_EVA01$seq_grad, name = "%GC") +
    labs(title = paste0("Control de longitud y contenido %GC de secuencias curadas — ", PROJ_TITLE),
         subtitle = "Secuencias verificadas en orientación canónica 5'->3' (entrada unidireccional o FASTA)",
         x = "Aislado", y = "Longitud curada (pb)") +
    theme_pub(base_size = 10)
  save_pub_figure(p3_alt, "Fig3_Ensamblaje_Bidireccional_Consenso", width = 10.5, height = max(4.8, 2.5 + n_iso * 0.45))
}

# --- 4.2 Cribado por 5-mers en bloques y alineamiento Smith-Waterman ----------
# ¿POR QUÉ USAR CRIBADO EN BLOQUES?
#   SILVA v138.2 tiene 352,047 secuencias. Evaluar 5-mers (1,024 pentámeros) en
#   bloques de 25,000 secuencias mantiene el pico de memoria debajo de ~250 MB
#   y recorre casi medio millón de secuencias en pocos segundos usando BLAS.

search_db_chunked_sw <- function(query_set, db_seqs, db_label, parser_fn,
                                 top_kmer = CONFIG$KMER_TOP_OTHER_DB,
                                 top_report = 5L,
                                 chunk_size = CONFIG$KMER_CHUNK_SIZE) {
  n_q   <- length(query_set)
  n_db  <- length(db_seqs)
  cat(sprintf("  -> [%s] Cribando %s secuencias en bloques de %s (5-mers) + Smith-Waterman exacto...\n",
              db_label, format(n_db, big.mark = ","), format(chunk_size, big.mark = ",")))

  q_k5 <- Biostrings::oligonucleotideFrequency(query_set, width = 5, as.prob = TRUE)
  q_n  <- sqrt(rowSums(q_k5^2)); q_n[q_n == 0] <- 1
  q_u  <- q_k5 / q_n

  # Mantener los top_kmer mejores índices y puntajes por consulta a lo largo de los bloques
  best_idx_list <- replicate(n_q, integer(0), simplify = FALSE)
  best_sim_list <- replicate(n_q, numeric(0), simplify = FALSE)

  starts <- seq(1L, n_db, by = chunk_size)
  for (st in starts) {
    en <- min(n_db, st + chunk_size - 1L)
    sub_k5 <- Biostrings::oligonucleotideFrequency(db_seqs[st:en], width = 5, as.prob = TRUE)
    rn <- sqrt(rowSums(sub_k5^2)); rn[rn == 0] <- 1
    sim_blk <- q_u %*% t(sub_k5 / rn) # [n_q x chunk_len]

    for (qi in seq_len(n_q)) {
      v <- sim_blk[qi, ]
      k_take <- min(top_kmer, length(v))
      ord <- order(v, decreasing = TRUE)[seq_len(k_take)]
      cand_i <- c(best_idx_list[[qi]], st + ord - 1L)
      cand_s <- c(best_sim_list[[qi]], v[ord])
      top_o  <- order(cand_s, decreasing = TRUE)[seq_len(min(top_kmer, length(cand_s)))]
      best_idx_list[[qi]] <- cand_i[top_o]
      best_sim_list[[qi]] <- cand_s[top_o]
    }
    rm(sub_k5, sim_blk)
  }

  blastn_mat <- pwalign::nucleotideSubstitutionMatrix(match = 2, mismatch = -3, baseOnly = FALSE, type = "DNA")
  out_list <- vector("list", n_q)

  for (qi in seq_len(n_q)) {
    q_name <- names(query_set)[qi]
    iso_id <- sub("^ISO_", "", sub("_16S$", "", q_name))
    q_seq  <- query_set[[qi]]
    q_len  <- length(q_seq)
    c_idx  <- best_idx_list[[qi]]
    c_sim  <- best_sim_list[[qi]]

    rows <- lapply(seq_along(c_idx), function(j) {
      ri <- c_idx[j]
      s_seq <- db_seqs[[ri]]
      hdr   <- names(db_seqs)[ri]
      aln   <- pwalign::pairwiseAlignment(q_seq, s_seq, type = "local",
                                          substitutionMatrix = blastn_mat, gapOpening = 5, gapExtension = 2)
      ap <- strsplit(as.character(alignedPattern(aln)), "")[[1]]
      as_c <- strsplit(as.character(alignedSubject(aln)), "")[[1]]
      aln_len <- length(ap)
      gaps    <- sum(ap == "-" | as_c == "-")
      ident   <- sum(ap == as_c & ap != "-")
      mism    <- aln_len - ident - gaps
      pct_id  <- (ident / aln_len) * 100
      q_cov   <- (end(pattern(aln)) - start(pattern(aln)) + 1L) / q_len * 100
      raw_sc  <- as.numeric(score(aln))
      bit_sc  <- (1.28 * raw_sc - log(0.46)) / log(2)

      parsed <- parser_fn(hdr)
      tibble(
        Database        = db_label,
        Isolate         = iso_id,
        Query_Len_bp    = q_len,
        Accession       = parsed$accession,
        Domain          = parsed$domain,
        Phylum          = parsed$phylum,
        Class           = parsed$class,
        Order           = parsed$order,
        Family          = parsed$family,
        Genus           = parsed$genus,
        Species         = parsed$species,
        Strain          = parsed$strain,
        Hit_Header      = hdr,
        Identity_bp     = ident,
        Align_Len_bp    = aln_len,
        Mismatches      = mism,
        Gaps            = gaps,
        Pct_Identity    = round(pct_id, 3),
        Query_Cover_Pct = round(q_cov, 2),
        Bit_Score       = round(bit_sc, 1),
        Kmer5_Cosine    = round(c_sim[j], 4),
        Ref_Index       = ri
      )
    })

    out_list[[qi]] <- bind_rows(rows) %>%
      arrange(desc(Bit_Score), desc(Pct_Identity)) %>%
      mutate(Rank = row_number()) %>%
      dplyr::select(Database, Isolate, Rank, everything()) %>%
      slice_head(n = top_report)
  }
  bind_rows(out_list)
}

# Parsers específicos de encabezados para cada una de las 4 bases de datos
parse_hdr_refseq <- function(hdr) {
  acc <- str_extract(hdr, "^[^\\s]+")
  def <- str_trim(sub("^[^\\s]+\\s+", "", hdr))
  sp_m <- str_match(def, "^([A-Z][a-z]+\\s+[a-z]+(?:\\s+subsp\\.\\s+[a-z]+)?)\\s+strain\\s+([^,]+?)\\s+16S")
  sp   <- ifelse(!is.na(sp_m[, 2]), sp_m[, 2], str_extract(def, "^[A-Z][a-z]+\\s+[a-z]+"))
  st   <- ifelse(!is.na(sp_m[, 3]), str_trim(sp_m[, 3]),
                 str_extract(def, "(?:DSM|ATCC|JCM|NBRC|NCDO|NRRL|LMG|CCUG|CIP|KCTC|CGMCC)\\s*[A-Za-z0-9-]+"))
  if (is.na(st)) st <- "Type"
  gen  <- str_extract(sp, "^[A-Z][a-z]+")
  list(accession = acc, domain = NA_character_, phylum = NA_character_, class = NA_character_,
       order = NA_character_, family = NA_character_, genus = gen, species = sp, strain = st)
}

parse_hdr_rdp19 <- function(hdr) {
  toks <- strsplit(hdr, ";")[[1]]
  toks <- toks[nzchar(toks)]
  get_t <- function(k) if (length(toks) >= k) str_trim(toks[k]) else NA_character_
  gen <- get_t(6); ep <- get_t(7)
  sp  <- if (!is.na(gen) && !is.na(ep) && !grepl("^unclassified|^uncultured", ep, ignore.case = TRUE)) {
    if (grepl("\\s", ep)) ep else paste(gen, ep)
  } else { paste(gen, "sp.") }
  list(accession = "RDP_v19", domain = get_t(1), phylum = get_t(2), class = get_t(3),
       order = get_t(4), family = get_t(5), genus = gen, species = sp, strain = "RDP curated")
}

parse_hdr_gtdb220 <- function(hdr) {
  toks <- strsplit(hdr, ";")[[1]]
  get_t <- function(k) if (length(toks) >= k) str_trim(toks[k]) else NA_character_
  sp_raw <- get_t(7)
  acc <- str_match(sp_raw, "\\(([^)]+)$")[, 2]
  if (is.na(acc)) acc <- "GTDB_r220"
  sp_clean <- gsub("_", " ", sub("\\(.*$", "", sp_raw))
  # Limpiar sufijos alfabéticos GTDB en género/filo solo para display limpio (ej. Bacillota_A -> Bacillota)
  gen_raw  <- get_t(6)
  list(accession = acc, domain = get_t(1), phylum = get_t(2), class = get_t(3),
       order = get_t(4), family = get_t(5), genus = gen_raw, species = str_trim(sp_clean), strain = "GTDB rep.")
}

parse_hdr_silva138 <- function(hdr) {
  # Formato SILVA NR99 v138.2 toSpecies: "Domain;Phylum;Class;Order;Family;Genus;Species;"
  toks <- strsplit(hdr, ";")[[1]]
  toks <- toks[nzchar(toks)]
  get_t <- function(k) if (length(toks) >= k) str_trim(toks[k]) else NA_character_
  gen <- get_t(6); ep <- get_t(7)
  sp  <- if (!is.na(gen) && !is.na(ep) && !grepl("^unclassified|^uncultured|^metagenome", ep, ignore.case = TRUE)) {
    if (grepl("\\s", ep)) ep else paste(gen, ep)
  } else if (!is.na(gen)) {
    paste(gen, "sp.")
  } else {
    paste(coalesce(get_t(5), get_t(4), "Bacteria"), "sp.")
  }
  list(accession = "SILVA_NR99_v138.2", domain = get_t(1), phylum = get_t(2), class = get_t(3),
       order = get_t(4), family = get_t(5), genus = gen, species = sp, strain = "SILVA NR99")
}

# --- 4.3 Ejecutar (o cargar de caché) búsquedas en las 4 bases de datos -------
multi_db_cache  <- file.path(DIRS$tables, "cache_resultados_4_bases_datos.csv")
ncbi_tax_cache  <- file.path(DIRS$tables, "cache_ncbi_taxonomy_refseq.csv")

if (file.exists(multi_db_cache) && !CONFIG$FORCE_RECOMPUTE) {
  cat("  -> Cargando resultados multi-base de caché del proyecto:", basename(multi_db_cache), "\n")
  all_db_hits <- read_csv(multi_db_cache, show_col_types = FALSE)
} else {
  hit_tables <- list()

  # Base 1: NCBI RefSeq Targeted Loci (Bacteria + Archaea)
  hit_tables[["refseq"]] <- search_db_chunked_sw(
    cons_set, refseq_db, "NCBI RefSeq 16S", parse_hdr_refseq,
    top_kmer = CONFIG$KMER_TOP_REFSEQ, top_report = CONFIG$HITLIST_REPORT
  )

  # Base 2: RDP Release 19
  if (db_ok$rdp19) {
    rdp_db <- Biostrings::readDNAStringSet(CONFIG$DB_FILES$rdp19)
    hit_tables[["rdp"]] <- search_db_chunked_sw(
      cons_set, rdp_db, "RDP v19", parse_hdr_rdp19,
      top_kmer = CONFIG$KMER_TOP_OTHER_DB, top_report = 5L
    )
    rm(rdp_db); invisible(gc())
  }

  # Base 3: GTDB Release 220
  if (db_ok$gtdb220) {
    gtdb_db <- Biostrings::readDNAStringSet(CONFIG$DB_FILES$gtdb220)
    hit_tables[["gtdb"]] <- search_db_chunked_sw(
      cons_set, gtdb_db, "GTDB r220", parse_hdr_gtdb220,
      top_kmer = CONFIG$KMER_TOP_OTHER_DB, top_report = 5L
    )
    rm(gtdb_db); invisible(gc())
  }

  # Base 4: SILVA SSU v138.2
  if (db_ok$silva138) {
    silva_db <- Biostrings::readDNAStringSet(CONFIG$DB_FILES$silva138)
    hit_tables[["silva"]] <- search_db_chunked_sw(
      cons_set, silva_db, "SILVA v138.2", parse_hdr_silva138,
      top_kmer = CONFIG$KMER_TOP_OTHER_DB, top_report = 5L
    )
    rm(silva_db); invisible(gc())
  }

  all_db_hits <- bind_rows(hit_tables)
  write_csv(all_db_hits, multi_db_cache)
  cat("  -> Resultados de las 4 bases guardados en:", basename(multi_db_cache), "\n")
}

# Enriquecer hits de NCBI RefSeq con linaje completo oficial vía NCBI Taxonomy (rentrez)
refseq_hits <- all_db_hits %>% filter(Database == "NCBI RefSeq 16S")
top_ref_accs <- refseq_hits %>% filter(Rank <= 3) %>% pull(Accession) %>% unique()

fetch_ncbi_lineage_safe <- function(accs) {
  rows <- lapply(unique(accs), function(acc) {
    Sys.sleep(0.4)
    tryCatch({
      es <- rentrez::entrez_summary(db = "nuccore", id = acc)
      tx <- as.character(es$taxid)
      Sys.sleep(0.4)
      xml_txt <- rentrez::entrez_fetch(db = "taxonomy", id = tx, rettype = "xml", parsed = FALSE)
      doc <- xml2::read_xml(xml_txt)
      taxa <- xml_find_all(doc, ".//LineageEx/Taxon")
      lm <- setNames(xml_text(xml_find_all(taxa, "ScientificName")), xml_text(xml_find_all(taxa, "Rank")))
      tibble(
        Accession = acc, TaxID = tx,
        NCBI_Domain = ifelse("domain" %in% names(lm), lm["domain"], ifelse("superkingdom" %in% names(lm), lm["superkingdom"], "Bacteria")),
        NCBI_Phylum = ifelse("phylum" %in% names(lm), lm["phylum"], NA_character_),
        NCBI_Class  = ifelse("class"  %in% names(lm), lm["class"],  NA_character_),
        NCBI_Order  = ifelse("order"  %in% names(lm), lm["order"],  NA_character_),
        NCBI_Family = ifelse("family" %in% names(lm), lm["family"], NA_character_),
        NCBI_Genus  = ifelse("genus"  %in% names(lm), lm["genus"],  NA_character_)
      )
    }, error = function(e) {
      tibble(Accession = acc, TaxID = NA_character_, NCBI_Domain = NA_character_, NCBI_Phylum = NA_character_,
             NCBI_Class = NA_character_, NCBI_Order = NA_character_, NCBI_Family = NA_character_, NCBI_Genus = NA_character_)
    })
  })
  bind_rows(rows)
}

if (file.exists(ncbi_tax_cache) && !CONFIG$FORCE_RECOMPUTE) {
  ncbi_lin_df <- read_csv(ncbi_tax_cache, show_col_types = FALSE, col_types = cols(.default = col_character()))
  miss_a <- setdiff(top_ref_accs, ncbi_lin_df$Accession)
  if (length(miss_a) > 0) {
    ncbi_lin_df <- bind_rows(ncbi_lin_df, fetch_ncbi_lineage_safe(miss_a))
    write_csv(ncbi_lin_df, ncbi_tax_cache)
  }
} else {
  cat("  -> Consultando linaje taxonómico oficial en NCBI Taxonomy (rentrez)...\n")
  ncbi_lin_df <- fetch_ncbi_lineage_safe(top_ref_accs)
  write_csv(ncbi_lin_df, ncbi_tax_cache)
}

refseq_enriched <- refseq_hits %>%
  left_join(ncbi_lin_df, by = "Accession") %>%
  mutate(
    Domain = coalesce(NCBI_Domain, Domain),
    Phylum = coalesce(NCBI_Phylum, Phylum),
    Class  = coalesce(NCBI_Class,  Class),
    Order  = coalesce(NCBI_Order,  Order),
    Family = coalesce(NCBI_Family, Family),
    Genus  = coalesce(NCBI_Genus,  Genus)
  )

# --- 4.4 Consenso entre bases de datos y normalización de sinónimos -----------
# Diccionario de equivalencias taxonómicas modernas vs históricas (ej. Zheng et al., 2020)
normalize_genus <- function(g) {
  g <- str_trim(sub("_[A-Za-z0-9]+$", "", ifelse(is.na(g), "", g))) # Limpia sufijos GTDB (ej. Bacillus_A, Pseudomonas_AA)
  g
}
is_taxonomic_synonym_genus <- function(g1, g2) {
  g1 <- tolower(normalize_genus(g1)); g2 <- tolower(normalize_genus(g2))
  if (g1 == g2) return(TRUE)
  # Familia Lactobacillaceae (reclasificación Zheng et al., 2020)
  lacto_new <- c("lactiplantibacillus", "lacticaseibacillus", "levilactobacillus", "limosilactobacillus",
                 "ligilactobacillus", "latilactobacillus", "lentilactobacillus", "loigolactobacillus",
                 "companilactobacillus", "furfurilactobacillus", "fructilactobacillus", "paucilactobacillus",
                 "schleiferilactobacillus", "secundilactobacillus", "apilactobacillus", "bombilactobacillus")
  if ((g1 == "lactobacillus" && g2 %in% lacto_new) || (g2 == "lactobacillus" && g1 %in% lacto_new)) return(TRUE)
  # Género Bacillus s.l. (reclasificación Gupta et al., 2020)
  bac_new <- c("priestia", "peribacillus", "cytobacillus", "mesobacillus", "metabacillus", "neobacillus", "niallia", "weizmannia", "heylandleria")
  if ((g1 == "bacillus" && g2 %in% bac_new) || (g2 == "bacillus" && g1 %in% bac_new)) return(TRUE)
  # Género Pseudomonas / Stutzerimonas / Halopseudomonas
  if ((g1 == "pseudomonas" && g2 %in% c("stutzerimonas", "halopseudomonas", "ectopseudomonas")) ||
      (g2 == "pseudomonas" && g1 %in% c("stutzerimonas", "halopseudomonas", "ectopseudomonas"))) return(TRUE)
  FALSE
}

# Mejor hit por aislado y por base de datos
top1_per_db <- all_db_hits %>%
  filter(Rank == 1) %>%
  mutate(
    Database = factor(Database, levels = c("NCBI RefSeq 16S", "SILVA v138.2", "GTDB r220", "RDP v19")),
    Genus_Clean = normalize_genus(Genus)
  )

write_csv(top1_per_db, file.path(DIRS$tables, "Tabla3_Comparacion_Detallada_4_BasesDatos.csv"))
write_csv(refseq_enriched %>% filter(Rank <= 10), file.path(DIRS$tables, "TablaS1_Top10_CepasTipo_RefSeq_por_Aislado.csv"))

# Construir Tabla Maestra de Consenso Multi-Base por aislado
active_dbs <- as.character(unique(top1_per_db$Database))
n_dbs <- length(active_dbs)

consensus_tax_df <- lapply(isolates, function(iso) {
  sub_ref <- refseq_enriched %>% filter(Isolate == iso) %>% arrange(Rank)
  sub_4db <- top1_per_db %>% filter(Isolate == iso)

  r1 <- sub_ref[1, ]
  # Si NCBI Taxonomy falló (sin internet), tomar Phylum/Class/Order/Family desde GTDB o RDP!
  gt_row <- sub_4db %>% filter(Database == "GTDB r220")
  rd_row <- sub_4db %>% filter(Database == "RDP v19")
  si_row <- sub_4db %>% filter(Database == "SILVA v138.2")

  dom <- coalesce(r1$Domain, if (nrow(gt_row) > 0) gt_row$Domain[1] else NA_character_, if (nrow(rd_row) > 0) rd_row$Domain[1] else "Bacteria")
  phy <- coalesce(r1$Phylum, if (nrow(gt_row) > 0) gt_row$Phylum[1] else NA_character_, if (nrow(rd_row) > 0) rd_row$Phylum[1] else NA_character_)
  cls <- coalesce(r1$Class,  if (nrow(gt_row) > 0) gt_row$Class[1]  else NA_character_, if (nrow(rd_row) > 0) rd_row$Class[1]  else NA_character_)
  ord <- coalesce(r1$Order,  if (nrow(gt_row) > 0) gt_row$Order[1]  else NA_character_, if (nrow(rd_row) > 0) rd_row$Order[1]  else NA_character_)
  fam <- coalesce(r1$Family, if (nrow(gt_row) > 0) gt_row$Family[1] else NA_character_, if (nrow(rd_row) > 0) rd_row$Family[1] else NA_character_)
  gen <- normalize_genus(r1$Genus)

  # Evaluar concordancia entre las 4 bases (exacta o por sinonimia taxonómica reconocida)
  exact_g_matches <- sum(tolower(sub_4db$Genus_Clean) == tolower(gen), na.rm = TRUE)
  syn_g_matches   <- sum(sapply(sub_4db$Genus_Clean, function(g) is_taxonomic_synonym_genus(g, gen)))
  # Epíteto específico (segunda palabra de la especie)
  ref_ep <- tolower(str_split(r1$Species, "\\s+")[[1]][2])
  sp_eps <- sapply(sub_4db$Species, function(s) tolower(str_split(ifelse(is.na(s), "", s), "\\s+")[[1]][2]))
  sp_matches <- sum(!is.na(sp_eps) & sp_eps == ref_ep)

  # Detectar complejos crípticos en RefSeq (especies distintas dentro de 0.50% del Top Hit)
  alts <- unique(sub_ref$Species[sub_ref$Pct_Identity >= (r1$Pct_Identity - CONFIG$CRYPTIC_DELTA_PCT) &
                                   sub_ref$Species != r1$Species])
  close_sp_str <- if (length(alts) == 0) "Ninguna (unívoca)" else paste(head(alts, 4), collapse = "; ")

  # Calidad del aislado para diagnóstico causal automático
  asm_row <- assembly_df %>% filter(Isolate == iso)
  noisy_flag <- !is.na(asm_row$Max_Mixed_Peaks_Pct) && asm_row$Max_Mixed_Peaks_Pct >= 30
  short_flag <- asm_row$Consensus_bp < CONFIG$MIN_SEQ_LEN_WARN
  mean_id_4db <- mean(sub_4db$Pct_Identity, na.rm = TRUE)
  max_id_4db  <- max(sub_4db$Pct_Identity, na.rm = TRUE)

  verdict <- case_when(
    short_flag ~ "Secuencia corta (<350 pb — verificar PCR/secuenciación)",
    r1$Pct_Identity >= 99.00 & close_sp_str == "Ninguna (unívoca)" & syn_g_matches == n_dbs ~
      "Especie confirmada (alta confianza, concordancia total)",
    r1$Pct_Identity >= CONFIG$SPECIES_THRESHOLD_PCT & close_sp_str != "Ninguna (unívoca)" ~
      "Complejo de especies crípticas (>=98.65%; requiere gen housekeeping)",
    r1$Pct_Identity >= CONFIG$SPECIES_THRESHOLD_PCT ~
      "Especie confirmada (>=98.65%, Kim et al. 2014)",
    r1$Pct_Identity >= CONFIG$GENUS_THRESHOLD_PCT & noisy_flag ~
      "Género / Complejo confirmado (identidad atenuada por ruido Sanger)",
    r1$Pct_Identity >= CONFIG$GENUS_THRESHOLD_PCT & !noisy_flag ~
      "Confirmado a género (95.0–98.64%; posible especie nueva o divergente)",
    r1$Pct_Identity >= 85.0 & noisy_flag ~
      "Género probable (<95% debido a picos secundarios/indeles Sanger — re-secuenciar)",
    TRUE ~
      "Baja identidad (<85% — verificar posible contaminación o secuencia no-16S)"
  )

  tibble(
    Isolate              = iso,
    Consensus_bp         = asm_row$Consensus_bp,
    Consensus_Mean_Q     = asm_row$Consensus_Mean_Q,
    GC_Content_Pct       = asm_row$GC_Content_Pct,
    Max_Mixed_Peaks_Pct  = asm_row$Max_Mixed_Peaks_Pct,
    Domain               = dom, Phylum = phy, Class = cls, Order = ord, Family = fam, Genus = gen,
    RefSeq_Species       = r1$Species,
    RefSeq_Strain        = r1$Strain,
    RefSeq_Accession     = r1$Accession,
    RefSeq_Identity      = r1$Pct_Identity,
    RefSeq_Coverage      = r1$Query_Cover_Pct,
    SILVA_Species        = if (nrow(si_row) > 0) si_row$Species[1] else NA_character_,
    SILVA_Identity       = if (nrow(si_row) > 0) si_row$Pct_Identity[1] else NA_real_,
    GTDB_Species         = if (nrow(gt_row) > 0) gt_row$Species[1] else NA_character_,
    GTDB_Identity        = if (nrow(gt_row) > 0) gt_row$Pct_Identity[1] else NA_real_,
    RDP_Species          = if (nrow(rd_row) > 0) rd_row$Species[1] else NA_character_,
    RDP_Identity         = if (nrow(rd_row) > 0) rd_row$Pct_Identity[1] else NA_real_,
    Mean_Identity_4DB    = round(mean_id_4db, 2),
    Max_Identity_4DB     = round(max_id_4db, 2),
    Genus_Concordance    = sprintf("%d/%d%s", syn_g_matches, n_dbs, ifelse(syn_g_matches > exact_g_matches, " (incl. sinónimo)", "")),
    Genus_Concord_N      = syn_g_matches,
    Species_Concordance  = sprintf("%d/%d", sp_matches, n_dbs),
    Close_Species        = close_sp_str,
    Verdict              = verdict
  )
}) %>% bind_rows()

write_csv(consensus_tax_df, file.path(DIRS$tables, "Tabla2_Consenso_Taxonomico_MultiBaseDatos.csv"))
write_tsv(consensus_tax_df, file.path(DIRS$tables, "Tabla2_Consenso_Taxonomico_MultiBaseDatos.tsv"))

cat("\n  -> RESUMEN DE IDENTIFICACIÓN CONSENSUADA MULTI-BASE (4 BASES DE DATOS):\n")
print(consensus_tax_df %>% dplyr::select(Isolate, RefSeq_Species, RefSeq_Identity, SILVA_Identity, GTDB_Identity, RDP_Identity, Genus_Concordance, Species_Concordance), n = 50)

# --- Tablas HTML (gt con paleta EVA-01) ---------------------------------------
gt_t1 <- assembly_df %>%
  dplyr::select(Aislado = Isolate, Modo = Input_Mode, Orientación = Orientation,
                `Consenso (pb)` = Consensus_bp, `Solap. 2x (%)` = Overlap_Pct,
                `Indeles corr.` = Indels_Resolved, `Ambig. IUPAC` = IUPAC_Ambiguities,
                `Phred cons.` = Consensus_Mean_Q, `Picos sec. (%)` = Max_Mixed_Peaks_Pct,
                `GC (%)` = GC_Content_Pct) %>%
  gt() %>%
  tab_header(
    title    = md(paste0("**Tabla 1. Control de calidad y curación de secuencias 16S rRNA — ", PROJ_TITLE, "**")),
    subtitle = "Recorte adaptativo, ensamblaje bidireccional ponderado por Phred y verificación de orientación 5'->3'"
  ) %>%
  fmt_number(columns = c(`Solap. 2x (%)`, `Phred cons.`, `Picos sec. (%)`, `GC (%)`), decimals = 1) %>%
  sub_missing(missing_text = "—") %>%
  tab_options(
    table.background.color = "#FFFFFF",
    heading.background.color = PAL_EVA01$violeta,
    column_labels.background.color = "#F3EFFA",
    column_labels.font.weight = "bold",
    table.border.top.color = PAL_EVA01$violeta,
    table.border.bottom.color = PAL_EVA01$violeta
  ) %>%
  tab_style(style = cell_text(color = "#FFFFFF"), locations = list(cells_title(groups = "title"), cells_title(groups = "subtitle")))
gtsave(gt_t1, file.path(DIRS$tables, "Tabla1_QC_y_Ensamblaje_Consenso.html"))

gt_t2 <- consensus_tax_df %>%
  dplyr::select(
    Aislado = Isolate,
    Familia = Family,
    `NCBI RefSeq (cepa tipo)` = RefSeq_Species,
    `RefSeq (%)` = RefSeq_Identity,
    `SILVA v138.2` = SILVA_Species,
    `SILVA (%)` = SILVA_Identity,
    `GTDB r220` = GTDB_Species,
    `GTDB (%)` = GTDB_Identity,
    `RDP v19` = RDP_Species,
    `RDP (%)` = RDP_Identity,
    `Concord. género` = Genus_Concordance,
    `Asignación` = Verdict
  ) %>%
  gt() %>%
  tab_header(
    title    = md(paste0("**Tabla 2. Consenso taxonómico multi-base de datos (cuatro bases curadas 16S rRNA) — ", PROJ_TITLE, "**")),
    subtitle = "Comparación independiente: NCBI RefSeq (cepas tipo), SILVA v138.2, GTDB r220 y RDP v19"
  ) %>%
  fmt_number(columns = c(`RefSeq (%)`, `SILVA (%)`, `GTDB (%)`, `RDP (%)`), decimals = 2) %>%
  sub_missing(missing_text = "—") %>%
  tab_style(style = cell_text(style = "italic", weight = "bold"),
            locations = cells_body(columns = `NCBI RefSeq (cepa tipo)`)) %>%
  tab_style(style = cell_text(style = "italic"),
            locations = cells_body(columns = c(`SILVA v138.2`, `GTDB r220`, `RDP v19`))) %>%
  tab_source_note("Umbrales IJSEM: especie >=98.65% (Kim et al., 2014); género >=95.0% (Yarza et al., 2014). Sinónimos históricos reconciliados automáticamente.") %>%
  tab_options(
    table.background.color = "#FFFFFF",
    heading.background.color = PAL_EVA01$violeta,
    column_labels.background.color = "#F3EFFA",
    column_labels.font.weight = "bold",
    table.border.top.color = PAL_EVA01$violeta,
    table.border.bottom.color = PAL_EVA01$violeta
  ) %>%
  tab_style(style = cell_text(color = "#FFFFFF"), locations = list(cells_title(groups = "title"), cells_title(groups = "subtitle")))
gtsave(gt_t2, file.path(DIRS$tables, "Tabla2_Consenso_Taxonomico_MultiBaseDatos.html"))

# --- FIGURA 4: Matriz comparativa multi-base de datos (gradiente EVA-01) ------
cat("\n  -> Generando Figura 4 (matriz comparativa en cuatro bases) y Figura 5...\n")

db_tile_df <- top1_per_db %>%
  left_join(consensus_tax_df %>% dplyr::select(Isolate, Genus_Concordance, RefSeq_Genus = Genus), by = "Isolate") %>%
  mutate(
    Sp_Short = ifelse(nchar(Species) > 26, sub("^([A-Z])[a-z]+\\s+", "\\1. ", Species), Species),
    Cell_Txt = sprintf("%s\n(%.2f%%)", Sp_Short, Pct_Identity),
    Isolate_Lab = paste0("Aislado ", Isolate, "\n[género: ", Genus_Concordance, "]")
  )

fig4_h <- max(4.8, 2.2 + n_iso * 0.78)
fig4 <- ggplot(db_tile_df, aes(x = Database, y = factor(Isolate_Lab, levels = rev(unique(Isolate_Lab))), fill = Pct_Identity)) +
  geom_tile(color = PAL_EVA01$tinta, linewidth = 0.55) +
  geom_text(aes(label = Cell_Txt, color = ifelse(Pct_Identity >= 93.0, "white", PAL_EVA01$tinta)),
            size = 3.0, fontface = "bold", lineheight = 1.05, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradientn(colors = PAL_EVA01$seq_grad,
                       limits = c(min(85, min(db_tile_df$Pct_Identity, na.rm = TRUE)), 100),
                       name = "Identidad 16S (%)") +
  labs(
    title    = paste0("Validación taxonómica cruzada en cuatro bases de datos independientes — ", PROJ_TITLE),
    subtitle = "Mejor alineamiento exacto (Smith-Waterman) en NCBI RefSeq, SILVA v138.2, GTDB r220 y RDP v19",
    caption  = paste0("Nota: las diferencias de nombre genérico entre bases pueden reflejar reclasificaciones taxonómicas recientes (sinonimias).\n",
                      "Generado con ", CONFIG$SOFTWARE_NAME, " v", CONFIG$SOFTWARE_VERSION, " (", CONFIG$AUTHOR_NAME, ", @ozono7)."),
    x = "Base de datos curada de referencia 16S rRNA", y = NULL
  ) +
  theme_pub(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", size = 10),
        axis.text.y = element_text(face = "bold", size = 9))
save_pub_figure(fig4, "Fig4_Consenso_MultiBaseDatos_4DB", width = 12, height = fig4_h)

# --- FIGURA 5: Resolución taxonómica top 3 cepas tipo y perfil %GC (EVA-01) ---
top3_ref <- refseq_enriched %>%
  group_by(Isolate) %>%
  arrange(Rank, .by_group = TRUE) %>%
  distinct(Species, .keep_all = TRUE) %>%
  slice_head(n = 3) %>%
  mutate(
    Hit_Rank_Label = factor(paste0("#", row_number(), " cepa tipo"), levels = c("#1 cepa tipo", "#2 cepa tipo", "#3 cepa tipo")),
    Candidate_Lab  = paste0(Species, " (", Strain, ")")
  ) %>%
  ungroup()

x_min_p5 <- min(82, min(top3_ref$Pct_Identity, na.rm = TRUE) - 3.5)
ncol_5   <- ifelse(n_iso == 1, 1L, 2L)
p5a <- ggplot(top3_ref, aes(x = Pct_Identity, y = reorder(Candidate_Lab, Pct_Identity),
                            color = Hit_Rank_Label, size = Query_Cover_Pct)) +
  geom_vline(xintercept = CONFIG$GENUS_THRESHOLD_PCT,   linetype = "twodash", color = PAL_EVA01$ambar,    linewidth = 0.55) +
  geom_vline(xintercept = CONFIG$SPECIES_THRESHOLD_PCT, linetype = "dashed",  color = PAL_EVA01$magenta,  linewidth = 0.7) +
  geom_vline(xintercept = 99.0,                         linetype = "dotted",  color = PAL_EVA01$verde_ok, linewidth = 0.6) +
  geom_segment(aes(x = x_min_p5, xend = Pct_Identity, yend = reorder(Candidate_Lab, Pct_Identity)),
               linewidth = 0.65, alpha = 0.75, show.legend = FALSE) +
  geom_point(alpha = 0.96) +
  geom_label(aes(x = Pct_Identity - 0.55, label = sprintf("%.2f%%", Pct_Identity)),
             hjust = 1, size = 2.6, fontface = "bold", fill = "white", linewidth = 0,
             label.padding = unit(0.12, "lines"), show.legend = FALSE) +
  facet_wrap(~ paste0("Aislado ", Isolate), scales = "free_y", ncol = ncol_5) +
  scale_color_manual(values = c("#1 cepa tipo" = PAL_EVA01$violeta, "#2 cepa tipo" = PAL_EVA01$purpura, "#3 cepa tipo" = PAL_EVA01$lavanda), name = "Orden") +
  scale_size_continuous(range = c(2.8, 5.2), name = "Cobertura (%)") +
  coord_cartesian(xlim = c(x_min_p5, 100.3)) +
  labs(title = "A. Tres cepas tipo más cercanas por aislado (NCBI RefSeq 16S)",
       subtitle = "Líneas verticales: 95.0% género (ámbar), 98.65% especie (magenta, Kim et al., 2014) y 99.0% alta confianza (verde)",
       x = "Identidad 16S rRNA (%)", y = NULL) +
  theme_pub(base_size = 9.5) +
  theme(axis.text.y = element_text(face = "italic", size = 8.4), legend.position = "top")

eva_cat_pal <- c(PAL_EVA01$magenta, PAL_EVA01$violeta, PAL_EVA01$purpura, PAL_EVA01$verde_ok, PAL_EVA01$ambar, PAL_EVA01$naranja, PAL_EVA01$rojo, PAL_EVA01$lavanda)
p5b <- ggplot(consensus_tax_df, aes(x = Consensus_bp, y = GC_Content_Pct,
                                    fill = RefSeq_Species, size = RefSeq_Identity)) +
  geom_point(shape = 21, color = PAL_EVA01$tinta, stroke = 0.7, alpha = 0.95) +
  geom_text_repel(aes(label = paste0(Isolate, "\n(", round(RefSeq_Identity, 2), "%)")),
                  size = 3.0, fontface = "bold", color = PAL_EVA01$tinta, box.padding = 0.5, show.legend = FALSE) +
  scale_fill_manual(values = rep(eva_cat_pal, length.out = max(1L, length(unique(consensus_tax_df$RefSeq_Species)))),
                    name = "Cepa tipo principal") +
  scale_size_continuous(range = c(3.8, 6.8), name = "Identidad (%)") +
  labs(title = "B. Perfil fisicoquímico de secuencias curadas (%GC vs. longitud)",
       subtitle = "Consistencia de contenido GC y tamaño de amplicón 16S rRNA",
       x = "Longitud curada (pb)", y = "Contenido GC (%)") +
  theme_pub(base_size = 9.5) +
  theme(legend.text = element_text(face = "italic", size = 8.5))

fig5_h <- max(8.0, 4.2 + ceiling(n_iso / ncol_5) * 2.0)
fig5 <- p5a / p5b + plot_layout(heights = c(max(1.2, ceiling(n_iso / ncol_5) * 0.5), 0.9)) +
  plot_annotation(
    title   = paste0("Resolución de especie y complejos crípticos — ", PROJ_TITLE),
    caption = "Evaluación simultánea de las tres mejores cepas tipo para distinguir identificaciones unívocas de complejos crípticos.",
    theme   = theme(plot.title = element_text(face = "bold", size = 13, color = PAL_EVA01$tinta, hjust = 0.5),
                    plot.caption = element_text(size = 8.2, color = "#666666", hjust = 0))
  )
save_pub_figure(fig5, "Fig5_Resolucion_Taxonomica_Complejos", width = 12, height = fig5_h)

# ==============================================================================
# MÓDULO 5: FILOGENIA ML DINÁMICA, DISTANCIAS K80, ENTROPÍA 16S Y PCoA/MDS
# ==============================================================================
# ¿QUÉ HACE ESTE BLOQUE?
#   1. Selecciona de forma 100% DINÁMICA (sin nombres fijos):
#        - Las cepas tipo más cercanas a los aislados del proyecto (Ingroup).
#        - 5 a 6 géneros hermanos evolutivamente cercanos (vecindario de 5-mers
#          con similitud moderada en RefSeq, excluyendo géneros del ingroup).
#        - Un grupo externo (Outgroup) biológicamente apropiado al filo/dominio
#          real de las muestras (ej. si el usuario analiza Bacillus, el outgroup
#          cambia automáticamente a Escherichia coli; si analiza E. coli, cambia
#          a Bacillus subtilis; si analiza filos mixtos, usa Thermotoga maritima).
#   2. Alinea con DECIPHER, selecciona modelo evolutivo por BIC, optimiza el
#      árbol ML con bootstrap y genera Figuras 6, 7 y 8 (Entropía + PCoA/MDS).
#
# [PASO 5.1 -> 5.6] Selección dinámica -> MSA -> K80 -> BIC -> ML + Bootstrap -> PCoA
#   -> Qué hace: Construye un alineamiento homólogo limpio, prueba 16 modelos
#      evolutivos (JC/K80/HKY/GTR ± G ± I), elige el óptimo por BIC, optimiza
#      el árbol de Máxima Verosimilitud y evalúa soporte nodal por bootstrap.
#   -> Por qué importa: El % de identidad por sí solo no demuestra relaciones
#      evolutivas; la filogenia ML + ordenación PCoA confirman la monofilia.
#   -> Salidas generadas: MSA FASTA, Árbol Newick/RDS, Tabla S2, Matrices, Fig6–Fig8.

cat("\n[MÓDULO 5] Construyendo conjunto filogenético dinámico, MSA, árbol ML y PCoA/MDS...\n")

refseq_headers <- names(refseq_db)
refseq_accs    <- str_extract(refseq_headers, "^[^\\s]+")

# 5.1 Cepas tipo del Ingroup (deduplicadas por especie, balanceadas entre aislados)
max_ingroup_refs <- max(8L, min(14L, 18L - min(n_iso, 8L)))
ingroup_df <- refseq_enriched %>%
  group_by(Isolate) %>%
  slice_head(n = max(4L, ceiling(15 / n_iso))) %>%
  ungroup() %>%
  group_by(Species) %>%
  slice_max(order_by = Bit_Score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(Pct_Identity), desc(Bit_Score)) %>%
  slice_head(n = max_ingroup_refs)

ingroup_genera <- unique(normalize_genus(ingroup_df$Genus))

# 5.2 Selección DINÁMICA de 5 géneros hermanos directamente desde RefSeq 16S
#     Calculamos similitud de 5-mers del centroide del proyecto contra RefSeq y
#     elegimos representantes de géneros DISTINTOS con similitud intermedia (vecinos evolutivos)
proj_k5 <- colMeans(Biostrings::oligonucleotideFrequency(cons_set, width = 5, as.prob = TRUE))
proj_k5 <- proj_k5 / max(1e-9, sqrt(sum(proj_k5^2)))
ref_k5_all <- Biostrings::oligonucleotideFrequency(refseq_db, width = 5, as.prob = TRUE)
ref_norms  <- sqrt(rowSums(ref_k5_all^2)); ref_norms[ref_norms == 0] <- 1
sim_to_proj <- as.numeric((ref_k5_all / ref_norms) %*% proj_k5)
rm(ref_k5_all); invisible(gc())

ref_genera_all <- str_extract(sub("^[^\\s]+\\s+", "", refseq_headers), "^[A-Z][a-z]+")
# Candidatos hermanos: géneros diferentes al ingroup, ordenados por similitud decreciente
cand_ord <- order(sim_to_proj, decreasing = TRUE)
sister_accs <- character(0)
seen_sister_g <- ingroup_genera
for (idx in cand_ord) {
  g <- ref_genera_all[idx]
  if (!is.na(g) && !(g %in% seen_sister_g) && sim_to_proj[idx] < 0.96 && sim_to_proj[idx] > 0.72) {
    sister_accs   <- c(sister_accs, refseq_accs[idx])
    seen_sister_g <- c(seen_sister_g, g)
    if (length(sister_accs) >= 5L) break
  }
}

# 5.3 Selección DINÁMICA del Grupo Externo (Outgroup) según filo/dominio real
dom_phyla  <- unique(na.omit(consensus_tax_df$Phylum))
dom_orders <- unique(na.omit(consensus_tax_df$Order))
dom_domain <- unique(na.omit(consensus_tax_df$Domain))

pick_outgroup_regex <- function(doms, phyla, orders, genera) {
  if (any(grepl("Archaea", doms, ignore.case = TRUE)) && !any(grepl("Bacteria", doms, ignore.case = TRUE))) {
    return("Escherichia coli")
  }
  if (length(phyla) > 1) return("Thermotoga maritima")
  ph <- ifelse(length(phyla) == 1, phyla[1], "")
  if (grepl("Bacillota|Firmicutes", ph, ignore.case = TRUE)) {
    if (any(grepl("Bacillus|Bacillales", c(orders, genera), ignore.case = TRUE))) {
      return("Escherichia coli")
    } else {
      return("Bacillus subtilis")
    }
  }
  if (grepl("Pseudomonadota|Proteobacteria", ph, ignore.case = TRUE)) return("Bacillus subtilis")
  return("Bacillus subtilis")
}

outgroup_rx <- pick_outgroup_regex(dom_domain, dom_phyla, dom_orders, ingroup_genera)
out_idx <- grep(outgroup_rx, refseq_headers, ignore.case = TRUE)[1]
if (is.na(out_idx)) out_idx <- grep("Thermotoga|Aquifex|Bacillus subtilis|Escherichia coli", refseq_headers)[1]
outgroup_acc <- refseq_accs[out_idx]

ref_accs_final <- unique(c(ingroup_df$Accession, sister_accs, outgroup_acc))
ref_match_idx  <- na.omit(match(ref_accs_final, refseq_accs))
ref_seqs_sel   <- refseq_db[ref_match_idx]

format_ref_label <- function(hdr) {
  p <- parse_hdr_refseq(hdr)
  paste0(p$species, " ", p$strain, "T (", p$accession, ")")
}
names(ref_seqs_sel) <- make.unique(sapply(names(ref_seqs_sel), format_ref_label))
outgroup_clean_label <- names(ref_seqs_sel)[grep(outgroup_acc, names(ref_seqs_sel), fixed = TRUE)[1]]
writeXStringSet(ref_seqs_sel, file.path(DIRS$seqs, "Referencias_CepasTipo_y_Outgroup.fasta"))

cat("  -> Conjunto filogenético dinámico:", n_iso, "aislado(s) +",
    length(ref_seqs_sel) - 1L, "cepas tipo (ingroup + géneros hermanos) + 1 outgroup [", outgroup_clean_label, "].\n")

# 5.4 Alineamiento múltiple curado (DECIPHER)
query_labeled <- cons_set
names(query_labeled) <- paste0("Aislado ", isolates, " [Este estudio]")
combined_seqs <- c(query_labeled, ref_seqs_sel)

msa_full <- DECIPHER::AlignSeqs(combined_seqs, verbose = FALSE)
msa_mat  <- as.matrix(msa_full)
q_rows   <- seq_len(n_iso)
non_gap_q <- colSums(msa_mat[q_rows, , drop = FALSE] != "-")
core_cols <- which(non_gap_q >= max(1L, ceiling(n_iso * 0.75)))
msa_trim  <- subseq(msa_full, start = min(core_cols), end = max(core_cols))
tm_mat    <- as.matrix(msa_trim)
keep_cols <- colMeans(tm_mat == "-") <= 0.50
msa_clean <- DNAStringSet(apply(tm_mat[, keep_cols, drop = FALSE], 1, paste, collapse = ""))
writeXStringSet(msa_clean, file.path(DIRS$seqs, "MSA_16S_curado.fasta"))
cat("  -> Alineamiento curado:", length(msa_clean), "secuencias x", width(msa_clean)[1], "posiciones homólogas.\n")

# 5.5 Matrices de Identidad (%) y Distancia Genética Kimura-2-Parámetros (K80)
dna_bin  <- ape::as.DNAbin(msa_clean)
dist_k80 <- ape::dist.dna(dna_bin, model = "K80", pairwise.deletion = TRUE, as.matrix = TRUE)
dist_raw <- ape::dist.dna(dna_bin, model = "raw", pairwise.deletion = TRUE, as.matrix = TRUE)
dist_k80[!is.finite(dist_k80)] <- max(dist_k80[is.finite(dist_k80)], 0.5, na.rm = TRUE)
dist_k80[abs(dist_k80) < 1e-6] <- 0
ident_mat <- (1 - dist_raw) * 100

write.csv(round(ident_mat, 3), file.path(DIRS$tables, "Matriz_Identidad_16S_Porcentaje.csv"))
write.csv(round(dist_k80, 5),  file.path(DIRS$tables, "Matriz_Distancia_Genetica_K80.csv"))

# 5.6 Selección automática de modelo evolutivo (BIC) y Filogenia ML + Bootstrap
tree_rds_file  <- file.path(DIRS$seqs, "Arbol_ML_16S_Bootstrap.rds")
tree_nwk_file  <- file.path(DIRS$seqs, "Arbol_ML_16S_Bootstrap.nwk")
model_bic_file <- file.path(DIRS$tables, "TablaS2_Seleccion_Modelo_Evolutivo_BIC.csv")

if (file.exists(tree_rds_file) && file.exists(model_bic_file) && !CONFIG$FORCE_RECOMPUTE) {
  cat("  -> Cargando árbol ML enraizado desde caché RDS:", basename(tree_rds_file), "\n")
  mt_df <- read_csv(model_bic_file, show_col_types = FALSE)
  best_model_name <- as.character(mt_df$Model[1])
  ml_tree_rooted  <- readRDS(tree_rds_file)
} else {
  cat("  -> Evaluando modelos evolutivos (JC, K80, HKY, GTR ± G ± I) con phangorn::modelTest...\n")
  phydat <- phangorn::as.phyDat(dna_bin)
  nj_tr  <- ape::bionj(as.dist(dist_k80))
  nj_tr$edge.length[nj_tr$edge.length < 0] <- 1e-6

  mt <- phangorn::modelTest(phydat, tree = nj_tr, model = c("JC", "K80", "HKY", "GTR"),
                            G = TRUE, I = TRUE, multicore = FALSE, control = pml.control(trace = 0))
  best_row <- mt[which.min(mt$BIC), ]
  best_model_name <- as.character(best_row$Model)
  write_csv(as_tibble(mt) %>% arrange(BIC), model_bic_file)
  cat(sprintf("  -> Mejor modelo por BIC: %s (BIC=%.2f, logLik=%.2f)\n",
              best_model_name, best_row$BIC, best_row$logLik))

  fit_init <- phangorn::as.pml(mt, "BIC")
  fit_ml <- phangorn::optim.pml(
    fit_init,
    model         = str_extract(best_model_name, "^[A-Z0-9]+"),
    optInv        = grepl("\\+I", best_model_name),
    optGamma      = grepl("\\+G", best_model_name),
    rearrangement = "stochastic",
    control       = pml.control(trace = 0)
  )

  # multicore = FALSE evita deadlock fork/CoreFoundation en macOS tras usar quartz()
  cat("  -> Ejecutando", CONFIG$BOOTSTRAP_REPS, "réplicas de bootstrap ML no paramétrico (Felsenstein)...\n")
  bs_trees <- phangorn::bootstrap.pml(fit_ml, bs = CONFIG$BOOTSTRAP_REPS, optNni = TRUE,
                                      multicore = FALSE, control = pml.control(trace = 0))
  ml_bs <- phangorn::plotBS(fit_ml$tree, bs_trees, type = "none", p = 0)
  bs_num <- suppressWarnings(as.numeric(ml_bs$node.label))
  if (any(!is.na(bs_num)) && max(bs_num, na.rm = TRUE) <= 1.0001) {
    ml_bs$node.label <- ifelse(is.na(bs_num), ml_bs$node.label, sprintf("%.1f", bs_num * 100))
  }
  ml_tree_rooted <- if (outgroup_clean_label %in% ml_bs$tip.label) {
    ape::root(ml_bs, outgroup = outgroup_clean_label, resolve.root = TRUE)
  } else {
    phangorn::midpoint(ml_bs)
  }
  ml_tree_rooted <- ape::ladderize(ml_tree_rooted, right = FALSE)
  saveRDS(ml_tree_rooted, tree_rds_file)
  ape::write.tree(ml_tree_rooted, file = tree_nwk_file)
  cat("  -> Árbol ML exportado en formato RDS (sin pérdida) y Newick (.nwk).\n")
}

# --- FIGURA 6: Árbol filogenético de máxima verosimilitud (paleta EVA-01) -----
tip_meta <- tibble(label = ml_tree_rooted$tip.label) %>%
  mutate(
    Is_Study  = grepl("\\[Este estudio\\]", label),
    Is_Outgrp = label == outgroup_clean_label,
    Group_Type = case_when(
      Is_Study  ~ "Aislado del proyecto (este estudio)",
      Is_Outgrp ~ "Grupo externo (outgroup)",
      TRUE      ~ "Cepa tipo de referencia (NCBI RefSeq)"
    ),
    Display_Label = {
      iso_k <- str_extract(label, "(?<=Aislado )[^\\s]+")
      m_idx <- match(iso_k, consensus_tax_df$Isolate)
      ifelse(
        Is_Study,
        sprintf("★ Aislado %s  [%s | %.2f%% | %s]",
                iso_k, consensus_tax_df$RefSeq_Species[m_idx],
                consensus_tax_df$RefSeq_Identity[m_idx], consensus_tax_df$Genus_Concordance[m_idx]),
        label
      )
    }
  )

tree_base <- ggtree(ml_tree_rooted, linewidth = 0.65, color = PAL_EVA01$tinta) %<+% tip_meta
max_x <- max(tree_base$data$x, na.rm = TRUE)
fig6_h <- max(7.2, 2.8 + length(ml_tree_rooted$tip.label) * 0.28)

fig6 <- tree_base +
  geom_tippoint(aes(color = Group_Type, shape = Group_Type, size = Group_Type), alpha = 0.96) +
  geom_tiplab(aes(label = Display_Label, color = Group_Type, fontface = ifelse(Is_Study, "bold", "italic")),
              align = FALSE, offset = max_x * 0.018, size = 3.05, show.legend = FALSE) +
  geom_nodelab(
    aes(label = {
      bs_v <- suppressWarnings(as.numeric(label))
      ifelse(!isTip & !is.na(bs_v) & bs_v >= 50, paste0(round(bs_v), "%"), "")
    }),
    hjust = 1.25, vjust = -0.45, size = 2.65, fontface = "bold", color = PAL_EVA01$violeta
  ) +
  geom_treescale(x = 0, y = -0.8, fontsize = 3.1, linesize = 0.7, offset = 0.35, color = PAL_EVA01$tinta) +
  scale_color_manual(values = c("Aislado del proyecto (este estudio)" = PAL_EVA01$magenta,
                                "Cepa tipo de referencia (NCBI RefSeq)" = PAL_EVA01$violeta,
                                "Grupo externo (outgroup)" = "#6B7280"), name = "Categoría") +
  scale_shape_manual(values = c("Aislado del proyecto (este estudio)" = 18,
                                "Cepa tipo de referencia (NCBI RefSeq)" = 16,
                                "Grupo externo (outgroup)" = 15), name = "Categoría") +
  scale_size_manual(values  = c("Aislado del proyecto (este estudio)" = 3.9,
                                "Cepa tipo de referencia (NCBI RefSeq)" = 2.2,
                                "Grupo externo (outgroup)" = 2.4), name = "Categoría") +
  xlim(0, max_x * 2.05) +
  labs(
    title    = paste0("Filogenia de máxima verosimilitud (gen 16S rRNA) — ", PROJ_TITLE),
    subtitle = sprintf("Modelo óptimo (BIC): %s | Alineamiento curado: %d pb | Bootstrap: %d réplicas (valores >=50%%) | Outgroup automático",
                       best_model_name, width(msa_clean)[1], CONFIG$BOOTSTRAP_REPS),
    caption  = paste0("Reconstrucción en R (DECIPHER + phangorn + ggtree). En corchetes: especie RefSeq, identidad (%) y concordancia multi-base.\n",
                      "Pipeline ", CONFIG$SOFTWARE_NAME, " v", CONFIG$SOFTWARE_VERSION, " — ", CONFIG$AUTHOR_NAME, " (@ozono7).")
  ) +
  theme_tree2() +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 12.5, color = PAL_EVA01$tinta, hjust = 0.5, margin = margin(b = 4)),
    plot.subtitle = element_text(size = 9.2, color = PAL_EVA01$subtxt, hjust = 0.5, margin = margin(b = 8)),
    plot.caption = element_text(size = 8.0, color = "#666666", hjust = 0, margin = margin(t = 8)),
    legend.position = "bottom", axis.line.x = element_blank(),
    axis.ticks.x = element_blank(), axis.text.x = element_blank(),
    plot.margin = margin(12, 16, 12, 12)
  )
save_pub_figure(fig6, "Fig6_Arbol_Filogenetico_ML_Bootstrap", width = 13.0, height = fig6_h)

# --- FIGURA 7: Matriz pareada de identidad (%) y distancia K80 (EVA-01) -------
non_out <- rownames(ident_mat)[rownames(ident_mat) != outgroup_clean_label]
hc_ord  <- if (length(non_out) >= 3) hclust(as.dist(dist_k80[non_out, non_out]), method = "average")$order else seq_along(non_out)
ord_labs <- non_out[hc_ord]

short_hm <- function(x) gsub(" \\(NR_[^)]+\\)", "", gsub(" \\[Este estudio\\]", " ★", x))
hm_df <- expand.grid(Row = ord_labs, Col = ord_labs, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  mutate(
    Row_i = match(Row, ord_labs), Col_i = match(Col, ord_labs),
    Identity = mapply(function(r, c) ident_mat[r, c], Row, Col),
    K80      = mapply(function(r, c) dist_k80[r, c],  Row, Col),
    Cell_Label = case_when(Row_i == Col_i ~ "100", Row_i > Col_i ~ sprintf("%.1f", Identity), TRUE ~ sprintf("%.3f", K80)),
    Row_S = factor(short_hm(Row), levels = rev(short_hm(ord_labs))),
    Col_S = factor(short_hm(Col), levels = short_hm(ord_labs))
  )

hm_txt_sz <- ifelse(length(ord_labs) <= 22, 2.55, ifelse(length(ord_labs) <= 32, 2.0, 1.55))
fig7 <- ggplot(hm_df, aes(x = Col_S, y = Row_S, fill = Identity)) +
  geom_tile(color = PAL_EVA01$tinta, linewidth = 0.35) +
  geom_text(aes(label = Cell_Label, color = ifelse(Identity >= 93.0, "white", PAL_EVA01$tinta),
                fontface = ifelse(Row_i == Col_i, "bold", "plain")),
            size = hm_txt_sz, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradientn(colors = PAL_EVA01$seq_grad,
                       limits = c(min(85, min(hm_df$Identity, na.rm = TRUE)), 100),
                       name = "Identidad 16S (%)") +
  labs(
    title    = paste0("Matriz pareada de identidad 16S (%) y distancia evolutiva K80 — ", PROJ_TITLE),
    subtitle = "Triángulo inferior: identidad nucleotídica (%) | Triángulo superior: distancia Kimura-2-parámetros (K80) | ★ = aislados del estudio",
    caption  = "Agrupamiento jerárquico UPGMA sobre distancias K80. Umbral de demarcación de especie: >=98.65% (Kim et al., 2014).",
    x = NULL, y = NULL
  ) +
  theme_pub(base_size = 9.2) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8.0),
        axis.text.y = element_text(size = 8.0), panel.grid = element_blank())
save_pub_figure(fig7, "Fig7_Matriz_Identidad_Distancia_K80", width = 12.2, height = 10.4)

# --- FIGURA 8: Entropía nucleotídica 16S y ordenación PCoA/MDS (EVA-01) -------
msa_clean_mat <- as.matrix(msa_clean)
shannon_per_site <- apply(msa_clean_mat, 2, function(col) {
  b <- col[col %in% c("A", "C", "G", "T")]
  if (length(b) == 0) return(0)
  p <- table(b) / length(b)
  -sum(p * log2(p))
})
n_var_sites <- sum(shannon_per_site > 0)
parsimony_info <- apply(msa_clean_mat, 2, function(col) {
  b <- col[col %in% c("A", "C", "G", "T")]
  sum(table(b) >= 2) >= 2
})
n_pi_sites <- sum(parsimony_info)

ent_df <- tibble(
  Position = seq_along(shannon_per_site),
  Entropy  = shannon_per_site,
  Site_Type = ifelse(parsimony_info, "Informativo de parsimonia",
                     ifelse(shannon_per_site > 0, "Variable (singleton)", "Conservado"))
)
write_csv(ent_df, file.path(DIRS$tables, "Perfil_Entropia_Sitios_16S.csv"))

p8a <- ggplot(ent_df, aes(x = Position, y = Entropy)) +
  geom_area(fill = PAL_EVA01$lavanda, alpha = 0.5) +
  geom_line(color = PAL_EVA01$violeta, linewidth = 0.45) +
  geom_smooth(method = "loess", span = 0.08, se = FALSE, color = PAL_EVA01$magenta, linewidth = 0.9) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title    = "A. Perfil de variabilidad nucleotídica (entropía de Shannon) en el alineamiento 16S rRNA",
    subtitle = sprintf("Total: %d sitios | Conservados: %d (%.1f%%) | Variables: %d | Informativos de parsimonia: %d",
                       nrow(ent_df), nrow(ent_df) - n_var_sites, (1 - n_var_sites / nrow(ent_df)) * 100,
                       n_var_sites, n_pi_sites),
    x = "Posición en el alineamiento curado (pb)", y = "Entropía de Shannon (bits)"
  ) +
  theme_pub(base_size = 9.8)

d_mds <- dist_k80[non_out, non_out]
mds_res <- cmdscale(as.dist(d_mds), k = 2, eig = TRUE)
eig_pos <- pmax(mds_res$eig, 0)
var_exp <- if (sum(eig_pos) > 0) eig_pos[1:2] / sum(eig_pos) * 100 else c(0, 0)

mds_df <- tibble(
  Full_Label = rownames(mds_res$points),
  PCo1       = mds_res$points[, 1],
  PCo2       = mds_res$points[, 2],
  Is_Study   = grepl("\\[Este estudio\\]", Full_Label),
  Genus_Grp  = ifelse(Is_Study, "Aislado del proyecto", str_extract(Full_Label, "^[A-Z][a-z]+")),
  Short_Lab  = ifelse(Is_Study, sub(" \\[Este estudio\\]", " ★", Full_Label),
                      sub(" \\(NR_[^)]+\\)", "", Full_Label))
)

other_genera <- setdiff(sort(unique(mds_df$Genus_Grp)), "Aislado del proyecto")
eva_mds_cols <- c("Aislado del proyecto" = PAL_EVA01$magenta,
                  setNames(rep(c(PAL_EVA01$violeta, PAL_EVA01$verde_ok, PAL_EVA01$purpura, PAL_EVA01$ambar,
                                 PAL_EVA01$naranja, PAL_EVA01$rojo, "#3B82F6", "#14B8A6"),
                               length.out = length(other_genera)), other_genera))

p8b <- ggplot(mds_df, aes(x = PCo1, y = PCo2, fill = Genus_Grp, shape = Is_Study, size = Is_Study)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "#BDBDBD", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "#BDBDBD", linewidth = 0.45) +
  geom_point(color = PAL_EVA01$tinta, stroke = 0.65, alpha = 0.94) +
  geom_text_repel(aes(label = Short_Lab, color = Genus_Grp, fontface = ifelse(Is_Study, "bold", "italic")),
                  size = 2.8, max.overlaps = 30, box.padding = 0.35, show.legend = FALSE) +
  scale_shape_manual(values = c("TRUE" = 23, "FALSE" = 21), guide = "none") +
  scale_size_manual(values  = c("TRUE" = 4.4, "FALSE" = 2.8), guide = "none") +
  scale_fill_manual(values  = eva_mds_cols, name = "Grupo / género") +
  scale_color_manual(values = eva_mds_cols, guide = "none") +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.6))) +
  labs(
    title    = "B. Ordenación multidimensional (PCoA / MDS) sobre distancias evolutivas K80",
    subtitle = "Proyección espacial 2D de la cercanía evolutiva entre los aislados del proyecto (★) y las cepas tipo",
    x = sprintf("Coordenada principal 1 (PCo1 — %.1f%% varianza)", var_exp[1]),
    y = sprintf("Coordenada principal 2 (PCo2 — %.1f%% varianza)", var_exp[2])
  ) +
  theme_pub(base_size = 9.8) +
  theme(legend.position = "right")

fig8 <- p8a / p8b + plot_layout(heights = c(0.85, 1.35)) +
  plot_annotation(
    title   = paste0("Diversidad nucleotídica del gen 16S rRNA y ordenación evolutiva — ", PROJ_TITLE),
    caption = paste0("Los picos magenta en (A) marcan regiones hipervariables con señal filogenética; en (B) la proximidad espacial refleja cercanía evolutiva.\n",
                     "Pipeline ", CONFIG$SOFTWARE_NAME, " v", CONFIG$SOFTWARE_VERSION, " — ", CONFIG$AUTHOR_NAME, " (@ozono7)."),
    theme   = theme(plot.title = element_text(face = "bold", size = 13, color = PAL_EVA01$tinta, hjust = 0.5),
                    plot.caption = element_text(size = 8.1, color = "#666666", hjust = 0))
  )
save_pub_figure(fig8, "Fig8_Variabilidad_Sitios_y_Ordenacion_MDS", width = 12.2, height = 10.2)

# ==============================================================================
# MÓDULO 6: CONCLUSIONES AUTOMÁTICAS Y REPORTE HTML
# ==============================================================================
# ¿QUÉ HACE ESTE BLOQUE?
#   Analiza los resultados reales de este proyecto (sin suponer ningún organismo
#   previo), redacta las conclusiones por aislado, emite alertas de calidad o
#   complejos crípticos y ensambla un reporte HTML autocontenido con notas de
#   interpretación para cada figura.
#
# [PASO 6.1 -> 6.2] Bitácora sessionInfo -> Conclusiones Markdown -> Reporte HTML
#   -> Qué hace: Registra versiones exactas de R/paquetes, sintetiza hallazgos
#      en texto científico listo para tesis/manuscrito y arma el reporte visual.
#   -> Salidas generadas: Reporte_Final_Identificacion_16S.html,
#      Conclusiones_Automaticas_Proyecto.md y bitacora_reproducibilidad_sessionInfo.txt.

cat("\n[MÓDULO 6] Generando conclusiones automáticas y reporte HTML...\n")

# Guardar bitácora de reproducibilidad
sink(file.path(DIRS$out, "bitacora_reproducibilidad_sessionInfo.txt"))
cat(CONFIG$SOFTWARE_NAME, "v", CONFIG$SOFTWARE_VERSION, "\n")
cat("Autor       :", CONFIG$AUTHOR_NAME, "(@ozono7 | ORCID:", CONFIG$AUTHOR_ORCID, ")\n")
cat("Proyecto    :", PROJ_NAME, "\n")
cat("Entrada     :", DIRS$input, "\n")
cat("Aislados    :", n_iso, "\n")
cat("Bases usadas:", paste(active_dbs, collapse = ", "), "\n")
cat("Modelo ML   :", best_model_name, "| Bootstrap:", CONFIG$BOOTSTRAP_REPS, "\n")
cat("Outgroup    :", outgroup_clean_label, "\n")
cat("Fecha       :", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")
print(sessionInfo())
sink()

# --- 6.1 Redacción automática de conclusiones específicas del proyecto --------
genera_counts <- consensus_tax_df %>% count(Genus, Family, Phylum, sort = TRUE)
n_genera  <- nrow(genera_counts)
n_cryptic <- sum(consensus_tax_df$Close_Species != "Ninguna (unívoca)")
n_noisy   <- sum(!is.na(consensus_tax_df$Max_Mixed_Peaks_Pct) & consensus_tax_df$Max_Mixed_Peaks_Pct >= 30)
n_full_concord <- sum(consensus_tax_df$Genus_Concord_N == n_dbs)
n_novel_cand   <- sum(consensus_tax_df$RefSeq_Identity >= 95.0 & consensus_tax_df$RefSeq_Identity < CONFIG$SPECIES_THRESHOLD_PCT &
                        (is.na(consensus_tax_df$Max_Mixed_Peaks_Pct) | consensus_tax_df$Max_Mixed_Peaks_Pct < 20))

# --- 6.1 Descripción e interpretación automática por figura -------------------
# Calcula estadísticas exactas de este proyecto para redactar automáticamente
# la lectura de resultados y la interpretación de cada una de las 8 figuras.

# Estadísticas clave para las narrativas por figura
best_tax_row  <- consensus_tax_df[which.max(consensus_tax_df$RefSeq_Identity), ]
worst_tax_row <- consensus_tax_df[which.min(consensus_tax_df$RefSeq_Identity), ]

# Distancias K80 entre aislados y cepas tipo (excluyendo outgroup y diagonal)
study_tips <- rownames(dist_k80)[grepl("\\[Este estudio\\]", rownames(dist_k80))]
ref_tips   <- setdiff(non_out, study_tips)
k80_study_ref <- dist_k80[study_tips, ref_tips, drop = FALSE]
id_study_ref  <- ident_mat[study_tips, ref_tips, drop = FALSE]
min_k80_val   <- min(k80_study_ref, na.rm = TRUE)
min_k80_pos   <- which(k80_study_ref == min_k80_val, arr.ind = TRUE)[1, ]
min_k80_iso   <- sub(" \\[Este estudio\\]", "", rownames(k80_study_ref)[min_k80_pos[1]])
min_k80_ref   <- sub(" \\(NR_[^)]+\\)", "", colnames(k80_study_ref)[min_k80_pos[2]])
max_id_msa    <- max(id_study_ref, na.rm = TRUE)

intra_iso_txt <- if (length(study_tips) >= 2) {
  d_intra <- ident_mat[study_tips, study_tips]
  vals_i  <- d_intra[lower.tri(d_intra)]
  sprintf("Entre los propios aislados del proyecto la identidad pareada varió de %.1f%% a %.1f%%.",
          min(vals_i, na.rm = TRUE), max(vals_i, na.rm = TRUE))
} else {
  "Al tratarse de un solo aislado, la matriz compara su distancia evolutiva frente a cada cepa tipo de referencia."
}

# Estadísticas bootstrap del árbol ML
bs_all_num <- suppressWarnings(as.numeric(ml_tree_rooted$node.label))
bs_valid   <- bs_all_num[!is.na(bs_all_num)]
bs_ge70    <- sum(bs_valid >= 70)
bs_max_v   <- if (length(bs_valid) > 0) max(bs_valid) else NA_real_

# Narrativa dinámica Figura 1 y Figura 2 (solo si hay archivos .ab1)
fig1_desc <- if (has_sanger) {
  best_r <- qc_read_df[which.max(qc_read_df$Raw_Mean_Q), ]
  worst_r <- qc_read_df[which.min(qc_read_df$Raw_Mean_Q), ]
  noisy_r <- qc_read_df[which.max(qc_read_df$Core_Mixed_Peaks_Pct), ]
  sprintf("Se evaluaron %d lecturas Sanger crudas (longitud: %d–%d pb). La calidad Phred media osciló entre Q%.1f (%s-%s) y Q%.1f (%s-%s), con relación señal/ruido media entre %.0f y %.0f. La proporción de picos secundarios en la región central (50–700 pb) fluctuó entre %.1f%% y %.1f%% (máximo en %s-%s).",
          nrow(qc_read_df), min(qc_read_df$Raw_Length_bp), max(qc_read_df$Raw_Length_bp),
          worst_r$Raw_Mean_Q, worst_r$Isolate, worst_r$Primer,
          best_r$Raw_Mean_Q, best_r$Isolate, best_r$Primer,
          min(qc_read_df$SN_Mean, na.rm = TRUE), max(qc_read_df$SN_Mean, na.rm = TRUE),
          min(qc_read_df$Core_Mixed_Peaks_Pct, na.rm = TRUE), max(qc_read_df$Core_Mixed_Peaks_Pct, na.rm = TRUE),
          noisy_r$Isolate, noisy_r$Primer)
} else { "" }

fig1_interp <- "En el panel A, curvas sostenidas por encima de la línea Q20 (violeta) indican excelente lectura por hebra; caídas al inicio (<30 pb) y al final (>750 pb) son normales y justifican el recorte. En el panel B, valores S/N% superiores a 100 confirman buena amplificación. En el panel C, valores >=30% de picos secundarios alertan sobre heterogeneidad entre copias del operón 16S, exceso de molde o posible mezcla clonal."

fig2_desc <- if (has_sanger) {
  sprintf("El panel A muestra la lectura más limpia (%s-%s, Q crudo medio = %.1f), el panel B ejemplifica un caso intermedio (%s-%s, %.1f%% de picos secundarios) y el panel C evidencia la degradación de picos en la cola 3' descartada (%s-%s, bases %d–%d).",
          b_meta$Isolate, b_meta$Primer, b_meta$Raw_Mean_Q,
          m_meta$Isolate, m_meta$Primer, m_meta$Core_Mixed_Peaks_Pct,
          w_meta$Isolate, w_meta$Primer, w_tail_start, w_tail_start + 50L)
} else { "" }

fig2_interp <- "Picos estrechos, simétricos y sin curvas secundarias debajo de ellos (panel A) garantizan un llamado de base confiable; picos superpuestos o aplanados con barras lavanda bajas (panel C) confirman que el filtro de recorte eliminó correctamente las regiones propensas a error."

fig3_desc <- if (length(bidir_isos) > 0) {
  b_sub <- assembly_df %>% filter(Isolate %in% bidir_isos)
  top_q <- b_sub[which.max(b_sub$Consensus_Mean_Q), ]
  sprintf("El ensamblaje bidireccional generó secuencias consenso de %d a %d pb con %0.1f%%–%0.1f%% de cobertura doble (2x), corrigiendo un total de %d indeles stutter. La calidad Phred media del consenso alcanzó Q%.1f–Q%.1f (máximo en aislado %s con Q%.1f).",
          min(b_sub$Consensus_bp), max(b_sub$Consensus_bp),
          min(b_sub$Overlap_Pct), max(b_sub$Overlap_Pct),
          sum(b_sub$Indels_Resolved, na.rm = TRUE),
          min(b_sub$Consensus_Mean_Q), max(b_sub$Consensus_Mean_Q),
          top_q$Isolate, top_q$Consensus_Mean_Q)
} else {
  sprintf("Se curaron y verificaron en orientación canónica 5'->3' %d secuencia(s) de %d a %d pb con contenido GC de %.1f%%–%.1f%%.",
          n_iso, min(assembly_df$Consensus_bp), max(assembly_df$Consensus_bp),
          min(assembly_df$GC_Content_Pct), max(assembly_df$GC_Content_Pct))
}
fig3_interp <- "El salto de las barras oscuras (consenso F+R) por encima de las barras individuales (panel B) demuestra cuantitativamente que secuenciar en ambas direcciones duplica la confianza estadística por base y rescata regiones donde una sola hebra sería insuficiente."

fig4_desc <- sprintf("Al contrastar las secuencias contra %d bases de datos curadas independientes (%s), se obtuvo concordancia total a nivel de género en %d/%d aislado(s). Las identidades promedio oscilaron entre %.2f%% (aislado %s) y %.2f%% (aislado %s).",
                     n_dbs, paste(active_dbs, collapse = ", "), n_full_concord, n_iso,
                     worst_tax_row$Mean_Identity_4DB, worst_tax_row$Isolate,
                     best_tax_row$Mean_Identity_4DB, best_tax_row$Isolate)
fig4_interp <- "Cada fila representa un aislado y cada columna una base independiente. Colores magenta intensos indican alta similitud (>=95–100%). Cuando todas las columnas coinciden en el género (etiqueta 4/4 a la izquierda), la asignación taxonómica cuenta con concordancia completa entre bases; pequeñas variaciones de epíteto entre bases suelen señalar especies hermanas muy cercanas."

fig5_desc <- sprintf("Frente a NCBI RefSeq (cepas tipo oficiales), la identidad más alta se registró en el aislado %s (%.2f%% con %s) y la menor en %s (%.2f%%). %s El contenido GC curado se mantuvo en %.1f%%–%.1f%%.",
                     best_tax_row$Isolate, best_tax_row$RefSeq_Identity, best_tax_row$RefSeq_Species,
                     worst_tax_row$Isolate, worst_tax_row$RefSeq_Identity,
                     ifelse(n_cryptic > 0,
                            sprintf("En %d/%d aislado(s) al menos dos cepas tipo distintas empataron dentro de 0.50%% (complejo críptico).", n_cryptic, n_iso),
                            "Ningún aislado presentó empates estrechos con especies hermanas (<0.50%)."),
                     min(consensus_tax_df$GC_Content_Pct), max(consensus_tax_df$GC_Content_Pct))
fig5_interp <- "En el panel A, un punto a la derecha de la línea discontinua magenta (98.65%) respalda asignación a especie (Kim et al., 2014). Si los tres puntos (#1, #2 y #3) aparecen casi alineados en el mismo porcentaje, el gen 16S no basta por sí solo para separar esas especies hermanas y debe reportarse como complejo o complementarse con un gen housekeeping. En el panel B, secuencias del mismo grupo bacteriano deben agruparse en una franja estrecha de %GC."

fig6_desc <- sprintf("El árbol de máxima verosimilitud se reconstruyó sobre %d sitios homólogos bajo el modelo óptimo %s (BIC) con %d réplicas bootstrap, enraizado automáticamente con %s. Se obtuvieron %d nodos con soporte bootstrap >=70%% (máximo %.0f%%).",
                     width(msa_clean)[1], best_model_name, CONFIG$BOOTSTRAP_REPS,
                     outgroup_clean_label, bs_ge70, bs_max_v)
fig6_interp <- "Los rombos magenta señalan tus aislados y los círculos violeta las cepas tipo oficiales. Aislados agrupados en la misma rama que una cepa tipo con soporte bootstrap >=70% confirman pertenencia al mismo clado evolutivo. Ramas terminales inusualmente largas en un aislado específico suelen reflejar ruido o indeles residuales de secuenciación más que divergencia biológica real."

fig7_desc <- sprintf("En el alineamiento curado, la menor distancia evolutiva K80 entre un aislado y una cepa tipo fue %.3f (%s frente a %s, con identidad máxima de %.1f%%). %s",
                     min_k80_val, min_k80_iso, min_k80_ref, max_id_msa, intra_iso_txt)
fig7_interp <- "Lea el triángulo inferior como porcentaje directo de identidad (valores >=98.65% sugieren la misma especie) y el triángulo superior como distancia evolutiva K80 (0.000 significa secuencias idénticas; valores mayores indican mayor divergencia). Bloques magenta oscuro a lo largo de la diagonal revelan grupos estrechamente emparentados."

fig8_desc <- sprintf("De los %d sitios alineados, %d (%.1f%%) fueron completamente conservados, %d variables y %d informativos de parsimonia. En la ordenación PCoA/MDS sobre distancias K80, los dos primeros ejes explican en conjunto %.1f%% de la varianza evolutiva total (PCo1 = %.1f%%, PCo2 = %.1f%%).",
                     nrow(ent_df), nrow(ent_df) - n_var_sites, (1 - n_var_sites / nrow(ent_df)) * 100,
                     n_var_sites, n_pi_sites, sum(var_exp), var_exp[1], var_exp[2])
fig8_interp <- "En el panel A, los valles en cero corresponden a regiones conservadas del ribosoma (donde se diseñan cebadores universales) y los picos de la curva magenta ubican las regiones hipervariables que distinguen taxones. En el panel B, los aislados (rombos magenta) que se proyectan pegados a una cepa tipo comparten su perfil evolutivo, mientras que aislados desplazados hacia los márgenes reflejan mayor divergencia o mayor ruido de secuenciación."

# --- 6.2 Redacción automática de conclusiones específicas del proyecto --------
conclusiones_md <- c(
  paste0("# Conclusiones científicas automáticas — ", PROJ_TITLE),
  paste0("*Generado automáticamente por **", CONFIG$SOFTWARE_NAME, " v", CONFIG$SOFTWARE_VERSION,
         "** (", CONFIG$AUTHOR_NAME, ", ORCID ", CONFIG$AUTHOR_ORCID, ") el ", format(Sys.time(), "%Y-%m-%d %H:%M"), ".*\n"),
  "## 1. Resumen del lote analizado",
  sprintf("- Se procesaron **%d aislado(s)** (%s), generando secuencias curadas 5'→3' de **%d a %d pb** (contenido GC: **%.1f%%–%.1f%%**).",
          n_iso,
          paste(names(table(assembly_df$Input_Mode)), table(assembly_df$Input_Mode), sep = ": ", collapse = "; "),
          min(assembly_df$Consensus_bp), max(assembly_df$Consensus_bp),
          min(assembly_df$GC_Content_Pct), max(assembly_df$GC_Content_Pct)),
  sprintf("- La identificación cruzada empleó **%d bases de datos curadas independientes** (%s), alcanzando concordancia total a nivel de género en **%d/%d aislado(s)**.",
          n_dbs, paste(active_dbs, collapse = ", "), n_full_concord, n_iso),
  "\n## 2. Composición taxonómica identificada",
  sapply(seq_len(nrow(genera_counts)), function(i) {
    g <- genera_counts[i, ]
    isos_g <- consensus_tax_df %>% filter(Genus == g$Genus) %>% pull(Isolate)
    sprintf("- **Género *%s*** (familia *%s*, filo *%s*): **%d aislado(s)** (`%s`).",
            g$Genus, ifelse(is.na(g$Family), "n/d", g$Family), ifelse(is.na(g$Phylum), "n/d", g$Phylum),
            g$n, paste(isos_g, collapse = ", "))
  }),
  "\n## 3. Asignación individual por aislado",
  sapply(seq_len(nrow(consensus_tax_df)), function(i) {
    r <- consensus_tax_df[i, ]
    sprintf("- **Aislado `%s`**: cepa tipo más cercana *%s* (%s, `%s`) con **%.2f%%** de identidad en NCBI RefSeq (SILVA: %s; GTDB: %s; RDP: %s | concordancia de género: **%s**). *Diagnóstico:* %s.",
            r$Isolate, r$RefSeq_Species, r$RefSeq_Strain, r$RefSeq_Accession, r$RefSeq_Identity,
            ifelse(is.na(r$SILVA_Identity), "n/a", sprintf("%.2f%%", r$SILVA_Identity)),
            ifelse(is.na(r$GTDB_Identity),  "n/a", sprintf("%.2f%%", r$GTDB_Identity)),
            ifelse(is.na(r$RDP_Identity),   "n/a", sprintf("%.2f%%", r$RDP_Identity)),
            r$Genus_Concordance, r$Verdict)
  }),
  "\n## 4. Hallazgos técnicos y recomendaciones experimentales",
  if (n_cryptic > 0) {
    sprintf("- **Complejos crípticos detectados (%d/%d aislado(s)):** existen especies hermanas cuyas secuencias 16S rRNA difieren en menos de %.2f%% respecto al mejor resultado (%s). Bajo criterios *IJSEM*, para confirmar la especie exacta se recomienda secuenciar un gen *housekeeping* de mayor resolución taxonómica (*rpoB*, *gyrB*, *recA* o *pheS*) o realizar comparación genómica (ANI/dDDH).",
            n_cryptic, n_iso, CONFIG$CRYPTIC_DELTA_PCT,
            paste(unique(consensus_tax_df$Close_Species[consensus_tax_df$Close_Species != "Ninguna (unívoca)"]), collapse = " | "))
  } else {
    "- **Resolución de especie sin complejos crípticos:** ningún aislado presentó empates estrechos (<0.50%) con especies hermanas distintas en RefSeq 16S."
  },
  if (n_noisy > 0) {
    noisy_ids <- consensus_tax_df %>% filter(!is.na(Max_Mixed_Peaks_Pct) & Max_Mixed_Peaks_Pct >= 30) %>% pull(Isolate)
    sprintf("- **Alerta de calidad cromatográfica (%d aislado(s): `%s`):** se detectaron >=30%% de picos secundarios en la región central. Esto suele deberse a heterogeneidad intragenómica entre copias del operón 16S, exceso de molde PCR o colonias mixtas, reduciendo la identidad global por errores de llamado o indeles. Se sugiere verificar pureza en placa y re-secuenciar los casos más ruidosos antes de depositar en GenBank.",
            n_noisy, paste(noisy_ids, collapse = ", "))
  } else {
    "- **Alta pureza electroferográfica:** todas las lecturas presentan bajos niveles de picos secundarios (<30%), respaldando pureza clonal."
  },
  if (n_novel_cand > 0) {
    nov_ids <- consensus_tax_df %>% filter(RefSeq_Identity >= 95.0 & RefSeq_Identity < CONFIG$SPECIES_THRESHOLD_PCT &
                                             (is.na(Max_Mixed_Peaks_Pct) | Max_Mixed_Peaks_Pct < 20)) %>% pull(Isolate)
    sprintf("- **Posible novedad taxonómica (`%s`):** identidad <98.65%% acompañada de cromatogramas limpios; amerita caracterización polifásica y secuenciación de genoma completo para evaluar nueva especie.",
            paste(nov_ids, collapse = ", "))
  } else NULL,
  sprintf("- **Respaldo filogenético:** el árbol de máxima verosimilitud (modelo óptimo por BIC: `%s`, %d sitios homólogos, %d réplicas bootstrap, enraizado con *%s*) y la ordenación PCoA/MDS (`Fig8`) confirman de manera independiente la posición evolutiva de todos los aislados.",
          best_model_name, width(msa_clean)[1], CONFIG$BOOTSTRAP_REPS, outgroup_clean_label),
  "\n## 5. Descripción e interpretación automática de cada figura",
  if (has_sanger) c(
    paste0("- **Figura 1 (Control de calidad Sanger):** ", fig1_desc, " *Cómo interpretar:* ", fig1_interp),
    paste0("- **Figura 2 (Electroferogramas):** ", fig2_desc, " *Cómo interpretar:* ", fig2_interp)
  ) else NULL,
  paste0("- **Figura 3 (Ensamblaje consenso):** ", fig3_desc, " *Cómo interpretar:* ", fig3_interp),
  paste0("- **Figura 4 (Validación en cuatro bases de datos):** ", fig4_desc, " *Cómo interpretar:* ", fig4_interp),
  paste0("- **Figura 5 (Resolución de especie y complejos crípticos):** ", fig5_desc, " *Cómo interpretar:* ", fig5_interp),
  paste0("- **Figura 6 (Filogenia de máxima verosimilitud):** ", fig6_desc, " *Cómo interpretar:* ", fig6_interp),
  paste0("- **Figura 7 (Matriz de identidad y distancia K80):** ", fig7_desc, " *Cómo interpretar:* ", fig7_interp),
  paste0("- **Figura 8 (Entropía 16S y ordenación PCoA/MDS):** ", fig8_desc, " *Cómo interpretar:* ", fig8_interp)
)

writeLines(conclusiones_md, file.path(DIRS$out, "Conclusiones_Automaticas_Proyecto.md"), useBytes = TRUE)

# --- 6.3 Reporte HTML autocontenido — Interfaz NERV HUD / EVA-01 (ozono7) -----
html_t1 <- as.character(as_raw_html(gt_t1))
html_t2 <- as.character(as_raw_html(gt_t2))

bullets_html <- paste(sapply(seq_len(nrow(consensus_tax_df)), function(i) {
  r <- consensus_tax_df[i, ]
  sprintf("<li><strong style='color:#90EE90;'>Aislado %s</strong> — <em>%s</em> (%s, <code>%s</code>) · RefSeq: <strong style='color:#FF1493;'>%.2f%%</strong> · SILVA: %s · GTDB: %s · RDP: %s · Concordancia de género: <strong style='color:#A78BFA;'>%s</strong><br><span style='color:#A6AEC8;font-size:13px;'>Diagnóstico: %s</span></li>",
          r$Isolate, r$RefSeq_Species, r$RefSeq_Strain, r$RefSeq_Accession, r$RefSeq_Identity,
          ifelse(is.na(r$SILVA_Identity), "—", sprintf("%.2f%%", r$SILVA_Identity)),
          ifelse(is.na(r$GTDB_Identity),  "—", sprintf("%.2f%%", r$GTDB_Identity)),
          ifelse(is.na(r$RDP_Identity),   "—", sprintf("%.2f%%", r$RDP_Identity)),
          r$Genus_Concordance, r$Verdict)
}), collapse = "\n")

alerts_html <- paste(c(
  if (n_cryptic > 0) sprintf("<p><strong>Complejos crípticos (%d/%d):</strong> se detectaron especies hermanas a menos de 0.50%% de diferencia en el gen 16S rRNA. Para confirmación definitiva a especie, utilice un gen <em>housekeeping</em> (<em>recA</em>, <em>pheS</em>, <em>rpoB</em> o <em>gyrB</em>) o genoma completo (ANI/dDDH).</p>", n_cryptic, n_iso) else "",
  if (n_noisy > 0) sprintf("<p><strong>Calidad Sanger (%d aislado(s) con &ge;30%% de picos secundarios):</strong> el ensamblaje bidireccional compensó gran parte del ruido, pero los aislados con mayor señal secundaria pueden presentar identidades ligeramente atenuadas por indeles <em>stutter</em>. Verifique pureza clonal antes de depositar en GenBank.</p>", n_noisy) else "<p><strong>Calidad Sanger:</strong> pureza cromatográfica adecuada en todas las lecturas analizadas.</p>"
), collapse = "\n")

render_fig_block <- function(img_rel, fig_num, fig_title, desc_txt, interp_txt) {
  paste0(
    '<div class="fig-box">',
    '<img src="', img_rel, '" alt="Figura ', fig_num, '">',
    '<div class="fig-cap"><strong>Figura ', fig_num, '. ', fig_title, '</strong></div>',
    '<div class="fig-interp">',
    '<div><span class="tag-res">Resultados observados:</span> ', desc_txt, '</div>',
    '<div style="margin-top:6px;"><span class="tag-gui">Cómo interpretar esta gráfica:</span> ', interp_txt, '</div>',
    '</div></div>\n'
  )
}

sanger_figs_html <- if (has_sanger) {
  paste0(
    render_fig_block("figuras/Fig1_Control_Calidad_Sanger.png", 1,
                     "Control de calidad de secuenciación Sanger (perfiles Phred, S/N% y picos secundarios).",
                     fig1_desc, fig1_interp),
    render_fig_block("figuras/Fig2_Electroferogramas_Diagnostico.png", 2,
                     "Electroferogramas capilares representativos seleccionados automáticamente.",
                     fig2_desc, fig2_interp)
  )
} else { "" }

# Nota de escalabilidad: usamos paste0() en lugar de sprintf() porque sprintf()
# tiene un límite interno de 8,192 caracteres en R y fallaría en proyectos con muchos aislados.
report_html <- paste0(
'<!DOCTYPE html>
<html lang="es">
<head>
<meta charset="UTF-8">
<title>', PROJ_TITLE, ' — Reporte de identificación 16S rRNA (', CONFIG$SOFTWARE_NAME, ')</title>
<style>
  :root {
    --bg-base: #0B0D14;
    --bg-panel: #141724;
    --bg-elev: #1B1F33;
    --border: #3B4058;
    --text-main: #F2F4F8;
    --text-muted: #A6AEC8;
    --eva-green: #90EE90;
    --eva-purple: #8E7CC3;
    --eva-lavender: #A78BFA;
    --eva-violet: #5E4396;
    --eva-magenta: #FF1493;
    --eva-orange: #FF6B00;
  }
  * { box-sizing: border-box; }
  body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; line-height: 1.65; color: var(--text-main); max-width: 1200px; margin: 0 auto; padding: 28px 22px; background: var(--bg-base); }
  .hero { background: linear-gradient(135deg, #141724 0%, #24193D 55%, #141724 100%); border: 1px solid var(--eva-purple); border-top: 4px solid var(--eva-green); border-radius: 10px; padding: 24px 30px; margin-bottom: 24px; box-shadow: 0 8px 28px rgba(0,0,0,0.45); }
  .hud-tag { font-family: "SFMono-Regular", Consolas, "Liberation Mono", Menlo, monospace; font-size: 11px; letter-spacing: 1.4px; color: var(--eva-green); text-transform: uppercase; margin-bottom: 6px; }
  .hero h1 { margin: 0 0 8px 0; font-size: 24px; color: #FFFFFF; font-weight: 700; }
  .hero .sub { color: var(--text-muted); font-size: 13.5px; }
  .hero a { color: var(--eva-lavender); text-decoration: none; border-bottom: 1px dotted var(--eva-lavender); }
  .card { background: var(--bg-panel); border-radius: 10px; padding: 26px 30px; margin-bottom: 24px; border: 1px solid var(--border); box-shadow: 0 4px 18px rgba(0,0,0,0.3); }
  h2 { color: #FFFFFF; font-size: 18px; border-left: 4px solid var(--eva-magenta); padding-left: 12px; margin-top: 0; margin-bottom: 16px; font-weight: 700; }
  .kpi-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(175px, 1fr)); gap: 12px; margin-bottom: 20px; }
  .kpi { background: var(--bg-elev); border: 1px solid var(--border); border-top: 2px solid var(--eva-purple); border-radius: 8px; padding: 12px 15px; }
  .kpi .lbl { font-family: "SFMono-Regular", Consolas, monospace; font-size: 11px; color: var(--text-muted); letter-spacing: 0.3px; }
  .kpi .val { font-size: 19px; font-weight: 700; color: var(--eva-green); margin-top: 3px; }
  ul.verdict-list { padding-left: 20px; }
  ul.verdict-list li { margin-bottom: 10px; }
  .alert { background: rgba(255, 107, 0, 0.10); border: 1px solid rgba(255, 107, 0, 0.45); border-left: 4px solid var(--eva-orange); padding: 13px 16px; border-radius: 6px; font-size: 13.8px; margin-top: 16px; color: #FFE8D6; }
  .alert strong { color: #FFB703; }
  details.course-box { background: rgba(144, 238, 144, 0.06); border: 1px solid rgba(144, 238, 144, 0.35); border-radius: 8px; padding: 12px 16px; margin-top: 16px; font-size: 13.8px; color: var(--text-main); }
  details.course-box summary { cursor: pointer; font-weight: 700; color: var(--eva-green); }
  .table-wrap { background: #FFFFFF; border-radius: 8px; padding: 10px; overflow-x: auto; border: 1px solid var(--eva-purple); }
  .fig-box { text-align: center; margin: 24px 0; background: #1B1F33; padding: 16px; border-radius: 8px; border: 1px solid var(--border); }
  .fig-box img { max-width: 100%; height: auto; border-radius: 4px; background: #FFFFFF; border: 1px solid #272B3F; }
  .fig-cap { font-size: 13.5px; color: #FFFFFF; text-align: left; margin-top: 10px; padding: 0 4px; }
  .fig-cap strong { color: var(--eva-lavender); }
  .fig-interp { text-align: left; margin-top: 10px; padding: 12px 14px; background: #121523; border: 1px solid #2E334D; border-left: 3px solid var(--eva-green); border-radius: 6px; font-size: 13.2px; color: var(--text-main); line-height: 1.55; }
  .tag-res { font-weight: 700; color: var(--eva-green); }
  .tag-gui { font-weight: 700; color: var(--eva-lavender); }
  code { background: #232842; color: var(--eva-green); padding: 2px 6px; border-radius: 4px; font-size: 12.2px; }
  footer { text-align: center; font-size: 12.5px; color: var(--text-muted); margin-top: 28px; padding-top: 16px; border-top: 1px solid var(--border); }
  footer a { color: var(--eva-lavender); text-decoration: none; }
</style>
</head>
<body>
<div class="hero">
  <div class="hud-tag">NERV // ', CONFIG$SOFTWARE_NAME, ' v', CONFIG$SOFTWARE_VERSION, ' · Identificación molecular 16S rRNA</div>
  <h1>', PROJ_TITLE, '</h1>
  <div class="sub">Autor del flujo: <strong>', CONFIG$AUTHOR_NAME, '</strong> (<a href="', CONFIG$AUTHOR_GITHUB, '">@ozono7</a> · ORCID: ', CONFIG$AUTHOR_ORCID, ') · Generado: ', format(Sys.time(), "%Y-%m-%d %H:%M"), '</div>
</div>

<div class="card">
  <h2>1. Resumen ejecutivo y conclusiones automáticas</h2>
  <div class="kpi-grid">
    <div class="kpi"><div class="lbl">Aislados analizados</div><div class="val">', n_iso, '</div></div>
    <div class="kpi"><div class="lbl">Bases de datos</div><div class="val">', n_dbs, ' curadas</div></div>
    <div class="kpi"><div class="lbl">Concordancia de género</div><div class="val">', n_full_concord, ' / ', n_iso, '</div></div>
    <div class="kpi"><div class="lbl">Modelo evolutivo (BIC)</div><div class="val">', best_model_name, '</div></div>
    <div class="kpi"><div class="lbl">Bootstrap ML</div><div class="val">', CONFIG$BOOTSTRAP_REPS, ' réplicas</div></div>
    <div class="kpi"><div class="lbl">Sitios homólogos MSA</div><div class="val">', width(msa_clean)[1], ' pb</div></div>
  </div>
  <ul class="verdict-list">', bullets_html, '</ul>
  <div class="alert">', alerts_html, '</div>
  <details class="course-box">
    <summary>Notas para la interpretación del reporte</summary>
    <p><strong>1. Comparación en cuatro bases de datos:</strong> <em>NCBI RefSeq</em> contiene exclusivamente cepas tipo oficiales; <em>SILVA</em> aporta amplia cobertura ambiental y clínica; <em>GTDB</em> calibra la taxonomía con genomas completos; y <em>RDP</em> constituye la referencia clásica histórica. La concordancia entre las cuatro aumenta la confianza en la identificación.</p>
    <p><strong>2. Umbrales de identidad 16S rRNA:</strong> una identidad &ge;98.65% sugiere pertenencia a la misma especie (Kim et al., 2014) y &ge;95.0% al mismo género (Yarza et al., 2014). En complejos crípticos varias especies comparten &gt;99% en 16S y requieren un gen <em>housekeeping</em> adicional.</p>
    <p><strong>3. Lectura del árbol filogenético (Figura 6):</strong> la longitud horizontal de las ramas representa sustituciones evolutivas por sitio (escala inferior) y los porcentajes en los nodos indican el soporte <em>bootstrap</em> (valores &ge;70% respaldan bien un clado).</p>
  </details>
</div>

<div class="card">
  <h2>2. Tabla 1 — Control de calidad y ensamblaje</h2>
  <div class="table-wrap">', html_t1, '</div>
</div>

<div class="card">
  <h2>3. Tabla 2 — Consenso taxonómico en cuatro bases de datos</h2>
  <div class="table-wrap">', html_t2, '</div>
</div>

<div class="card">
  <h2>4. Figuras e interpretación de resultados</h2>
  ', sanger_figs_html,
  render_fig_block("figuras/Fig3_Ensamblaje_Bidireccional_Consenso.png", 3,
                   "Longitud de secuencias curadas, cobertura bidireccional 2x y ganancia de calidad Phred.",
                   fig3_desc, fig3_interp),
  render_fig_block("figuras/Fig4_Consenso_MultiBaseDatos_4DB.png", 4,
                   "Matriz comparativa de asignación taxonómica en cuatro bases independientes.",
                   fig4_desc, fig4_interp),
  render_fig_block("figuras/Fig5_Resolucion_Taxonomica_Complejos.png", 5,
                   "Comparación de las tres cepas tipo RefSeq más cercanas y perfil fisicoquímico %GC vs. longitud.",
                   fig5_desc, fig5_interp),
  render_fig_block("figuras/Fig6_Arbol_Filogenetico_ML_Bootstrap.png", 6,
                   paste0("Árbol filogenético de máxima verosimilitud (modelo ", best_model_name, ", ", CONFIG$BOOTSTRAP_REPS, " réplicas bootstrap, outgroup ", outgroup_clean_label, ")."),
                   fig6_desc, fig6_interp),
  render_fig_block("figuras/Fig7_Matriz_Identidad_Distancia_K80.png", 7,
                   "Matriz pareada de identidad nucleotídica 16S (%) y distancia evolutiva Kimura-2-parámetros (K80).",
                   fig7_desc, fig7_interp),
  render_fig_block("figuras/Fig8_Variabilidad_Sitios_y_Ordenacion_MDS.png", 8,
                   "Perfil de entropía de Shannon a lo largo del gen 16S rRNA y ordenación multidimensional (PCoA/MDS).",
                   fig8_desc, fig8_interp),
'</div>

<footer>
  <strong>', CONFIG$SOFTWARE_NAME, ' v', CONFIG$SOFTWARE_VERSION, '</strong> · Desarrollado por <strong>', CONFIG$AUTHOR_NAME, '</strong> · ', CONFIG$AUTHOR_AFFIL, '<br>
  ORCID: <a href="https://orcid.org/', CONFIG$AUTHOR_ORCID, '">', CONFIG$AUTHOR_ORCID, '</a> · GitHub: <a href="', CONFIG$AUTHOR_GITHUB, '">', CONFIG$AUTHOR_GITHUB, '</a> · Contacto: <code>', CONFIG$AUTHOR_EMAIL, '</code>
</footer>
</body>
</html>')

report_path <- file.path(DIRS$out, "Reporte_Final_Identificacion_16S.html")
writeLines(report_html, report_path, useBytes = TRUE)

elapsed <- round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1)
cat("\n==========================================================================\n")
cat("  ", CONFIG$SOFTWARE_NAME, " FINALIZADO EXITOSAMENTE EN ", elapsed, " SEGUNDOS\n", sep = "")
cat("  Reporte HTML :", report_path, "\n")
cat("  Conclusiones :", file.path(DIRS$out, "Conclusiones_Automaticas_Proyecto.md"), "\n")
cat("  Figuras      :", DIRS$figures, "(PNG 300 DPI + PDF vectorial)\n")
cat("  Tablas       :", DIRS$tables, "(CSV, TSV y HTML gt)\n")
cat("  Secuencias   :", DIRS$seqs, "(FASTA curados, MSA y árbol Newick/RDS)\n")
cat("==========================================================================\n\n")
