# SangerID-16S

Flujo automatizado en R para el procesamiento de cromatogramas Sanger y secuencias del gen 16S rRNA, identificación taxonómica en cuatro bases de datos curadas y reconstrucción filogenética por máxima verosimilitud.

<p align="left">
  <a href="https://orcid.org/0009-0002-0033-2286"><img src="https://img.shields.io/badge/ORCID-0009--0002--0033--2286-90EE90?style=flat-square&logo=orcid&logoColor=1A1A1A&labelColor=0B0D14" alt="ORCID"/></a>
  <a href="https://github.com/ozono7"><img src="https://img.shields.io/badge/GitHub-@ozono7-181717?style=flat-square&logo=github&logoColor=white" alt="GitHub"/></a>
  <img src="https://img.shields.io/badge/R-%3E%3D%204.2-276DC3?style=flat-square&logo=r&logoColor=white" alt="R"/>
  <img src="https://img.shields.io/badge/Bioconductor-3.18%2B-87B13F?style=flat-square&logo=r&logoColor=white" alt="Bioconductor"/>
  <a href="LICENSE"><img src="https://img.shields.io/badge/Licencia-MIT-8E7CC3?style=flat-square" alt="Licencia MIT"/></a>
</p>

**Autor:** Dr. José Juan Torres Martínez (`@ozono7`)  
**Adscripción:** Laboratorio de Biotecnología Molecular (FCQ-UASLP) · Unidad de Genómica Aplicada (FCB-UAdeC)  
**Contacto:** `josejuan.torres@uaslp.mx` · `juan-torres@uadec.edu.mx`

---

## Descripción general

**SangerID-16S** procesa desde una sola secuencia hasta lotes completos (archivos `.ab1` bidireccionales o unidireccionales y/o archivos `.fasta`, `.fa`, `.fna`) colocados en una única carpeta. Al ejecutarse, el script detecta las entradas, evalúa la calidad cromatográfica, ensambla secuencias consenso ponderadas por calidad Phred, corrige la orientación 5'→3', compara cada aislado frente a cuatro bases de datos curadas de 16S rRNA, construye una filogenia de máxima verosimilitud con *bootstrap* y genera un reporte HTML autocontenido junto con las figuras en PNG (300 DPI) y PDF vectorial.

El código está organizado por módulos comentados paso a paso para facilitar su uso tanto en proyectos de investigación como en cursos introductorios de bioinformática.

---

## Esquema del flujo de trabajo

```mermaid
flowchart TD
    A["Carpeta de entrada<br/>1 a N secuencias (.ab1 F+R, .ab1 individuales o .fasta)"] --> B["Módulo 1 · Detección de archivos<br/>Emparejamiento automático de cebadores (U1/U2, 27F/1492R, F/R, etc.)"]
    B --> C["Módulo 2 · Control de calidad Sanger<br/>Perfiles Phred, relación S/N%, picos secundarios y electroferogramas (Fig. 1 y 2)"]
    C --> D["Módulo 3 · Recorte y consenso bidireccional<br/>Ensamblaje ponderado por Phred y corrección de orientación 5'→3' (Fig. 3, Tabla 1)"]
    D --> E["Módulo 4 · Identificación en cuatro bases de datos<br/>NCBI RefSeq, SILVA NR99 v138.2, GTDB r220 y RDP v19 (Fig. 4 y 5, Tablas 2 y 3)"]
    E --> F["Módulo 5 · Filogenia y distancias evolutivas<br/>Selección dinámica de géneros hermanos y outgroup · MSA DECIPHER · BIC · ML + bootstrap · K80 · PCoA (Fig. 6 a 8)"]
    F --> G["Módulo 6 · Resumen, interpretación y reporte HTML<br/>Conclusiones por aislado, lectura de cada figura y bitácora de reproducibilidad"]
```

---

## Bases de datos de referencia

Cada secuencia curada se evalúa mediante cribado en bloques por 5-mers seguido de alineamiento local exacto Smith-Waterman (`pwalign`) frente a cuatro bases independientes que se descargan una sola vez en `bases_datos_referencia/`:

| # | Base de datos | Versión y fuente | Aporte principal |
| :-: | :--- | :--- | :--- |
| 1 | **NCBI RefSeq Targeted Loci 16S** | Bacteria y Archaea, cepas tipo (`ftp.ncbi.nlm.nih.gov`) + NCBI Taxonomy | Cepas tipo oficiales y accesiones `NR_` con linaje completo. |
| 2 | **SILVA SSU Ref NR99** | Release `138.2` ([DOI 10.5281/zenodo.14169026](https://doi.org/10.5281/zenodo.14169026)) | Amplia cobertura de aislados ambientales, clínicos e industriales. |
| 3 | **GTDB (Genome Taxonomy Database)** | Release `220` ([DOI 10.5281/zenodo.13984843](https://doi.org/10.5281/zenodo.13984843)) | Taxonomía calibrada mediante filogenómica de genomas completos. |
| 4 | **RDP (Ribosomal Database Project)** | Release `19` ([DOI 10.5281/zenodo.14168771](https://doi.org/10.5281/zenodo.14168771)) | Referencia curada clásica para comparación con literatura previa. |

El flujo calcula la concordancia a nivel de género (`X/4`), reconcilia sinonimias taxonómicas recientes (por ejemplo *Lactobacillus* frente a *Lactiplantibacillus*) y señala complejos de especies crípticas cuando dos o más cepas tipo difieren en menos de 0.50%.

---

## Instalación y uso

### Requisitos
- R 4.2 o superior (y RStudio si se prefiere interfaz gráfica).
- Conexión a internet solo durante la primera ejecución (para instalar paquetes faltantes de CRAN/Bioconductor y descargar las bases de referencia en caché local).

### 1. Colocar los archivos de entrada
Descargue o clone el repositorio y pegue sus archivos `.ab1` y/o `.fasta`/`.fa`/`.fna` dentro de `entrada_secuencias/`. Si desea nombrar el proyecto antes de correrlo, edite `NOMBRE_PROYECTO` en las primeras líneas del script (si se deja vacío, se fecha de forma automática).

Para probar el flujo con el lote incluido sin copiar archivos, utilice la opción `--demo` (analiza las 12 lecturas `.ab1` de `datos_ejemplo_BAL/`).

### 2. Ejecutar el análisis

- **En RStudio:** abra `EJECUTAR_AQUI_EN_RSTUDIO.R` y presione **Source**.
- **En macOS:** haga doble clic en `EJECUTAR_ANALISIS_macOS.command`.
- **En Windows:** haga doble clic en `EJECUTAR_ANALISIS_Windows.bat`.
- **Desde terminal:**

```bash
# Analiza ./entrada_secuencias y guarda en una subcarpeta fechada dentro de ./resultados/
Rscript scripts/SangerID_16S_Pipeline_Universal.R

# Correr el ejemplo incluido
Rscript scripts/SangerID_16S_Pipeline_Universal.R --demo

# Analizar cualquier carpeta externa sin mover los archivos
Rscript scripts/SangerID_16S_Pipeline_Universal.R \
  --input "/ruta/a/carpeta_con_secuencias" \
  --project-name "Aislados marinos 2026"
```

### Gestión de proyectos múltiples
No es necesario borrar resultados anteriores al iniciar un proyecto nuevo. Cada corrida genera automáticamente su propia subcarpeta fechada dentro de `resultados/` y registra una huella digital MD5 de los archivos de entrada para evitar mezclar cachés entre lotes. Las bases en `bases_datos_referencia/` se reutilizan entre proyectos sin volver a descargarse.

### Opciones de línea de comandos

| Opción | Descripción | Valor por defecto |
| :--- | :--- | :--- |
| `-i`, `--input <ruta>` | Carpeta con archivos `.ab1` y/o `.fasta` | `./entrada_secuencias` |
| `-o`, `--output <ruta>` | Carpeta de destino específica | `./resultados/<Proyecto>_<FechaHora>` |
| `-p`, `--project-name <texto>` | Nombre del proyecto para títulos y reporte | Automático con fecha |
| `-b`, `--bootstrap <N>` | Réplicas *bootstrap* ML (`1000` análisis final; `200` prueba rápida) | `1000` |
| `--demo` | Ejecuta el análisis sobre `datos_ejemplo_BAL/` | Desactivado |
| `--skip-silva` | Omite SILVA (141 MB) en redes lentas y usa RefSeq, GTDB y RDP | Desactivado |
| `--force-recompute` | Ignora cachés locales del proyecto y recalcula desde cero | Desactivado |
| `-h`, `--help` | Muestra la ayuda | — |

---

## Archivos generados

Dentro de la carpeta creada en `resultados/` se almacenan:

- **Reporte y resumen:**
  - `Reporte_Final_Identificacion_16S.html` (reporte interactivo en estilo NERV HUD con tablas, figuras y lectura automática de resultados).
  - `Conclusiones_Automaticas_Proyecto.md` (resumen taxonómico, alertas técnicas e interpretación de cada figura en formato Markdown).
  - `bitacora_reproducibilidad_sessionInfo.txt` (versiones de R y paquetes empleados).
- **Figuras (PNG a 300 DPI y PDF vectorial en paleta EVA-01):**
  1. `Fig1_Control_Calidad_Sanger` — Perfiles Phred, relación S/N% y picos secundarios.
  2. `Fig2_Electroferogramas_Diagnostico` — Electroferogramas representativos de regiones retenidas y descartadas.
  3. `Fig3_Ensamblaje_Bidireccional_Consenso` — Cobertura 2× y ganancia de calidad Phred tras el ensamblaje.
  4. `Fig4_Consenso_MultiBaseDatos_4DB` — Comparación de asignaciones e identidades en las cuatro bases de referencia.
  5. `Fig5_Resolucion_Taxonomica_Complejos` — Tres cepas tipo más cercanas frente a los umbrales 95.0% y 98.65%, y perfil %GC.
  6. `Fig6_Arbol_Filogenetico_ML_Bootstrap` — Árbol de máxima verosimilitud con modelo seleccionado por BIC, *bootstrap* y grupo externo automático.
  7. `Fig7_Matriz_Identidad_Distancia_K80` — Matriz pareada de identidad (%) y distancia evolutiva Kimura-2-parámetros.
  8. `Fig8_Variabilidad_Sitios_y_Ordenacion_MDS` — Entropía de Shannon por posición y ordenación PCoA/MDS sobre distancias K80.
- **Tablas y secuencias:**
  - `Tabla1_QC_y_Ensamblaje_Consenso.{csv,tsv,html}` y `Tabla2_Consenso_Taxonomico_MultiBaseDatos.{csv,tsv,html}`.
  - `Tabla3_Comparacion_Detallada_4_BasesDatos.csv`, `TablaS1_Top10_CepasTipo_RefSeq_por_Aislado.csv`, `TablaS2_Seleccion_Modelo_Evolutivo_BIC.csv`.
  - `Matriz_Identidad_16S_Porcentaje.csv`, `Matriz_Distancia_Genetica_K80.csv`, `Perfil_Entropia_Sitios_16S.csv`.
  - `Consensos_16S_todos_los_aislados.fasta`, `Aislado_<ID>_16S_curado.fasta`, `MSA_16S_curado.fasta`, `Arbol_ML_16S_Bootstrap.nwk`.

---

## Manual del curso

Para usuarios que se inician en el análisis de secuencias 16S rRNA, el archivo [`MANUAL_CURSO.md`](MANUAL_CURSO.md) explica desde cero cada etapa del proceso, la lectura de las métricas y ejercicios prácticos para aula.

---

## Citación

Si utiliza **SangerID-16S** en un manuscrito, tesis o curso, cite:

> Torres-Martínez, J. J. (2026). *SangerID-16S: flujo automatizado en R para identificación molecular y filogenética (16S rRNA) en múltiples bases de datos* (v1.0.0) [Software]. GitHub. https://github.com/ozono7/SangerID-16S (ORCID: 0009-0002-0033-2286).

También puede exportar la referencia directamente desde GitHub mediante el archivo [`CITATION.cff`](CITATION.cff).

---

## Licencia

Distribuido bajo licencia MIT. Consulte [`LICENSE`](LICENSE).
