# Manual del curso — Identificación molecular 16S rRNA en R (`SangerID-16S`)

**Autor:** Dr. José Juan Torres Martínez (`@ozono7` · ORCID: `0009-0002-0033-2286`)  
**Adscripción:** Laboratorio de Biotecnología Molecular (FCQ-UASLP) · Unidad de Genómica Aplicada (FCB-UAdeC)  
**Dirigido a:** estudiantes e investigadores que realizan por primera vez un flujo completo de identificación bacteriana o arqueana por 16S rRNA.

---

## 1. Preparación del entorno

1. Instale **R** (versión 4.2 o superior) desde [CRAN](https://cran.r-project.org/).
2. Instale **RStudio Desktop** desde [Posit](https://posit.co/download/rstudio-desktop/) si prefiere trabajar con interfaz gráfica.
3. Descargue el repositorio `SangerID-16S` desde GitHub (en ZIP o con `git clone https://github.com/ozono7/SangerID-16S.git`).

Los paquetes requeridos de CRAN y Bioconductor se verifican e instalan de forma automática durante la primera ejecución del script.

---

## 2. Archivos de secuenciación y preparación de la carpeta de entrada

Al secuenciar productos de PCR del gen **16S rRNA** (~900–1,500 pb) por el método de Sanger, el servicio entrega archivos **`.ab1`** (formato binario ABIF). Además de la secuencia nucleotídica, cada `.ab1` guarda las cuatro trazas de fluorescencia (A, C, G, T), la calidad Phred por base y la relación señal/ruido del capilar.

Para analizar un lote propio, copie sus archivos dentro de `entrada_secuencias/`. El script acepta cualquier número de muestras (1, 5, 10 o más) en cualquiera de estos formatos:
- Pares bidireccionales `.ab1` (Forward + Reverse, por ejemplo `Muestra1-U1.ab1` y `Muestra1-U2.ab1`, `CepaA_27F.ab1` y `CepaA_1492R.ab1`, `B5_Fwd.ab1` y `B5_Rev.ab1`).
- Lecturas `.ab1` individuales de una sola hebra.
- Secuencias ya ensambladas en formato `.fasta`, `.fa` o `.fna` (simples o multi-FASTA).

---

## 3. Control de calidad Sanger (Figuras 1 y 2)

### Escala de calidad Phred ($Q$)
La calidad Phred relaciona la probabilidad de error ($P_{\text{error}}$) en cada nucleótido mediante:

$$Q = -10 \log_{10}(P_{\text{error}})$$

| Calidad Phred ($Q$) | Probabilidad de error | Precisión por base | Significado práctico |
| :---: | :---: | :---: | :--- |
| Q10 | 1 en 10 (10%) | 90% | Calidad baja (límite de borde) |
| Q13 | 1 en 20 (5%) | 95% | Mínimo en ventana deslizante para ensamblaje 2× |
| Q20 | 1 en 100 (1%) | 99% | Buena calidad por hebra individual |
| Q30 | 1 en 1,000 (0.1%) | 99.9% | Alta calidad por base |
| Q40+ | 1 en 10,000 (0.01%) | 99.99% | Calidad típica en consenso bidireccional concordante |

### Picos secundarios
En un cultivo puro se espera un único pico dominante por posición. Una proporción alta de posiciones con pico secundario $\ge 33\%$ del pico primario (panel C de la Figura 1) suele deberse a heterogeneidad entre las múltiples copias del operón 16S rRNA en el genoma, exceso de ADN molde en la reacción o una mezcla de colonias.

---

## 4. Recorte adaptativo, consenso bidireccional y orientación 5'→3' (Figura 3)

1. **Recorte de extremos:** los primeros 15–30 nucleótidos cercanos al cebador y la cola final 3' (después de ~750–850 pb) pierden resolución capilar (Figura 2C). El script recorta esas regiones con una ventana deslizante de 20 pb ($Q_{\text{medio}} \ge 13$).
2. **Consenso bidireccional:** la lectura reversa se invierte y complementa junto con su vector Phred para alinearse contra la lectura directa. En las posiciones donde ambas hebras coinciden, sus calidades independientes se suman:
   $$Q_{\text{consenso}} = \min(60,\; Q_{\text{Forward}} + Q_{\text{Reverse}})$$
   Las inserciones presentes en una sola hebra (*stutter* capilar) se suprimen salvo que superen claramente la calidad local de la hebra opuesta.
3. **Orientación 5'→3':** si una lectura individual o un archivo FASTA llega en cadena antisentido, el flujo compara sus 5-mers contra la cadena sentido de RefSeq 16S y la invierte de manera automática antes de las búsquedas.

---

## 5. Identificación taxonómica en cuatro bases de datos (Figuras 4 y 5)

Consultar únicamente GenBank general (`nt`) expone el análisis a secuencias mal anotadas o clones sin cultivar. Por ello, `SangerID-16S` contrasta cada aislado contra cuatro bases curadas independientes:

1. **NCBI RefSeq Targeted Loci 16S:** únicamente cepas tipo oficiales (`^T`) de bacterias y arqueas.
2. **SILVA SSU NR99 v138.2:** amplia cobertura taxonómica de aislados ambientales, clínicos e industriales.
3. **GTDB r220:** nomenclatura estandarizada mediante filogenómica de genomas completos.
4. **RDP v19:** referencia histórica clásica del Ribosomal Database Project.

### Criterios de interpretación (IJSEM)
- **$\ge 98.65\%$ de identidad:** umbral estándar para demarcación de especie (Kim et al., 2014).
- **$95.0\% - 98.64\%$:** asignación a nivel de género (Yarza et al., 2014). Con cromatogramas limpios puede indicar una especie divergente; con picos secundarios altos suele reflejar ruido Sanger.
- **Complejos crípticos:** grupos como *Lactiplantibacillus plantarum* / *L. pentosus* / *L. paraplantarum* o *Escherichia coli* / *Shigella* comparten >99.5% en 16S rRNA. La Figura 5 muestra las tres cepas tipo más cercanas para detectar estos empates y recomendar un marcador *housekeeping* (*recA*, *pheS*, *rpoB*, *gyrB*) cuando corresponda.

---

## 6. Filogenia de máxima verosimilitud, distancias K80, entropía y PCoA (Figuras 6 a 8)

1. **Alineamiento múltiple (`DECIPHER`):** alinea los aislados junto con las cepas tipo más cercanas, géneros hermanos seleccionados dinámicamente y un grupo externo (*outgroup*) acorde al filo dominante del lote.
2. **Selección de modelo (`BIC`):** `phangorn::modelTest()` evalúa modelos de sustitución (`JC`, `K80`, `HKY`, `GTR` con parámetros `+G` y `+I`) y elige el de menor BIC.
3. **Árbol ML y *bootstrap* (Figura 6):** estima el árbol de máxima verosimilitud y evalúa la consistencia de cada nodo mediante remuestreo *bootstrap* (Felsenstein, 1985). Valores $\ge 70\%$ respaldan bien un agrupamiento.
4. **Matriz de identidad y distancia K80 (Figura 7):** combina la identidad porcentual directa (triángulo inferior) con la distancia evolutiva corregida Kimura-2-parámetros (triángulo superior).
5. **Entropía de Shannon y ordenación PCoA/MDS (Figura 8):** la entropía localiza regiones conservadas frente a hipervariables a lo largo del alineamiento, mientras que la ordenación PCoA proyecta las distancias K80 en dos dimensiones para visualizar agrupamientos evolutivos.

---

## 7. Prácticas sugeridas para aula

1. **Práctica 1 (lote de ejemplo):** ejecute `Rscript scripts/SangerID_16S_Pipeline_Universal.R --demo --bootstrap 200`, abra `Reporte_Final_Identificacion_16S.html` y compare la calidad Phred antes y después del consenso, la concordancia entre las cuatro bases y el empate entre cepas tipo del complejo.
2. **Práctica 2 (un solo aislado externo):** guarde una única secuencia `.fasta` de cualquier bacteria de interés en una carpeta nueva y ejecute con `--input <carpeta> --project-name "Prueba individual" --bootstrap 200`. Verifique el cambio automático de géneros hermanos, *outgroup* y conclusiones.
3. **Práctica 3 (secuencia invertida):** genere el reverso complementario de una secuencia `.fasta`, analícela con el flujo y confirme en la Tabla 1 la corrección automática de orientación a 5'→3'.
