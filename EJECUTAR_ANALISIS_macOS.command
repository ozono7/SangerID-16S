#!/bin/bash
# ==============================================================================
# SangerID-16S — Lanzador para macOS
# Autor: Dr. José Juan Torres Martínez (@ozono7)
# ==============================================================================
cd "$(dirname "$0")" || exit 1

echo "======================================================================"
echo "  SangerID-16S — Identificación automática de secuencias 16S rRNA"
echo "  Autor: Dr. José Juan Torres Martínez (@ozono7)"
echo "======================================================================"
echo ""
echo "Carpeta del proyecto: $(pwd)"
echo "Analizando archivos dentro de: entrada_secuencias/"
echo ""

Rscript "scripts/SangerID_16S_Pipeline_Universal.R"
STATUS=$?

echo ""
if [ $STATUS -eq 0 ]; then
  echo "Proceso completado con éxito. Abriendo el reporte HTML más reciente..."
  LATEST_HTML=$(ls -t resultados/*/Reporte_Final_Identificacion_16S.html 2>/dev/null | head -n 1)
  if [ -n "$LATEST_HTML" ]; then
    open "$LATEST_HTML"
  fi
else
  echo "El proceso terminó con advertencias o error (código $STATUS)."
  echo "Revise el mensaje arriba (p. ej., asegúrese de haber pegado archivos .ab1 o .fasta en 'entrada_secuencias/')."
fi
echo ""
read -p "Presione [Enter] para cerrar esta ventana..."
