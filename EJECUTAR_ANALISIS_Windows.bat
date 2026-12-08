@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo ======================================================================
echo   SangerID-16S — Identificacion automatica de secuencias 16S rRNA
echo   Autor: Dr. Jose Juan Torres Martinez (@ozono7)
echo ======================================================================
echo.
echo Carpeta del proyecto: %CD%
echo Analizando archivos dentro de: entrada_secuencias\
echo.

Rscript "scripts\SangerID_16S_Pipeline_Universal.R"

echo.
echo Proceso finalizado. Revise la carpeta 'resultados\' para abrir el reporte HTML.
pause
