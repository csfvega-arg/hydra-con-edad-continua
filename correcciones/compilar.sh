#!/bin/bash
# Compila manuscrito_corregido.tex y respuesta_a_los_referis.tex (requiere aims.cls, logo.pdf y logobottom.pdf de la plantilla AIMS;
# se buscan en $AIMS_DIR, por defecto la carpeta actual).
cd "$(dirname "$0")"
export TEXINPUTS=".:${AIMS_DIR:-.}:"
for f in manuscrito_corregido respuesta_a_los_referis; do
  [ -f $f.tex ] || continue
  pdflatex -interaction=nonstopmode -halt-on-error $f.tex >/dev/null && pdflatex -interaction=nonstopmode -halt-on-error $f.tex >/dev/null && pdflatex -interaction=nonstopmode -halt-on-error $f.tex | grep -E "Warning.*(undefined|multiply)|^Output written" ; echo "$f: exit ${PIPESTATUS[0]}"
done
rm -f *.aux *.log *.out *.toc
