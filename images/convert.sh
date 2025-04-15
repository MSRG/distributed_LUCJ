#!/bin/bash
pdflatex heavyhex.tex

convert -density 300 heavyhex.pdf -quality 100 heavyhex.png
