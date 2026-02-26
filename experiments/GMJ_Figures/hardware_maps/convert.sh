#!/bin/bash
for i in *.tex; do
  filename="${i%.tex}"
  echo "--- Processing: $filename ---"
  # Check if PDF was successfully created
  if [ -f "${filename}.pdf" ]; then
    # Convert PDF to SVG (Direct vector-to-vector conversion)
    pdf2svg "${filename}.pdf" "${filename}.svg"
    echo "Successfully created: ${filename}.svg"
  else
    echo "Skipping SVG: ${filename}.pdf not found (LaTeX error)."
  fi
done

echo "--- All tasks complete ---"

