#!/bin/bash

latex_file="$1"
output_dir="out"
out_file="$(basename "$latex_file" .tex)"

# Create the output directory if it doesn't exist
mkdir -p "$output_dir"

# First LaTeX pass
echo "Running LaTeX pass 1..."
pdflatex --interaction=nonstopmode --shell-escape -output-directory="$output_dir" "$latex_file"

# Run Biber for bibliography processing
echo "Running Biber..."
biber --output-directory="$output_dir" "$out_file"

# Second LaTeX pass
echo "Running LaTeX pass 2..."
pdflatex --interaction=nonstopmode --shell-escape -output-directory="$output_dir" "$latex_file"

# Third LaTeX pass (to resolve any remaining cross-references)
echo "Running LaTeX pass 3..."
pdflatex  --interaction=nonstopmode --shell-escape -output-directory="$output_dir" "$latex_file"

# If it fails
if [ $? -ne 0 ]; then
    mv  ./out/rapport.log .
    exit 1
fi

echo "Compilation complete. PDF is in: $output_dir/$out_file.pdf"

# Move the PDF to the main directory
mv "$output_dir/$out_file.pdf" .
rm -rf "$output_dir"
rm -rf "svg-inkscape"
xdg-open "$out_file.pdf"