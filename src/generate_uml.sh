#!/bin/bash
# generate_uml.sh
# ===============
# Génère les diagrammes UML de MuDyPy avec pyreverse (inclus dans pylint).
#
# Usage : ./generate_uml.sh [chemin/vers/mudypy]
# Par défaut : cherche mudypy dans le répertoire courant.
#
# Prérequis : pip install pylint

PACKAGE=${1:-mudypy}
OUTPUT_DIR=${2:-.}

echo "Analyse de $PACKAGE..."

# Diagramme des classes (attributs + méthodes + héritage)
pyreverse \
    -o svg \
    -p MuDyPy \
    --colorized \
    --max-color-depth 4 \
    -d "$OUTPUT_DIR" \
    "$PACKAGE"

# Renommer pour clarté
mv "$OUTPUT_DIR/classes_MuDyPy.svg"  "$OUTPUT_DIR/uml_classes.svg"  2>/dev/null
mv "$OUTPUT_DIR/packages_MuDyPy.svg" "$OUTPUT_DIR/uml_packages.svg" 2>/dev/null

echo "Fichiers générés :"
echo "  $OUTPUT_DIR/uml_classes.svg   — diagramme des classes"
echo "  $OUTPUT_DIR/uml_packages.svg  — diagramme des packages"
