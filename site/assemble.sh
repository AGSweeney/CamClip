#!/bin/sh
# SPDX-License-Identifier: MIT
# Assemble the GitHub Pages site into one folder (default _site) from the repository.
# Usage, from the repository root:  sh site/assemble.sh [out-dir]
# The result is static HTML and SVG; open out-dir/index.html in a browser to preview it.
set -eu
out="${1:-_site}"
mkdir -p "$out/images"
cp site/index.html "$out/index.html"
cp docs/images/arc-vs-polygon.svg "$out/images/arc-vs-polygon.svg"
cp examples/clip_vs_clipper2/clip_vs_clipper2.html "$out/clip-vs-clipper2.html"
cp examples/fit_arcs/web.html "$out/arc-fit.html"
touch "$out/.nojekyll"
echo "site assembled in $out"
