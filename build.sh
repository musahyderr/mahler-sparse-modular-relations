#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dest="$PWD/rebuild"
mkdir -p "$dest"
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp src/*.tex "$scratch/"
cd "$scratch"
for doc in paper2 appendix; do
    for pass in 1 2 3; do
        pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode "$doc.tex" > "$doc.stdout" || { cat "$doc.stdout"; exit 1; }
    done
    if grep -E 'Warning:|^!|Overfull|Underfull|undefined references' "$doc.log"; then exit 1; fi
    grep 'Output written' "$doc.stdout"
    cp "$doc.pdf" "$dest/"
done
