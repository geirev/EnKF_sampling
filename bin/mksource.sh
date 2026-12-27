#!/bin/sh
# Generate deterministic source lists without external preprocessing.
set -eu
export LC_ALL=C

print_sources() {
    variable=$1
    shift
    found=false
    for file in "$@"; do
        [ -f "$file" ] || continue
        if [ "$found" = false ]; then
            printf '%s =' "$variable"
            found=true
        fi
        printf ' %s' "$file"
    done
    if [ "$found" = true ]; then
        printf '\n'
    fi
}
print_sources F90SOURCE *.F90
print_sources F77SOURCE *.F
print_sources INCSOURCE *.H
