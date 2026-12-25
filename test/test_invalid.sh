#!/bin/sh
set -eu
exe=$1
output=$(mktemp)
trap 'rm -f "$output"' EXIT HUP INT TERM
check() {
    if "$exe" "$1" >"$output" 2>&1; then
        echo "FAIL: invalid input accepted: $1" >&2
        exit 1
    fi
    if ! grep -F "$2" "$output" >/dev/null; then
        cat "$output" >&2
        echo "FAIL: unexpected error for $1" >&2
        exit 1
    fi
    echo "PASS: rejects $1"
}
check bad-n1 'pseudo1D: invalid dimensions'
check bad-dx 'pseudo2D: nonpositive length or spacing'
check zero-variance 'fixsample1D: zero or nonfinite ensemble variance'
check one-member 'fixsample1D: need at least two ensemble members'
check empty-spectrum 'pseudo1D: no nonzero frequency'
check unprepared-slot 'pseudo2D: prepare workspace before use'
