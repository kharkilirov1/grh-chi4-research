#!/bin/sh
set -eu
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ "$#" != 1 ]; then echo 'Usage: replay_residual.sh path/to/witness.input.gz' >&2; exit 2; fi
make -C "$HERE/../cert_engine" residual_iv
T=$(mktemp)
trap 'rm -f "$T"' EXIT HUP INT TERM
gzip -dc "$1" > "$T"
"$HERE/../cert_engine/residual_iv" "$T"
