#!/bin/sh
# Run from project root. Exact replay; several tests intentionally fail.
set -eu
make -C cert_engine
D=cert_engine/displacement_iv
H=audit_v64
# Inputs compressed in replay archive; decompress into a temp directory if needed.
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT HUP INT TERM
unpack(){ if [ -f "$1" ]; then echo "$1"; else gzip -dc "$1.gz" > "$T/$(basename "$1")"; echo "$T/$(basename "$1")"; fi; }
E=$(unpack "$H/even_existing.input")
O=$(unpack "$H/odd_small.input")
S=$(unpack "$H/same_even_K0.input")
"$D" "$E" raw structured pivots > "$H/raw_even_struct.out"
"$D" "$E" raw dense pivots > "$H/raw_even_dense.out"
"$D" "$E" raw lower pivots > "$H/raw_even_lower.out"
"$D" "$E" raw upper pivots > "$H/raw_even_upper.out"
"$D" "$O" raw structured pivots > "$H/raw_odd_structured.out"
"$D" "$O" raw dense pivots > "$H/raw_odd_dense.out"
rc=0; WEIL_PIVOTS=1 cert_engine/residual_iv "$S" > "$H/same_even_dense.out" || rc=$?; [ "$rc" -eq 1 ]
for mode in lower upper; do rc=0; "$D" "$S" comparison "$mode" pivots > "$H/same_even_$mode.out" || rc=$?; [ "$rc" -eq 1 ]; done
python "$H/verify_small_logs.py"
"$D" "$E" comparison lower
# Other expensive tests (explicitly expected failure or timeout) can be
# replayed using their corresponding input and the same command.
