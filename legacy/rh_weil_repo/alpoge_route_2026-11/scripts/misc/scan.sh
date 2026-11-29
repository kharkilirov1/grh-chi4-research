#!/bin/bash
for spec in "2 chi4" "14 chi4" "31 chi4" "61 chi4" "100 chi4" "31 plus" "31 rand1" "31 rand2"; do
  set -- $spec
  timeout 900 python3 -I /home/claude/scripts/angles2.py $1 2 12800 500 $2 30 || echo "{\"fail\": \"$spec\"}"
done
