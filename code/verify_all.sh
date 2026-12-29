#!/bin/sh
# Exact verification of the three groups (about 2, 15 and 1 minutes; 2_2 needs about 4 GB).
set -e
cd "$(dirname "$0")/.."
for x in 2_1 2_2 2_3; do python3 -B code/verify.py $x data/$x/rep.txt data/$x/cover.txt data/$x/certificates.gz; done
echo "verify_all: all three groups passed"
