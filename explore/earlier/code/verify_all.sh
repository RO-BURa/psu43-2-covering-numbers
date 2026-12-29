#!/bin/sh
# Exact checks of all six lower-bound certificates (and, as a sanity test, of the known covers). About 10 minutes.
set -e
cd "$(dirname "$0")/.."
C7=0,1,2,3,4,5,6; C5=0,1,2,3,4
CORE=$C7         python3 code/verify.py data/2_1/rep.txt data/2_1/cert_out.txt 332 data/2_1/cover.txt
CORE=$C7 INNER=1 python3 code/verify.py data/2_1/rep.txt data/2_1/cert_all.txt 333
CORE=$C7         python3 code/verify.py data/2_2/rep.txt data/2_2/cert_out.txt 316 data/2_2/cover.txt
CORE=$C7 INNER=1 python3 code/verify.py data/2_2/rep.txt data/2_2/cert_all.txt 317
CORE=$C5         python3 code/verify.py data/2_3/rep.txt data/2_3/cert_out.txt 483 data/2_3/cover.txt
CORE=$C5 INNER=1 python3 code/verify.py data/2_3/rep.txt data/2_3/cert_all.txt 484
echo "verify_all: all six certificates passed"
