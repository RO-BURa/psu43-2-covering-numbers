#!/bin/sh
# GAP checks of the groups, their maximal subgroups and the three covers (a few minutes each, about 8 GB).
set -e
cd "$(dirname "$0")/.."
gap -q -o 8g -c 'IDX:=3;; REP:="data/2_1/rep.txt";; COVER:="data/2_1/cover.txt";;' code/check.g
gap -q -o 8g -c 'IDX:=2;; REP:="data/2_2/rep.txt";; COVER:="data/2_2/cover.txt";;' code/check.g
gap -q -o 8g -c 'IDX:=4;; REP:="data/2_3/rep.txt";; COVER:="data/2_3/cover.txt";;' code/check.g
