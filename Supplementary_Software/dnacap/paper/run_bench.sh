#!/bin/bash
cd ./dna
q1="meiser_unaged song_0d cnr chandak0 lietard_capped"
q2="organick dnaf_illu dnaf_nano antk_f1"
(for n in $q1; do python3 bench_decoders.py $n abpoa,bmala,iterative > benchlog_$n.log 2>&1; done) &
(for n in $q2; do python3 bench_decoders.py $n abpoa,bmala,iterative > benchlog_$n.log 2>&1; done) &
wait
for n in dnaf_illu dnaf_nano; do python3 bench_decoders.py $n dnaformer > benchlog_df_$n.log 2>&1; done
echo ALLDONE > bench_done.flag
