D=./data; E=$D/nb/data_experimental
for x in meiser_unaged:Aging_Meiser/unaged meiser_aged:Aging_Meiser/aged meiser_repaired:Aging_Meiser/repaired lietard_normal:Photolithographic_Lietard/normal lietard_capped:Photolithographic_Lietard/capped lietard_spaced:Photolithographic_Lietard/spaced antk_f1:Photolithographic_Antkowiak/File1 song_0d:Aging_Song/0d; do
  n=${x%%:*}; p=${x##*:}
  while [ ! -s $D/proc/$n.fq.gz ] || ! grep -q "done $n" $D/proc/prep.log; do sleep 30; done
  python3 prep_map.py $E/$p/design_files.fasta $D/proc/$n.fq.gz $D/proc/$n.pairs 200000 > map_$n.log 2>&1
  python3 fit_pairs.py $n $D/proc/$n.pairs > fitlog_$n.log 2>&1
done
echo ALLDONE
