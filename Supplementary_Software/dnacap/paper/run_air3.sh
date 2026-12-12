D=./data; E=$D/nb/data_experimental
while ! grep -q ALL2DONE run_air2.log; do sleep 60; done
for x in lietard_normal:Photolithographic_Lietard/normal lietard_capped:Photolithographic_Lietard/capped lietard_spaced:Photolithographic_Lietard/spaced antk_f1:Photolithographic_Antkowiak/File1 meiser_aged:Aging_Meiser/aged meiser_repaired:Aging_Meiser/repaired meiser_unaged:Aging_Meiser/unaged; do
  n=${x%%:*}; p=${x##*:}
  python3 prep_map.py $E/$p/design_files.fasta $D/proc/$n.fq.gz $D/proc/$n.pp 400000 > map_$n.log 2>&1
  python3 air_dataset.py $n $D/proc/$n.pp > airlog_$n.log 2>&1
done
echo ALL3DONE
