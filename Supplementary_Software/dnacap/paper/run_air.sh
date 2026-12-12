D=./data; E=$D/nb/data_experimental
python3 air_dataset.py cnr $D/proc/cnr.pairs > airlog_cnr.log 2>&1
for x in meiser_unaged:Aging_Meiser/unaged meiser_aged:Aging_Meiser/aged meiser_repaired:Aging_Meiser/repaired lietard_normal:Photolithographic_Lietard/normal lietard_capped:Photolithographic_Lietard/capped lietard_spaced:Photolithographic_Lietard/spaced antk_f1:Photolithographic_Antkowiak/File1; do
  n=${x%%:*}; p=${x##*:}
  python3 prep_map.py $E/$p/design_files.fasta $D/proc/$n.fq.gz $D/proc/$n.pp 400000 > map_$n.log 2>&1
  python3 air_dataset.py $n $D/proc/$n.pp > airlog_$n.log 2>&1
done
echo ALLDONE
