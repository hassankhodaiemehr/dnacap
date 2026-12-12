D=./data
while ! grep -q ALLDONE run_all.log; do sleep 60; done
python3 prep_map.py $D/org/refs.fa $D/proc/organick_id20.fq.gz $D/proc/organick_id20.pairs 200000 > map_organick_id20.log 2>&1
python3 fit_pairs.py organick_id20 $D/proc/organick_id20.pairs > fitlog_organick_id20.log 2>&1
echo MOREDONE
