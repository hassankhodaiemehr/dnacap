P=./data/proc
while ! grep -q ALL3DONE run_air3.log; do sleep 60; done
python3 air_soft.py cnr $P/cnr.pairs 800 20 > softlog_cnr.log 2>&1
for n in meiser_unaged meiser_aged meiser_repaired lietard_normal lietard_capped lietard_spaced antk_f1 song_0d organick chandak0; do
  [ -f air_$n.json ] && python3 air_soft.py $n $P/$n.pp 800 20 > softlog_$n.log 2>&1
done
echo SOFTDONE
