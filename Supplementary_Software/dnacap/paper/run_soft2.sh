P=./data/proc
while ! grep -q SOFTDONE run_soft.log; do sleep 30; done
for n in lietard_normal lietard_capped lietard_spaced antk_f1; do python3 air_soft.py $n $P/$n.pp 2000 300 > softlog_$n.log 2>&1; done
echo SOFT2DONE
