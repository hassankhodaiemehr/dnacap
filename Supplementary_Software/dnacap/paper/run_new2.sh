P=./data/proc
while ! grep -q NEWDONE run_new.log; do sleep 30; done
for n in dnaf_nano dnaf_illu; do python3 air_dataset.py $n $P/$n.pp --nclust 3000 > airlog_$n.log 2>&1; done
python3 sweep_decode.py dnaf_nano 0.8 1500 0 10 > declog_dnaf_nano.log 2>&1
python3 sweep_decode.py dnaf_illu 0.9 1500 0 0 > declog_dnaf_illu.log 2>&1
for n in dnaf_nano dnaf_illu antk_f2; do python3 air_soft.py $n $P/$n.pp 800 20 > softlog_$n.log 2>&1; done
for n in song_28d song_56d song_70d; do python3 air_soft.py $n $P/$n.pp 400 4 > softlog_$n.log 2>&1; done
echo NEW2DONE
