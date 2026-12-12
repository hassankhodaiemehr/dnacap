while ! grep -q DECDONE run_dec.log; do sleep 60; done
python3 sweep_clus.py meiser_unaged 0.85 1500 0 0 > declog_meiser_clus.log 2>&1
python3 sweep_clus.py antk_f1 0.65 1500 0 10 > declog_antk_clus.log 2>&1
python3 sweep_clus.py organick 0.85 1500 6000 0 > declog_organick_clus.log 2>&1
python3 sweep_decode.py dnaf_nano 0.8 1500 0 10 > declog_dnaf_nano.log 2>&1
python3 sweep_decode.py dnaf_illu 0.9 1500 0 0 > declog_dnaf_illu.log 2>&1
echo DEC2DONE
