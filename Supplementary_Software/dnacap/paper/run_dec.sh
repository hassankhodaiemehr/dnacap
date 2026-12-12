python3 sweep_decode.py antk_f1 0.7 1500 0 5 0.9 1.15 0.6 > declog_antk.log 2>&1
python3 sweep_decode.py song_0d 0.9 1500 8000 0 > declog_song.log 2>&1
python3 sweep_decode.py organick 0.85 1500 6000 0 > declog_organick.log 2>&1
python3 sweep_decode.py lietard_capped 0.7 1500 0 5 0.9 1.15 0.6 > declog_lietard.log 2>&1
python3 sweep_decode.py chandak0 0.6 1466 0 5 0.8 1.25 0.6 > declog_chandak.log 2>&1
python3 sweep_clus.py meiser_unaged 0.85 1500 0 0 > declog_meiser_clus.log 2>&1
python3 sweep_clus.py antk_f1 0.7 1500 0 5 0.9 1.15 0.6 > declog_antk_clus.log 2>&1
python3 sweep_decode.py dnaf_nano 0.8 1500 0 10 > declog_dnaf_nano.log 2>&1
python3 sweep_decode.py dnaf_illu 0.9 1500 0 0 > declog_dnaf_illu.log 2>&1
echo DECDONE
