while ! grep -q DECDONE run_dec.log; do sleep 60; done
python3 sweep_clus.py meiser_unaged 0.85 1500 0 0 > declog_meiser_clus015.log 2>&1
echo DEC3DONE
