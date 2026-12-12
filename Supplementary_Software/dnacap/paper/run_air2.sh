D=./data; E=$D/nb/data_experimental
while ! grep -q ALLDONE run_air.log; do sleep 60; done
python3 prep_map.py $E/Aging_Song/0d/design_files.fasta $D/proc/song_0d.fq.gz $D/proc/song_0d.pp 400000 8000 > map_song_0d.log 2>&1
python3 air_dataset.py song_0d $D/proc/song_0d.pp --ks 1,2,3,4,5,6,8 > airlog_song_0d.log 2>&1
python3 prep_map.py $D/org/refs.fa $D/org/dl_id20.fastq.gz $D/proc/organick.pp 400000 6000 1000000 > map_organick.log 2>&1
python3 air_dataset.py organick $D/proc/organick.pp > airlog_organick.log 2>&1
python3 prep_map.py $D/chandak/exp0.fa $D/chandak_dl/merged.fq.gz $D/proc/chandak0.pp 400000 > map_chandak0.log 2>&1
python3 air_dataset.py chandak0 $D/proc/chandak0.pp > airlog_chandak0.log 2>&1
echo ALL2DONE
