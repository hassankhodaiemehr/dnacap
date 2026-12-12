D=./data; E=$D/nb/data_experimental; R=$D/raw
cd $D/proc
for t in 28 56 70; do NMAX=1500000 ./prep.sh song_${t}d pe $R/song${t}_R1.fastq.gz $R/song${t}_R2.fastq.gz; done
NMAX=6000000 ./prep.sh antk_f2 se $R/antk_f2_R1.fastq.gz
NMAX=6000000 ./prep.sh antk_f3 se $R/antk_f3_R1.fastq.gz
cd -
for t in 28 56 70; do
  python3 prep_map.py $E/Aging_Song/${t}d/design_files.fasta $D/proc/song_${t}d.fq.gz $D/proc/song_${t}d.pp 400000 8000 > map_song_${t}d.log 2>&1
  python3 air_dataset.py song_${t}d $D/proc/song_${t}d.pp --ks 1,2,3,4,5,6,8,10 > airlog_song_${t}d.log 2>&1
done
python3 prep_map.py $E/Photolithographic_Antkowiak/File2/design_files.fasta $D/proc/antk_f2.fq.gz $D/proc/antk_f2.pp 400000 12000 > map_antk_f2.log 2>&1
python3 air_dataset.py antk_f2 $D/proc/antk_f2.pp > airlog_antk_f2.log 2>&1
python3 prep_map.py $E/Photolithographic_Antkowiak/File3/design_files.fasta $D/proc/antk_f3.fq.gz $D/proc/antk_f3.pp 300000 8000 > map_antk_f3.log 2>&1
python3 air_dataset.py antk_f3 $D/proc/antk_f3.pp > airlog_antk_f3.log 2>&1
echo NEWDONE
