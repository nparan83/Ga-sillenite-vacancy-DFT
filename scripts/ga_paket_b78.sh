#!/bin/bash
# B7/B8 + Sb Lowdin ham ciktilari -> b78_paket.tar.gz  (= calc/11_review_B7_B8.tar.gz)
# Haric: .save, dalga fonksiyonlari, yuk yogunlugu, pseudo, cube, >20 MB dosyalar (listesi b78_haric_buyuk.txt)
cd /arf/scratch/nparan/SilenitB || exit 1
D=$( (ls -d 03_site/b7_* 08_b8/* 2>/dev/null; find . -maxdepth 3 -type d \( -name 'lw_Sb*' -o -name 'pw_Sb*' \) | sed 's#^\./##') | sort -u)
echo "$D" > b78_dizinler.txt
find $D -type f -size +20M > b78_haric_buyuk.txt
J=$(ls job_b7*.sh job_b8*.sh job_b9*.sh 2>/dev/null)
tar czf b78_paket.tar.gz --exclude='*.save' --exclude='*wfc*' --exclude='charge-density*' \
  --exclude='*.UPF' --exclude='*.upf' --exclude='*.cube' --exclude='*.mix*' \
  -X b78_haric_buyuk.txt $D $J b78_dizinler.txt b78_haric_buyuk.txt
echo "dizin sayisi: $(wc -l < b78_dizinler.txt) | dosya: $(tar tzf b78_paket.tar.gz | wc -l)"
ls -la b78_paket.tar.gz; md5sum b78_paket.tar.gz
echo "--- disarida kalan buyuk dosyalar:"; xargs -r ls -la < b78_haric_buyuk.txt
if [ $(stat -c %s b78_paket.tar.gz) -gt 10000000 ]; then
  split -b 8M -d b78_paket.tar.gz b78_paket.tar.gz.part_ && md5sum b78_paket.tar.gz.part_*
fi
