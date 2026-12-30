#!/bin/bash
# Checks test ideas 14 (same trimmed reads with 1, 8 and 16 threads, and for two copies of one library)
# and 16 (memory and time of each job against what the rule asks for).
# Run from the clone root, after all jobs of submit_thread_tests.sh ended:   srun --time=00:30:00 --mem=2G bash ~/review/check_thread_tests.sh
set -uo pipefail
cd threadtest || { echo "Run from the clone root" >&2; exit 1; }
OUT=thread_results.txt
: > $OUT

# One line per library: checksums of the decompressed R1-P, R1-U, R2-P and R2-U reads
fingerprint() {
  for nn in 00 01; do
    for p in R1-P R1-U R2-P R2-U; do
      f=$1/results/trimmomatic/trimmed_reads/$nn.$p.qtrim.fastq.gz
      if [ -s "$f" ]; then zcat "$f" | md5sum | cut -c1-12; else echo missing; fi
    done | paste -sd' '
  done
}
# Largest MaxRSS of a job's steps, in MB (sacct gives K, M or G)
maxrss_mb() {
  sacct -j "$1" -n -P --format=MaxRSS 2> /dev/null | awk '
    $1 != "" { v = $1; u = substr(v, length(v)); n = v + 0
               if (u == "K") n /= 1024; else if (u == "G") n *= 1024; else if (u != "M") n /= 1048576
               if (n > m) m = n }
    END { printf "%d", m }'
}

# 16. Memory and time
{
  echo "== 16. Memory and time (the job also runs Snakemake, so its peak is a little above Trimmomatic's)"
  printf '%-5s %7s %-10s %-9s %12s %14s %s\n' run threads state elapsed used_MB rule_asks_MB fits
  tail -n +2 jobs.tsv | while IFS=$'\t' read -r run n id; do
    state=$(sacct -j "$id" -n -X -P --format=State 2> /dev/null | head -1)
    elapsed=$(sacct -j "$id" -n -X -P --format=Elapsed 2> /dev/null | head -1)
    used=$(maxrss_mb "$id"); [ "$used" = 0 ] && used=""
    asks=$(( 2048 + 256 * n ))
    [ "${used:-0}" -gt 0 ] && { [ "$used" -le "$asks" ] && fits=yes || fits=NO; } || fits="n/a"
    printf '%-5s %7s %-10s %-9s %12s %14s %s\n' "$run" "$n" "${state:-n/a}" "${elapsed:-n/a}" "${used:-n/a}" "$asks" "$fits"
  done
  echo "The rule's time limit is 4h per library; each job above trimmed 2 libraries."
  echo
} >> $OUT

# 14. Same trimmed reads
fingerprint t01 > t01.fingerprint
{
  echo "== 14. Same trimmed reads"
  for run in t01 t08 t16 t16b; do
    fingerprint $run > $run.fingerprint
    if grep -q missing $run.fingerprint; then echo "FAIL  $run: trimmed files missing"; continue; fi
    [ "$(sed -n 1p $run.fingerprint)" = "$(sed -n 2p $run.fingerprint)" ] \
      && echo "PASS  $run: copyA and copyB identical" || echo "FAIL  $run: copyA and copyB differ"
    [ $run = t01 ] && continue
    diff -q t01.fingerprint $run.fingerprint > /dev/null \
      && echo "PASS  $run: identical to t01 (1 thread)" || echo "FAIL  $run: differs from t01 (1 thread)"
  done
  echo
  echo "Trimmomatic's summary for copyA in each run:"
  for run in t01 t08 t16 t16b; do
    echo "$run  $(grep -m1 'Input Read Pairs' $run/logs/trimmomatic_parallel/00.log 2> /dev/null | sed -E 's/ \([0-9.]+%\)//g')"
  done
} >> $OUT

cat $OUT
