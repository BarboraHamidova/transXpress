#!/bin/bash
# Makes the run folders for test ideas 14 (same reads with 1, 8 and 16 threads) and 16 (memory and time on a real library).
# Each folder is a T1 run folder (tests/make_run.sh) whose samples file lists one real library twice (copyA, copyB).
# Run from the clone root:   bash ~/review/prepare_thread_tests.sh
# Other reads:               R1=/path/reads_1.fastq.gz R2=/path/reads_2.fastq.gz bash ~/review/prepare_thread_tests.sh
set -euo pipefail
[ -f tests/make_run.sh ] || { echo "Run this from the clone root (tests/make_run.sh not found)" >&2; exit 1; }
BASE=threadtest
[ -e "$BASE" ] && { echo "$BASE already exists; remove it first if you want to start over" >&2; exit 1; }
R1=${R1:-$HOME/at-pilot/SRR6814509_1.fastq.gz}
R2=${R2:-$HOME/at-pilot/SRR6814509_2.fastq.gz}
for f in "$R1" "$R2"; do [ -s "$f" ] || { echo "Reads not found: $f" >&2; exit 1; }; done
R1=$(realpath "$R1"); R2=$(realpath "$R2")
sample=$(basename "$R1" | sed -E 's/_1\.f(ast)?q(\.gz)?$//')

# t01, t08, t16: Trimmomatic with 1, 8 and 16 threads; t16b: a second 16-thread run
for run in t01 t08 t16 t16b; do
  bash tests/make_run.sh "$BASE/$run" rnaspades resources/db
  rm -r "$BASE/$run/test_data"                     # the T1 reads are not used here
  printf '%s\tcopyA\t%s\t%s\n%s\tcopyB\t%s\t%s\n' "$sample" "$R1" "$R2" "$sample" "$R1" "$R2" > "$BASE/$run/test_samples.txt"
done

echo "Reads: $R1 ($(du -h "$R1" | cut -f1)), $R2 ($(du -h "$R2" | cut -f1))"
echo "Read pairs: $(( $(zcat "$R1" | wc -l) / 4 ))"
echo "Folders: $(ls -d $BASE/* | tr '\n' ' ')"
