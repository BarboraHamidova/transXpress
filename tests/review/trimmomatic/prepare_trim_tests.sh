#!/bin/bash
# Makes one run folder per Trimmomatic test case (ideas 1-8) under trimtest/ in the clone.
# Each folder is a T1 run folder (tests/make_run.sh) whose test_samples.txt is replaced by the case's samples file.
# Run from the clone root: bash ~/review/prepare_trim_tests.sh
set -euo pipefail
[ -f tests/make_run.sh ] || { echo "Run this from the clone root (tests/make_run.sh not found)" >&2; exit 1; }
BASE=trimtest
[ -e "$BASE" ] && { echo "$BASE already exists; remove it first if you want to start over" >&2; exit 1; }

T=$'\t'
D=test_data
# The five T1 libraries: sample, replicate, forward reads, reverse reads
LIBS=(
  "SRR6345446${T}SRR6345446.repl1${T}$D/SRR6345446_first5k_1.fastq.gz${T}$D/SRR6345446_first5k_2.fastq.gz"
  "SRR6345446${T}SRR6345446.repl2${T}$D/SRR6345446_second5k_1.fastq.gz${T}$D/SRR6345446_second5k_2.fastq.gz"
  "SRR2103848${T}SRR2103848.repl1${T}$D/SRR2103848_first5k_1.fastq.gz${T}$D/SRR2103848_first5k_2.fastq.gz"
  "SRR2103848${T}SRR2103848.repl2${T}$D/SRR2103848_second5k_1.fastq.gz${T}$D/SRR2103848_second5k_2.fastq.gz"
  "SRR2103848${T}SRR2103848.repl3${T}$D/SRR2103848_third5k_1.fastq.gz${T}$D/SRR2103848_third5k_2.fastq.gz"
)
se() { cut -f1-3 <<< "$1"; }   # the same library as single-end: drop the reverse reads

make() { bash tests/make_run.sh "$BASE/$1" rnaspades resources/db; }

# 1 paired-end: the five T1 libraries
make case1_pe
printf '%s\n' "${LIBS[@]}" > $BASE/case1_pe/test_samples.txt

# 2 single-end: two libraries without reverse reads (the samples check needs at least 2 libraries)
make case2_se
{ se "${LIBS[0]}"; se "${LIBS[2]}"; } > $BASE/case2_se/test_samples.txt

# 3 mixed: two paired-end libraries and one single-end
make case3_mixed
{ echo "${LIBS[0]}"; echo "${LIBS[2]}"; se "${LIBS[1]}"; } > $BASE/case3_mixed/test_samples.txt

# 4 blank lines: one in the middle, one at the end
make case4_blank
{ echo "${LIBS[0]}"; echo "${LIBS[1]}"; echo; echo "${LIBS[2]}"; echo "${LIBS[3]}"; echo "${LIBS[4]}"; echo; } > $BASE/case4_blank/test_samples.txt

# 5 no newline after the last line
make case5_nonewline
{ printf '%s\n' "${LIBS[@]:0:4}"; printf '%s' "${LIBS[4]}"; } > $BASE/case5_nonewline/test_samples.txt

# 6 many libraries: 101 lines, the five T1 libraries in turn, each line with its own replicate name
make case6_many
for i in $(seq 1 101); do
  lib=${LIBS[$(( (i - 1) % 5 ))]}
  printf '%s\t%s\t%s\n' "$(cut -f1 <<< "$lib")" "lib$(printf '%03d' $i)" "$(cut -f3- <<< "$lib")"
done > $BASE/case6_many/test_samples.txt

# 7 uncompressed input: the first library as plain .fastq, the rest as in T1
make case7_plain
gunzip -c $BASE/case7_plain/$D/SRR6345446_first5k_1.fastq.gz > $BASE/case7_plain/$D/SRR6345446_first5k_1.fastq
gunzip -c $BASE/case7_plain/$D/SRR6345446_first5k_2.fastq.gz > $BASE/case7_plain/$D/SRR6345446_first5k_2.fastq
{ echo "${LIBS[0]//.fastq.gz/.fastq}"; printf '%s\n' "${LIBS[@]:1}"; } > $BASE/case7_plain/test_samples.txt

# 8 broken output: two libraries, plus a fake trimmomatic that writes non-gzip text into every output file and reports success
make case8_brokenout
printf '%s\n' "${LIBS[@]:0:2}" > $BASE/case8_brokenout/test_samples.txt
mkdir -p $BASE/case8_brokenout/fakebin
cat > $BASE/case8_brokenout/fakebin/trimmomatic <<'FAKE'
#!/bin/bash
# Fake trimmomatic for test 8: writes plain text into each output file and exits 0
for arg in "$@"; do
  case $arg in *.qtrim.fastq.gz) echo "not a gzip file" > "$arg" ;; esac
done
echo "fake trimmomatic: wrote broken output files"
exit 0
FAKE
chmod +x $BASE/case8_brokenout/fakebin/trimmomatic

# Summary of every samples file
echo
printf '%-18s %6s %6s %-14s %-16s %s\n' case lines blank columns final_newline missing_files
for d in $BASE/case*; do
  f=$d/test_samples.txt
  lines=$(awk 'END {print NR}' "$f")
  blank=$(grep -c '^$' "$f" || true)
  cols=$(awk 'NF {print NF}' "$f" | sort | uniq -c | awk '{printf "%sx%s ", $1, $2}')
  [ -z "$(tail -c 1 "$f")" ] && nl=yes || nl=no
  missing=$(cd "$d" && awk '{for (i = 3; i <= NF; i++) print $i}' test_samples.txt | while read -r p; do [ -e "$p" ] || echo x; done | wc -l)
  printf '%-18s %6s %6s %-14s %-16s %s\n' "$(basename $d)" "$lines" "$blank" "$cols" "$nl" "$missing"
done
