#!/bin/bash
# Checks the results of run_trim_tests.sh against what each case should give (trimtest_expected.tsv).
# Run from the clone root:   srun --time=00:15:00 --mem=2G bash ~/review/check_trim_tests.sh
# Writes one line per check to trimtest/check_results.tsv and prints a summary and the failed checks.
set -uo pipefail
cd trimtest || { echo "Run from the clone root" >&2; exit 1; }
OUT=check_results.tsv
printf 'result\tcase\tcheck\tdetail\n' > $OUT
ok()   { printf 'PASS\t%s\t%s\t%s\n' "$1" "$2" "${3:-}" >> $OUT; }
bad()  { printf 'FAIL\t%s\t%s\t%s\n' "$1" "$2" "${3:-}" >> $OUT; }
test_() { if eval "$3"; then ok "$1" "$2" "${4:-}"; else bad "$1" "$2" "${4:-}"; fi; }   # case, check, condition, detail

reads() { [ -s "$1" ] && echo $(( $(zcat "$1" | wc -l) / 4 )) || echo 0; }
names() { zcat "$1" | awk 'NR % 4 == 1 {sub(/[ \t].*/, ""); sub(/\/[12]$/, ""); print}'; }
fingerprint() {   # one line per library: md5 of the decompressed trimmed reads, R1-P and R2-P (or U)
  awk '{for (i = 3; i <= NF; i++) printf "%s ", $i; print ""}' "$1/results/trimmomatic/samples_trimmed.txt" |
    while read -r a b; do echo "$(zcat "$1/$a" | md5sum | cut -c1-12) $( [ -n "${b:-}" ] && zcat "$1/$b" | md5sum | cut -c1-12)"; done
}

# 1. Exit codes of the runs
status() { awk -v c="$1" '$1 == c {print $2}' run_status.tsv; }
for c in case1_pe case2_se case3_mixed case4_blank case5_nonewline case6_many case7_plain; do
  test_ $c "run finished" '[ "$(status $c)" = 0 ]' "exit code $(status $c)"
done
test_ case8_brokenout "run failed (as it should)" '[ -n "$(status case8_brokenout)" ] && [ "$(status case8_brokenout)" != 0 ]' "exit code $(status case8_brokenout)"

# 2. Output of cases 1-7
for c in case1_pe case2_se case3_mixed case4_blank case5_nonewline case6_many case7_plain; do
  in=$c/test_samples.txt
  st=$c/results/trimmomatic/samples_trimmed.txt
  [ -s "$st" ] || { bad $c "samples_trimmed.txt exists" "missing or empty"; continue; }
  ok $c "samples_trimmed.txt exists"
  test_ $c "one line per library" '[ "$(awk "NF" $in | wc -l)" = "$(wc -l < $st)" ]' "input $(awk 'NF' $in | wc -l), output $(wc -l < $st)"
  test_ $c "no blank lines" '! grep -q "^\s*$" $st'
  test_ $c "replicates in input order" 'diff -q <(awk "NF {print \$2}" $in) <(awk "{print \$2}" $st) > /dev/null'
  test_ $c "same columns as input (4 paired, 3 single)" 'diff -q <(awk "NF {print NF}" $in) <(awk "{print NF}" $st) > /dev/null'
  test_ $c "no .tmp files left" '[ -z "$(ls $c/results/trimmomatic/trimmed_reads/ | grep "\.tmp\.")" ]'
  n_bad_gz=0; n_bad_count=0; n_bad_pair=0
  while read -r s r f1 f2; do
    for f in $f1 ${f2:-}; do gzip -t "$c/$f" 2> /dev/null || n_bad_gz=$((n_bad_gz + 1)); done
    nn=$(basename "$f1" | cut -d. -f1)
    log=$c/logs/trimmomatic_parallel/$nn.log
    dir=$c/results/trimmomatic/trimmed_reads
    if [ -n "${f2:-}" ]; then
      line=$(grep -m1 'Input Read Pairs' "$log")
      read -r inp both fwd rev drop <<< "$(sed -E 's/.*Input Read Pairs: ([0-9]+) Both Surviving: ([0-9]+).*Forward Only Surviving: ([0-9]+).*Reverse Only Surviving: ([0-9]+).*Dropped: ([0-9]+).*/\1 \2 \3 \4 \5/' <<< "$line")"
      [ "$(reads $dir/$nn.R1-P.qtrim.fastq.gz)" = "$both" ] && [ "$(reads $dir/$nn.R2-P.qtrim.fastq.gz)" = "$both" ] &&
        [ "$(reads $dir/$nn.R1-U.qtrim.fastq.gz)" = "$fwd" ] && [ "$(reads $dir/$nn.R2-U.qtrim.fastq.gz)" = "$rev" ] &&
        [ $((both + fwd + rev + drop)) = "$inp" ] || n_bad_count=$((n_bad_count + 1))
      diff -q <(names $dir/$nn.R1-P.qtrim.fastq.gz) <(names $dir/$nn.R2-P.qtrim.fastq.gz) > /dev/null || n_bad_pair=$((n_bad_pair + 1))
    else
      line=$(grep -m1 'Input Reads' "$log")
      read -r inp surv drop <<< "$(sed -E 's/.*Input Reads: ([0-9]+) Surviving: ([0-9]+).*Dropped: ([0-9]+).*/\1 \2 \3/' <<< "$line")"
      [ "$(reads $dir/$nn.U.qtrim.fastq.gz)" = "$surv" ] && [ $((surv + drop)) = "$inp" ] || n_bad_count=$((n_bad_count + 1))
    fi
  done < "$st"
  test_ $c "listed read files are valid gzip" '[ $n_bad_gz = 0 ]' "$n_bad_gz bad"
  test_ $c "read counts match the Trimmomatic log" '[ $n_bad_count = 0 ]' "$n_bad_count libraries differ"
  test_ $c "R1-P and R2-P read names pair up" '[ $n_bad_pair = 0 ]' "$n_bad_pair libraries differ"
done

# 3. Same input, same trimmed reads
if [ -s case1_pe/results/trimmomatic/samples_trimmed.txt ]; then
  fingerprint case1_pe > case1_pe.fingerprint
  for c in case4_blank case5_nonewline case7_plain; do
    [ -s $c/results/trimmomatic/samples_trimmed.txt ] || continue
    fingerprint $c > $c.fingerprint
    test_ $c "same trimmed reads as case1" 'diff -q case1_pe.fingerprint $c.fingerprint > /dev/null'
  done
  if [ -s case3_mixed/results/trimmomatic/samples_trimmed.txt ]; then
    fingerprint case3_mixed > case3_mixed.fingerprint
    test_ case3_mixed "paired libraries same as case1 lib 1 and 3" 'diff -q <(sed -n "1p;3p" case1_pe.fingerprint) <(sed -n "1,2p" case3_mixed.fingerprint) > /dev/null'
  fi
  if [ -s case6_many/results/trimmomatic/samples_trimmed.txt ]; then
    fingerprint case6_many > case6_many.fingerprint
    test_ case6_many "lib001-lib101 in order" 'diff -q <(seq -f "lib%03g" 1 101) <(awk "{print \$2}" case6_many/results/trimmomatic/samples_trimmed.txt) > /dev/null'
    test_ case6_many "every 5th library same as case1" 'diff -q <(for i in $(seq 0 100); do sed -n "$(( i % 5 + 1 ))p" case1_pe.fingerprint; done) case6_many.fingerprint > /dev/null'
  fi
fi

# 4. Case 8: the broken output is caught
c=case8_brokenout
test_ $c "gzip -t error in a trimming log" 'grep -q -i "not in gzip format" $c/logs/trimmomatic_parallel/*.log 2> /dev/null'
test_ $c "no file renamed to its final name" '[ -z "$(ls $c/results/trimmomatic/trimmed_reads/ 2> /dev/null | grep "qtrim.fastq.gz" | grep -v "\.tmp\.")" ]'
test_ $c "no samples_trimmed.txt" '[ ! -e $c/results/trimmomatic/samples_trimmed.txt ]'

echo "$(grep -c '^PASS' $OUT) passed, $(grep -c '^FAIL' $OUT) failed (all checks in trimtest/$OUT)"
grep '^FAIL' $OUT | awk -F'\t' '{printf "FAIL  %-16s %-45s %s\n", $2, $3, $4}'
exit 0
