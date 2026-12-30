#!/bin/bash
#SBATCH --job-name=trimtests
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=trimtest/run_trim_tests.%j.out
# Runs only the trimming rules (target samples_trimmed.txt) for the 8 cases that prepare_trim_tests.sh made.
# Submit from the clone root, with the main env (snakemake) active:   sbatch ~/review/run_trim_tests.sh
# Cases 1-7 use conda envs from CONDA_ENVS (default ~/tx-envs). Case 8 runs without conda,
# so that the fake trimmomatic in trimtest/case8_brokenout/fakebin is the one that runs.
set -uo pipefail          # no -e: one failing case must not stop the others
cd "${SLURM_SUBMIT_DIR:-.}"
[ -d trimtest/case1_pe ] || { echo "Run from the clone root, after prepare_trim_tests.sh" >&2; exit 1; }

CONDA_ENVS=${CONDA_ENVS:-$HOME/tx-envs}
SNAKEMAKE_ARGS=${SNAKEMAKE_ARGS---profile profiles/local --conda-prefix $CONDA_ENVS}
CORES=${SLURM_CPUS_PER_TASK:-8}
TARGET=results/trimmomatic/samples_trimmed.txt

printf 'case\texit_code\n' > trimtest/run_status.tsv
for c in case1_pe case2_se case3_mixed case4_blank case5_nonewline case6_many case7_plain; do
  echo "$(date +%T) $c"
  snakemake $SNAKEMAKE_ARGS --cores "$CORES" -d trimtest/$c $TARGET > trimtest/$c.run.log 2>&1
  printf '%s\t%s\n' "$c" "$?" >> trimtest/run_status.tsv
done

echo "$(date +%T) case8_brokenout (expected to fail)"
PATH="$PWD/trimtest/case8_brokenout/fakebin:$PATH" \
  snakemake --cores "$CORES" -d trimtest/case8_brokenout $TARGET > trimtest/case8_brokenout.run.log 2>&1
printf '%s\t%s\n' case8_brokenout "$?" >> trimtest/run_status.tsv

cat trimtest/run_status.tsv
