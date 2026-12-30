#!/bin/bash
# Submits one Slurm job per run folder of prepare_thread_tests.sh. The jobs run one after another (--dependency),
# so they don't read the same reads at the same time and their times are comparable. All on gen-d nodes.
# Run from the clone root, with the main env (snakemake) active:   bash ~/review/submit_thread_tests.sh
set -euo pipefail
[ -d threadtest/t01 ] || { echo "Run prepare_thread_tests.sh first, from the clone root" >&2; exit 1; }
command -v snakemake > /dev/null || { echo "snakemake not found: activate the main env first" >&2; exit 1; }
CONDA_ENVS=${CONDA_ENVS:-$HOME/tx-envs}

printf 'run\tthreads\tjobid\n' > threadtest/jobs.tsv
previous=""
# run:threads:memory of the Slurm job (the rule asks 2048 + 256 x threads MB; the rest is room for Snakemake)
for spec in t01:1:6G t08:8:8G t16:16:10G t16b:16:10G; do
  IFS=: read -r run n mem <<< "$spec"
  id=$(sbatch --parsable --job-name=trim_$run --cpus-per-task=$n --mem=$mem --time=02:00:00 --constraint=gen-d \
         ${previous:+--dependency=afterany:$previous} --output=threadtest/$run.%j.out \
         --wrap="snakemake --profile profiles/local --conda-prefix $CONDA_ENVS --cores $n --set-threads trimmomatic_parallel=$n -d threadtest/$run results/trimmomatic/samples_trimmed.txt")
  printf '%s\t%s\t%s\n' "$run" "$n" "$id" >> threadtest/jobs.tsv
  echo "submitted $run ($n threads): job $id"
  previous=$id
done
