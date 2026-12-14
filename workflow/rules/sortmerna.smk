# rRNA filtering with SortMeRNA, on with sortmerna: true.

rule sortmerna_index:
  """
  Builds the SortMeRNA index of the rRNA database once (--task 5: index only), so the sortmerna_parallel jobs
  only read it (--index 0).
  """
  input:
    ref=SORTMERNA_REF
  output:
    directory("resources/sortmerna_idx")
  log:
    "logs/sortmerna_index.log"
  benchmark:
    "benchmarks/sortmerna_index.tsv"
  conda:
    "../envs/sortmerna.yaml"
  threads:
    1
  resources:
    mem_mb=8000,
    runtime="1h"
  shell:
    """
    WORKDIR=$(mktemp -d "${{TMPDIR:-/tmp}}/sortmerna_index.XXXXXX")
    trap 'rm -rf "$WORKDIR"' EXIT
    mkdir -p "$WORKDIR/run" {output}
    # --task 5 builds the index and aligns nothing, so it needs no reads (tested with SortMeRNA 8.0.2)
    sortmerna --ref {input.ref} --idx-dir {output} --workdir "$WORKDIR/run" --task 5 --threads {threads} &> {log}
    # with an empty folder every sortmerna_parallel job would stop (--index 0); stop here, where the cause is clear
    if [ -z "$(ls -A {output})" ]; then
      echo "SortMeRNA wrote no index into {output}" >> {log}
      exit 1
    fi
    """