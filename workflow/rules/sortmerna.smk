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

rule sortmerna_parallel:
  """
  SortMeRNA on the trimmed reads of one line of the samples file. Reads that are not rRNA go to
  <index>.R1.fastq.gz and <index>.R2.fastq.gz (single-end: <index>.U.fastq.gz), rRNA reads to <index>.rRNA.*.
  A pair with one rRNA read stays with the reads that are not rRNA (--paired_out), so both files keep their pairs.
  counts_<index>: sample, replicate, reads in, rRNA, kept, percent rRNA (pairs for paired reads).
  """
  input:
    trimmed="results/trimmomatic/trimmed_reads/completed_{job_index}",
    ref=SORTMERNA_REF,
    idx="resources/sortmerna_idx"
  output:
    marker="results/sortmerna/filtered_reads/completed_{job_index}",
    counts="results/sortmerna/filtered_reads/counts_{job_index}"
  log:
    "logs/sortmerna_parallel/{job_index}.log"
  benchmark:
    "benchmarks/sortmerna_parallel/{job_index}.tsv"
  conda:
    "../envs/sortmerna.yaml"
  threads:
    config["sortmerna_threads"]
  resources:
    mem_mb=gb_to_mb(config["sortmerna_memory"]),
    runtime=config["sortmerna_runtime"]
  shell:
    """
    # record the computer this ran on
    source {workflow.basedir}/scripts/tools.sh
    record_host > {log}
    # an empty line of the samples file gives empty files, as in trimmomatic_parallel
    read SAMPLE REPLICATE F_READS R_READS < {input.trimmed} || true
    if [ -z "$REPLICATE" ]; then
      touch {output.marker} {output.counts}
      exit 0
    fi
    OUT=results/sortmerna/filtered_reads/{wildcards.job_index}
    rm -f $OUT.tmp.* &>> {log}
    # kvdb has to be empty at the start of a run, so each job has its own work folder; the index is shared and only
    # read: --index 0 stops the job if the index is missing, so it never builds one into the shared folder
    WORKDIR=$(mktemp -d "${{TMPDIR:-/tmp}}/sortmerna.XXXXXX")
    trap 'rm -rf "$WORKDIR"' EXIT
    if [ -n "$R_READS" ]; then
      sortmerna --ref {input.ref} --idx-dir {input.idx} --index 0 --workdir "$WORKDIR" --threads {threads} --reads $F_READS --reads $R_READS --fastx --out2 --paired_out --zip-out 1 --aligned $OUT.tmp.rrna --other $OUT.tmp.kept &>> {log}
      PARTS="R1:_fwd R2:_rev"
    else
      sortmerna --ref {input.ref} --idx-dir {input.idx} --index 0 --workdir "$WORKDIR" --threads {threads} --reads $F_READS --fastx --zip-out 1 --aligned $OUT.tmp.rrna --other $OUT.tmp.kept &>> {log}
      PARTS="U:"
    fi

    # take PREFIX NAME [empty]: the one file SortMeRNA wrote for PREFIX (it adds its own extension) gets the name NAME
    # after gzip -t. "empty": no file, or an empty one, gives an empty gzip file (a library without rRNA reads).
    take() {{
      local found
      found=$(compgen -G "$1.f*" || true)
      if [ -z "$found" ] && [ "${{3:-}}" = empty ]; then
        gzip -n -c < /dev/null > "$2"
        return
      fi
      if [ "$(printf '%s' "$found" | grep -c .)" != 1 ]; then
        echo "expected one file $1.f*; the files of this job:" >> {log}
        ls -l $OUT.tmp.* >> {log} 2>&1 || true
        exit 1
      fi
      if [ ! -s "$found" ] && [ "${{3:-}}" = empty ]; then
        gzip -n -c < /dev/null > "$2"
        rm "$found"
        return
      fi
      case "$found" in
        *.gz)
          gzip -t "$found" &>> {log}
          mv "$found" "$2" ;;
        *)
          gzip -n -c "$found" > "$2.tmp" 2>> {log}
          mv "$2.tmp" "$2"
          rm "$found" ;;
      esac
    }}
    for PART in $PARTS; do
      NAME=${{PART%%:*}}
      SUFFIX=${{PART#*:}}
      take $OUT.tmp.kept$SUFFIX $OUT.$NAME.fastq.gz
      take $OUT.tmp.rrna$SUFFIX $OUT.rRNA.$NAME.fastq.gz empty
    done
    # SortMeRNA's own report (aligned.log) goes into the job log
    for REPORT in $OUT.tmp.rrna*.log; do
      if [ -f "$REPORT" ]; then cat "$REPORT" >> {log}; fi
    done
    rm -f $OUT.tmp.*

    # every read (pair) of the input is in exactly one of the two outputs, and R2 has as many reads as R1
    count() {{ echo $(( $(zcat "$1" | wc -l) / 4 )); }}
    FIRST=${{PARTS%%:*}}
    IN=$(count $F_READS)
    KEPT=$(count $OUT.$FIRST.fastq.gz)
    RRNA=$(count $OUT.rRNA.$FIRST.fastq.gz)
    echo "reads in $IN, kept $KEPT, rRNA $RRNA" >> {log}
    if [ $(( KEPT + RRNA )) -ne "$IN" ]; then
      echo "kept + rRNA is not the number of reads in" >> {log}
      exit 1
    fi
    if [ -n "$R_READS" ] && {{ [ "$(count $OUT.R2.fastq.gz)" -ne "$KEPT" ] || [ "$(count $OUT.rRNA.R2.fastq.gz)" -ne "$RRNA" ]; }}; then
      echo "R2 has another number of reads than R1, so the pairs are broken" >> {log}
      exit 1
    fi
    awk -v s="$SAMPLE" -v r="$REPLICATE" -v i="$IN" -v x="$RRNA" -v k="$KEPT" 'BEGIN {{ printf "%s\\t%s\\t%d\\t%d\\t%d\\t%.2f\\n", s, r, i, x, k, i ? 100 * x / i : 0 }}' > {output.counts}

    if [ -n "$R_READS" ]; then
      echo $SAMPLE $REPLICATE $OUT.R1.fastq.gz $OUT.R2.fastq.gz > {output.marker} 2>> {log}
    else
      echo $SAMPLE $REPLICATE $OUT.U.fastq.gz > {output.marker} 2>> {log}
    fi
    """

rule sortmerna_merge:
  """
  Lists the reads without rRNA of all lines of the samples file, and the rRNA counts of each line.
  """
  input:
    unpack(sortmerna_completed_parallel_jobs)
  output:
    samples="results/sortmerna/samples_filtered.txt",
    summary="results/sortmerna/rrna_summary.tsv"
  log:
    "logs/sortmerna_merge.log"
  threads:
    1
  resources:
    mem_mb=1024,
    runtime="4h"
  shell:
    """
    cat {input.markers} > {output.samples} 2> {log}
    printf "sample\\treplicate\\treads_in\\treads_rrna\\treads_kept\\tpercent_rrna\\n" > {output.summary} 2>> {log}
    cat {input.counts} >> {output.summary} 2>> {log}
    """