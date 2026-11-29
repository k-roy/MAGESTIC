#!/bin/bash
# 419i: TRACE over the 614 NNS pairs on the TRIMMED BAMs (419g), to answer whether the four committed S7
# numbers survive adapter trimming. Kevin, 2026-11-10: "yes, remap with cutadapt and rerun TRACE".
#
# 🔴 THIS IS 363aa WITH THE CONFIG PATH CHANGED AND NOTHING ELSE. Same code tree ($C = code_363, i.e. the
# same TRACE 4279260 x magestic 48b2b92 that produced v8), same pinned env, same stage order, same chunking,
# same skip rule, same sentinels. The ONLY difference reaching the caller is which BAMs the manifest names,
# which is the whole point: a call that moves is attributable to trimming alone.
#
# Chunked 20 pairs per task because mylab,owners preempts; every stage is idempotent and each task writes
# its own .rc sentinel, so completion is proven by sentinels and never by squeue being empty.
#SBATCH --job-name=419i_trace_trim
#SBATCH --account=mylab
#SBATCH --partition=mylab,owners
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --array=0-30
export PS1=""
[ -f ~/.bashrc ] && source ~/.bashrc
set -uo pipefail
W=/path/to/projects/NNS/20250813_NRD1_MAGESTIC_screen_reps_1-3/revision_290/trace_328
T=$W/trace_419_trimmed
C=$W/code_363
PY=/path/to/anaconda3/bin/python
PINNED=/path/to/collaborator/projects/WGS_MAGESTIC_QTL_bc_calling/envs/magestic_bc/bin
export PATH="$PINNED:$PATH"
export PYTHONPATH="$C/trace:$C/magestic/src"
export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR=${TMPDIR:-/tmp}/mpl_$$
OUT=$T/runs/full_trimmed; mkdir -p "$OUT"
CHUNK=20

LIST=$OUT/.samples.tsv
if [ "${SLURM_ARRAY_TASK_ID:-0}" = "0" ] || [ ! -s "$LIST" ]; then
  tmp=$LIST.$$
  for g in NRD1 NAB3 SEN1; do
    awk -F'\t' -v g="$g" 'NR>1{print $1"\t"g}' "$W/inputs/assignments_v8_${g}.tsv"
  done > "$tmp"
  mv "$tmp" "$LIST"
fi
until [ -s "$LIST" ]; do sleep 5; done
TOTAL=$(wc -l < "$LIST")
START=$(( SLURM_ARRAY_TASK_ID * CHUNK + 1 ))
END=$(( START + CHUNK - 1 ))
[ "$END" -gt "$TOTAL" ] && END=$TOTAL
echo "419i task ${SLURM_ARRAY_TASK_ID} host $(hostname) $(date -u +%FT%TZ): pairs $START-$END of $TOTAL"
[ "$START" -gt "$TOTAL" ] && { echo "nothing to do"; echo 0 > "$OUT/.task_${SLURM_ARRAY_TASK_ID}_rc"; exit 0; }

fails=0; done_n=0
for i in $(seq "$START" "$END"); do
  S=$(sed -n "${i}p" "$LIST" | cut -f1)
  G=$(sed -n "${i}p" "$LIST" | cut -f2)
  CFG=$T/config/419_nns_trace_wgs_trimmed_${G}.yaml
  [ -s "$CFG" ] || { echo "FATAL: no config $CFG"; echo 99 > "$OUT/.task_${SLURM_ARRAY_TASK_ID}_rc"; exit 1; }
  final=$T/processed/$G/reconcile/${S}.reconcile.tsv
  if [ -s "$final" ]; then echo "  [skip] $S ($G) already reconciled"; done_n=$((done_n+1)); continue; fi
  for ST in bc1 sv_plasmid reconcile; do
    log=$OUT/${S}.${ST}.log
    "$PY" -c "import sys; from magestic.pipelines.wgs._cli import ${ST}_main as m; sys.exit(m(['--config','$CFG','--sample','$S']))" > "$log" 2>&1
    rc=$?
    if [ "$rc" -ne 0 ]; then echo "  FAIL $S ($G) at $ST rc=$rc -> $log"; fails=$((fails+1)); break; fi
  done
  # an exit code is not the proof: the named artifact must exist and be non-empty
  if [ -s "$final" ]; then done_n=$((done_n+1)); else echo "  NO ARTIFACT for $S ($G)"; fi
done
echo "task ${SLURM_ARRAY_TASK_ID}: $done_n reconciled, $fails stage failures"
echo "$fails" > "$OUT/.task_${SLURM_ARRAY_TASK_ID}_rc"
