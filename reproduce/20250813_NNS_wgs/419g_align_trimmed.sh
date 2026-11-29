#!/bin/bash
# 419g: FASTQ -> BAM for the 576 NNS WGS samples WITH Tn5/Nextera adapter trimming restored.
# Kevin, 2026-11-10: "yes, remap with cutadapt and rerun TRACE".
#
# WHY: 363k (the v8 remap behind Figure S7) ran `bwa mem` on the RAW FASTQ. Shengdi's pinned pipeline
# (planning/321), reproduced by 328i/328j, ran cutadapt with the Nextera set and `bwa mem -Y` first.
# Measured on the raw FASTQ (planning/419 section 8, SCG 53132349): a full 15-nt mosaic end is present in
# 9.2% (3D_37) to 12.9% (5C_63) of reads, in BOTH mates, at mean read position 45 - i.e. ~45 bp inserts
# in 2x75 data. bwa soft-clips most of it, but a short adapter tail can align as terminal mismatches,
# which is exactly the evidence TRACE scores at an edit site.
#
# 🔴 EXACTLY ONE THING CHANGES vs 363k: adapter trimming (cutadapt) plus `bwa mem -Y`, which is the pair
# 328j used. fixmate/sort/markdup/index stay as 363k had them - deliberately NOT switched to 328j's gatk
# MarkDuplicates, because two changes at once would make any moved call unattributable.
#
# ADAPTER SET: copied verbatim from 328j_composite_pairs.sbatch line 58 (Shengdi's recipe) - the mosaic
# end in both orientations, plus the Read1/Read2 sequencing-primer + ME forms, as -g/-G (5') and -a/-A (3').
# Filters are his too: -q 20 --trim-n -m 20 --max-n=0.
#
# BINARIES: the same PINNED env as 363k (planning/321, pipeline_hash 7c7504ba9fba64c4fffa009f047b53f2),
# which carries cutadapt 3.5, bwa 0.7.17-r1188 and samtools 1.21.
#
# REFERENCE PER PLATE: identical to 363k, so the reference is held constant and only trimming moves.
#   5C,1D -> yKR1026 NRD1   6C,2D -> yKR1028 NAB3   3D,4D -> yKR1027 SEN1
#
# WRITES A NEW TREE and never touches bams_363: the untrimmed BAMs stay as the comparison arm.
#
# IDEMPOTENT (owners preempts): a complete BAM with a valid EOF and an index is skipped; a partial BAM
# fails quickcheck and is redone. The trimmed FASTQ are node-local and deleted on exit - they are a
# 44 GB intermediate nobody needs twice.
#
# Usage: sbatch --array=1-N 419g_align_trimmed.sh <sample_list> <out_dir>
#SBATCH --job-name=419g_align_trim
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=00:50:00
# 🔴 ORDER MATTERS: source ~/.bashrc BEFORE `set -u` (cluster traps; unbound
# COLORTERM in /etc/profile.d/256term.sh kills the job in ~5 s with no useful log).
export PS1=""
[ -f ~/.bashrc ] && source ~/.bashrc
set -uo pipefail

LIST=${1:?sample list}
OUT=${2:?output dir}
ENV=/path/to/collaborator/projects/WGS_MAGESTIC_QTL_bc_calling/envs/magestic_bc/bin
FQ=/path/to/projects/WGS/20250227_NNS_libraries_yL360_yL364_yL372_yL380/raw_data/fastq
R=/path/to/projects/NNS/20250813_NRD1_MAGESTIC_screen_reps_1-3/revision_290/trace_328/refs_363
mkdir -p "$OUT" "$OUT/logs"

S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
if [ -z "$S" ]; then echo "no sample at line $SLURM_ARRAY_TASK_ID"; exit 0; fi

case "$S" in
  *plate_5C_*|*plate_1D_*) REF=$R/yKR1026_NNS_post_T2T_full.fasta; GENE=NRD1 ;;
  *plate_6C_*|*plate_2D_*) REF=$R/yKR1028_NNS_post_T2T_full.fasta; GENE=NAB3 ;;
  *plate_3D_*|*plate_4D_*) REF=$R/yKR1027_NNS_post_T2T_full.fasta; GENE=SEN1 ;;
  *) echo "FATAL: no reference rule for $S"; exit 1 ;;
esac

BAM=$OUT/$S.bam
R1=$FQ/${S}_R1.fastq.gz
R2=$FQ/${S}_R2.fastq.gz
echo "task $SLURM_ARRAY_TASK_ID  sample $S  gene $GENE  ref $(basename "$REF")  host $(hostname)"

for f in "$R1" "$R2" "$REF"; do
  [ -s "$f" ] || { echo "FATAL: missing or empty $f"; exit 1; }
done

if [ -s "$BAM" ] && [ -s "$BAM.bai" ] && "$ENV/samtools" quickcheck "$BAM" 2>/dev/null; then
  echo "SKIP: $BAM already complete (samtools quickcheck passed)"
  echo "ok" > "$OUT/logs/$S.rc"
  exit 0
fi

TMP=${TMPDIR:-/tmp}/419g_$S.$$
mkdir -p "$TMP"
trap 'rm -rf "$TMP"' EXIT

# ---- the one new stage: Shengdi's cutadapt call, verbatim adapters and filters
A="-g AGATGTGTATAAGAGACAG -G AGATGTGTATAAGAGACAG -a CTGTCTCTTATACACATCT -A CTGTCTCTTATACACATCT -g TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG -G TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG -a CTGTCTCTTATACACATCTGACGCTGCCGACGA -A CTGTCTCTTATACACATCTGACGCTGCCGACGA -g GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG -G GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG -a CTGTCTCTTATACACATCTCCGAGCCCACGAGAC -A CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"
"$ENV/cutadapt" $A -j "${SLURM_CPUS_PER_TASK:-8}" -o "$TMP/r1.fastq" -p "$TMP/r2.fastq" \
  -q 20 --trim-n -m 20 --max-n=0 "$R1" "$R2" > "$OUT/logs/$S.cutadapt.log" 2>&1
rc=$?
[ "$rc" -eq 0 ] || { echo "FATAL: cutadapt rc=$rc for $S -> $OUT/logs/$S.cutadapt.log"; exit 1; }
# an exit code is not the proof: the trimmed pair must exist, be non-empty, and have equal read counts
for f in "$TMP/r1.fastq" "$TMP/r2.fastq"; do
  [ -s "$f" ] || { echo "FATAL: cutadapt produced no $f for $S"; exit 1; }
done
n1=$(( $(wc -l < "$TMP/r1.fastq") / 4 )); n2=$(( $(wc -l < "$TMP/r2.fastq") / 4 ))
[ "$n1" -eq "$n2" ] || { echo "FATAL: trimmed mates out of sync for $S ($n1 vs $n2)"; exit 1; }
echo "cutadapt kept $n1 pairs"

RG="@RG\tID:$S\tSM:$S\tLB:$S\tPL:ILLUMINA\tPU:$S"
"$ENV/bwa" mem -Y -t "${SLURM_CPUS_PER_TASK:-8}" -R "$RG" "$REF" "$TMP/r1.fastq" "$TMP/r2.fastq" 2> "$OUT/logs/$S.bwa.log" \
  | "$ENV/samtools" fixmate -m -O bam - - 2>> "$OUT/logs/$S.bwa.log" \
  | "$ENV/samtools" sort -@ 2 -T "$TMP/sort" -O bam -o "$TMP/pos.bam" - 2>> "$OUT/logs/$S.bwa.log"
"$ENV/samtools" markdup -@ 2 -T "$TMP/md" "$TMP/pos.bam" "$TMP/final.bam" 2>> "$OUT/logs/$S.bwa.log"
"$ENV/samtools" index "$TMP/final.bam"
"$ENV/samtools" quickcheck "$TMP/final.bam" || { echo "FATAL: quickcheck failed for $S"; exit 1; }

mv "$TMP/final.bam" "$BAM"
mv "$TMP/final.bam.bai" "$BAM.bai"
"$ENV/samtools" flagstat "$BAM" > "$OUT/logs/$S.flagstat"
"$ENV/samtools" idxstats "$BAM" > "$OUT/logs/$S.idxstats"
echo "ok" > "$OUT/logs/$S.rc"
echo "DONE $S  $(stat -c%s "$BAM") bytes  $n1 trimmed pairs"
