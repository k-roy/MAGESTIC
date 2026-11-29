# 2025 NNS WGS screen: the drivers behind Figure S7

These three scripts are the record of the run that produced the clonal whole genome sequencing
numbers and Figure S7 for the NRD1, NAB3 and SEN1 MAGESTIC screen (`20250813_NRD1_MAGESTIC_screen_reps_1-3`).
They call this package rather than reimplementing it, so the package alone does not reproduce the
figure and the drivers are kept here beside the code they call.

## 🔴 These copies are path-genericized, and the byte-exact originals are in the data deposit

The copies committed here differ from the scripts that ran **on paths and names only**. Internal
cluster paths have been replaced with `/path/to` placeholders, the lab group name with `mylab`, and a
collaborator's account name with `collaborator`, following the same convention as the rest of this
repository. **Every command, flag, filter, adapter sequence and threshold is exactly as it ran**, so
the record of what was done is intact and only the locations are redacted. These copies are therefore
documentation and will not run until a reader substitutes real paths.

**The byte-exact originals travel in the data deposit**, which is where the verbatim record lives. They
were verified against the originals on the cluster on two independent digests before genericizing, and
these are the md5 sums of those verbatim originals:

| script | md5 of the verbatim original | bytes |
| --- | --- | --- |
| `419g_align_trimmed.sh` | `6c4fc78aec2690adde168be56acacb82` | 5917 |
| `419h_repoint_configs.py` | `d278b5f3130196dce2a0c3318ab9efcf` | 4370 |
| `419i_trace_trimmed.sh` | `c651d53e940c890f3927c7cee14b5a8d` | 3393 |

Quote those md5 sums when citing the deposit, not the checksums of the files in this directory.

## What each script does

| script | what it does |
| --- | --- |
| `419g_align_trimmed.sh` | FASTQ to BAM for the 576 samples, as a SLURM array of one sample per task. It trims Nextera and Tn5 mosaic end adapters with cutadapt under the filters `-q 20 --trim-n -m 20 --max-n=0`, aligns with `bwa mem -Y`, then runs `samtools fixmate`, `sort`, `markdup` and `index`. Each plate maps to the composite reference of its own strain background, which is yKR1026 for NRD1, yKR1028 for NAB3 and yKR1027 for SEN1. A complete BAM that passes `samtools quickcheck` and has an index is skipped, so a preempted task can be requeued without losing finished work. |
| `419h_repoint_configs.py` | Copies the pipeline configs and sample manifests and points them at the newly aligned BAMs, changing the BAM column of each manifest and three path lines of each config and nothing else. It asserts that claim rather than trusting it: every rewritten BAM path and its index must exist and be non-empty, the sample, reference and cohort columns must stay byte identical, the config diff must touch exactly the `manifest`, `intermediate` and `processed` keys, and the new BAM set must cover every sample the old manifests named. |
| `419i_trace_trimmed.sh` | Runs the three calling stages, `bc1`, `sv_plasmid` and `reconcile`, over the 614 clone and design pairs, in chunks of twenty pairs per array task. It imports `magestic.pipelines.wgs._cli` together with TRACE through `PYTHONPATH`. A pair whose reconcile output already exists is skipped, and each task writes its own return code sentinel, so completion is read from the sentinels rather than from an empty queue. |

Run them in that order, since each one consumes what the previous one wrote. The SLURM directives name
a lab partition alongside a preemptible `owners` queue, which is why the chunking and the skip checks
are there, and a reader has to substitute an account and partitions of their own.

## The code they were run against

| package | commit | tag |
| --- | --- | --- |
| MAGESTIC (this repository) | `963c98e06989374ddeb7f5041489da00e494c531` | `v8-nns-remap-20261031` |
| TRACE (`k-roy/TRACE`) | `427926016798672e9b7d66ee76eb84d491cb81a3` | `v8-nns-remap-20261031` |

Both checkouts were read at those commits with no modified and no untracked files, so the two commits
above are the code that ran and not an approximation of it.

One correction worth stating here, because the comment itself is left as it was written: the header of
`419i_trace_trimmed.sh` names MAGESTIC `48b2b92`, which was the previous checkout in that directory.
The tree the run actually imported was at `963c98e`, as the table above records.

## Pinned environment

The binaries come from a fully materialized conda environment that is pinned by checksum rather than
by a version control tag, whose contents hash to `7c7504ba9fba64c4fffa009f047b53f2`. The three binaries
these scripts call were read out of that environment and are **cutadapt 3.5**, **bwa 0.7.17-r1188** and
**samtools 1.21**.

`419i_trace_trimmed.sh` drives the calling stages with a separate Python interpreter from a group home
anaconda installation. Its package versions were not captured, so treat that interpreter as a named
path rather than as a pinned dependency set.

## What this work inherited

The adapter set and the trimming filters in `419g_align_trimmed.sh` are copied verbatim from the
Snakemake whole genome sequencing pipeline written by **Shengdi Li**, as is the choice of `bwa mem -Y`,
and the pinned environment described above is his. His pipeline is the origin of the retention rule
that the downstream sample counts inherit. Adapter trimming was dropped from an earlier remap in this
project and then restored, so this step puts his recipe back rather than improving on it.
