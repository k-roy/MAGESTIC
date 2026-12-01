#!/usr/bin/env python3
"""419h: point a copy of the v8 TRACE configs and manifests at the TRIMMED BAMs (419g), and nowhere else.

Kevin, 2026-11-10: "yes, remap with cutadapt and rerun TRACE". The rerun must differ from the v8 run in the BAMs
ALONE, so this rewrites exactly three things and PROVES it did nothing else:

  manifest rows : .../bams_363/<s>.bam          -> .../bams_419_trimmed/full/<s>.bam
  config paths  : manifest:    .../manifest_v8_<G>.tsv        -> .../manifest_419_<G>.tsv
                  intermediate: /scratch/.../intermediate_v8/<G> -> <OUT>/intermediate/<G>
                  processed:    /scratch/.../processed_v8/<G>    -> <OUT>/processed/<G>

Outputs go to OAK, not scratch: the v8 processed shards were the only copy of the per-pair evidence until
planning/419 copied them, and repeating that would re-create the same single-copy exposure (255 scratch policy).

Guards, each of which would otherwise let a silent difference into the comparison:
  * every rewritten BAM path must EXIST and be non-empty, and its .bai with it;
  * the sample / reference / cohort columns of every manifest row must be byte-identical to v8's;
  * the new config must differ from v8's on exactly the three expected lines and no others;
  * the trimmed BAM set must cover every sample the v8 manifests name.

Usage: 419h_repoint_configs.py <trace_328_dir> <out_dir>    (writes <out_dir>/config, <out_dir>/inputs)
"""
import difflib
import os
import sys

W, OUT = sys.argv[1].rstrip("/"), sys.argv[2].rstrip("/")
GENES = ["NRD1", "NAB3", "SEN1"]
OLD_BAMS = f"{W}/bams_363/"
NEW_BAMS = f"{W}/bams_419_trimmed/full/"
os.makedirs(f"{OUT}/config", exist_ok=True)
os.makedirs(f"{OUT}/inputs", exist_ok=True)

n_rows = 0
for g in GENES:
    # ---- manifest: rewrite the bam column only
    src = f"{W}/inputs/manifest_v8_{g}.tsv"
    dst = f"{OUT}/inputs/manifest_419_{g}.tsv"
    out_lines = []
    with open(src) as fh:
        header = next(fh)
        cols = header.rstrip("\n").split("\t")
        assert cols[:4] == ["sample", "bam", "reference", "cohort"], (src, cols)
        out_lines.append(header)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            assert f[1].startswith(OLD_BAMS), (src, f[1])
            new_bam = NEW_BAMS + f[1][len(OLD_BAMS):]
            assert os.path.getsize(new_bam) > 0, f"missing trimmed BAM: {new_bam}"
            assert os.path.getsize(new_bam + ".bai") > 0, f"missing index: {new_bam}.bai"
            out = list(f)
            out[1] = new_bam
            assert out[0] == f[0] and out[2:] == f[2:], "only the bam column may change"
            out_lines.append("\t".join(out) + "\n")
            n_rows += 1
    open(dst, "w").writelines(out_lines)

    # ---- config: three path lines, nothing else
    csrc = f"{W}/config/363_nns_trace_wgs_v8_{g}.yaml"
    cdst = f"{OUT}/config/419_nns_trace_wgs_trimmed_{g}.yaml"
    old = open(csrc).read()
    new = (old
           .replace(f'{W}/inputs/manifest_v8_{g}.tsv', f'{OUT}/inputs/manifest_419_{g}.tsv')
           .replace(f'/path/to/scratch/trace_363_nns/intermediate_v8/{g}', f'{OUT}/intermediate/{g}')
           .replace(f'/path/to/scratch/trace_363_nns/processed_v8/{g}', f'{OUT}/processed/{g}'))
    changed = [l for l in difflib.unified_diff(old.splitlines(), new.splitlines(), lineterm="", n=0)
               if l.startswith(("+", "-")) and not l.startswith(("+++", "---"))]
    keys = sorted({l.split(":", 1)[0].strip("+- ") for l in changed})
    assert keys == ["intermediate", "manifest", "processed"], f"{g}: unexpected config changes: {keys}\n" + "\n".join(changed)
    open(cdst, "w").write(new)
    for d in (f"{OUT}/intermediate/{g}", f"{OUT}/processed/{g}"):
        os.makedirs(d, exist_ok=True)
    print(f"{g}: manifest {dst} + config {cdst}  ({len(changed)//2} path lines rewritten)")

# ---- coverage: every sample the v8 manifests name must have a trimmed BAM
want = set()
for g in GENES:
    with open(f"{W}/inputs/manifest_v8_{g}.tsv") as fh:
        next(fh)
        want |= {os.path.basename(l.split("\t")[1]) for l in fh}
have = {f for f in os.listdir(NEW_BAMS) if f.endswith(".bam")}
missing = sorted(want - have)
assert not missing, f"{len(missing)} trimmed BAMs missing, e.g. {missing[:3]}"
print(f"OK: {n_rows} manifest rows over {len(want)} BAMs; all present and indexed under {NEW_BAMS}")
