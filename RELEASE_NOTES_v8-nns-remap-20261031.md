# Release notes, prepared and not yet published

Tag of record for the analysis: **`v8-nns-remap-20261031`**, commit
`963c98e06989374ddeb7f5041489da00e494c531`.

🔴 **Do not publish a release from this file until Zenodo archiving is switched on for this
repository.** Zenodo archives *releases*, and it only captures releases that are published *after* the
GitHub to Zenodo integration is enabled on the account that owns the repository. A release published
first is not archived and does not acquire a DOI, and the tag alone never acquires one. The order is
therefore:

1. Enable Zenodo archiving for `k-roy/MAGESTIC` from a Zenodo account linked to this GitHub account.
2. Publish the release described below.
3. Confirm the Zenodo deposit appeared, then add the DOI to `CITATION.cff` where the TODO block names
   the two keys it belongs in, and quote the DOI in the manuscript.

## Which commit the release should point at

The existing tag `v8-nns-remap-20261031` already points at `963c98e`, and a tag that is published
cannot be moved, so the release needs a new tag. Point that new tag at **the head commit of the
`chore/citability-license-citation-s7-drivers` branch**, which is `963c98e` with the license, the
citation metadata and the three Figure S7 drivers added, and which is behaviorally identical to
`963c98e` in the pipeline code. Apart from the added files, eleven comment and docstring lines differ.
A release cut there archives the code that produced the numbers together with the metadata that makes
it citable. A release cut at `963c98e` itself would archive a snapshot with no license and no citation
file, and a release cut at the tip of `master` would name code that the analysis never ran.

Two consequences follow. **Merge the pull request with a merge commit rather than a squash or a
rebase**, so that the head commit stays in the history of `master` and remains a legitimate release
target. And settle the tag name before publishing, since `CITATION.cff` records the version string as
`v8-nns-remap-20261031` to match the analysis, while the new tag has to differ from it.

---

## Body to paste into the GitHub release

**MAGESTIC at the NNS whole genome sequencing analysis, now licensed and citable**

This release archives the version of MAGESTIC that produced the clonal whole genome sequencing results
and Figure S7 for the NRD1, NAB3 and SEN1 screen, together with the metadata needed to cite it.

The pipeline code is behaviorally identical to commit `963c98e`, which is the commit the analysis ran
against and which the tag `v8-nns-remap-20261031` already marks. Apart from the files this release
adds, eleven comment and docstring lines differ from that commit, and nothing in the analysis path was
changed for this release.

What this release adds:

- **An MIT license.** The repository previously carried no license file, which left it all rights
  reserved by default even though the packaging metadata had declared MIT for some time. The license
  matches the one on the companion TRACE repository.
- **`CITATION.cff`**, giving a canonical author and a citable version string, with the commit recorded
  alongside it so that a citation names the code that ran rather than a moving branch.
- **The three driver scripts behind Figure S7**, under `reproduce/20250813_NNS_wgs/`. These align the
  576 samples with adapter trimming, point the pipeline configs at the resulting alignments, and run
  the three calling stages over the 614 clone and design pairs. They had lived only on the cluster
  filesystem, so citing the package would not previously have reproduced the figure. The committed
  copies are **path-genericized**, meaning internal cluster paths and account names are replaced with
  placeholders while every command, flag, filter, adapter sequence and threshold is exactly as it ran.
  The byte-exact originals travel in the data deposit, and the accompanying README gives their md5
  sums so a reader can tell the two apart, along with the commits, the pinned environment and what the
  work inherited from Shengdi Li's whole genome sequencing pipeline.
- **Editorial cleanup of comment and documentation headers** in eight tracked files, with no change to
  behavior.

Recommended citation until a DOI exists: this repository at commit `963c98e`, with TRACE cited at
commit `4279260`.
