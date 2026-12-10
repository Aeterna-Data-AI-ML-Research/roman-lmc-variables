# Source 1272 publication handoff

10 December 2026

**Proposed author and dataset creator** Moran Zavdi.

The [RNAAS draft](RNAAS_LMC_SOURCE_1272_DRAFT.md) presents the result as a localized candidate variable in Roman commissioning images. The available catalog search and detector fits leave its astrophysical class and period open. The manuscript includes the Roman and catalogue acknowledgments and an AI-use disclosure for author review. The AAS requires authors to verify assisted text and results and disclose the tool and its uses. The submission portal requires an author account, affiliation and correspondence details, and an author-reviewed manuscript. [AAS preparation](https://journals.aas.org/research-note-preparation-guidelines) · [AAS disclosure policy](https://journals.aas.org/author-llm-guidelines) · [Submission portal](https://journals.aas.org/submission/)

## Recreate the data supplement

From the repository root, reuse the pinned Docker image and archive. The work folder is on the project volume.

```bash
work="$PWD/tmp/roman-1272-release"
mkdir -p "$work"
docker run --rm --init --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e TMPDIR=/output -e PYTHONDONTWRITEBYTECODE=1 \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -v "$PWD/src:/app/src:ro" -v "$PWD/data:/data:ro" -v "$PWD/outputs:/evidence:ro" \
  -v "$work:/output" --entrypoint python \
  sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502 \
  /app/src/roman_1272_deposit.py
```

The export checks the 45 parent SHA-256 digests. It writes native pixels, uncertainty and DQ in 64-pixel-square cutouts, with original detector origins and WCS. The script validates the serialized cutouts before saving them. The light curves preserve the archived fits and join times and product identities from the headers. Include the supplied dataset README and verify the cutout digests and the 180 measurement rows before creating the dataset ZIP.

## External record

Use the verified dataset ZIP and the separate Zenodo metadata draft in `outputs/roman-1272-release/`. The requested dataset license is CC BY 4.0. In an authenticated Zenodo draft, upload the ZIP, verify creator and license metadata, and reserve the record DOI. Cite that DOI in the manuscript. When the author has completed review, the dataset may be published and the paper submitted to RNAAS. The AAS Zenodo community accepts related datasets once a submission identifier or published article DOI is available. [Zenodo deposit workflow](https://help.zenodo.org/docs/deposit/create-new-upload/) · [DOI reservation](https://help.zenodo.org/docs/deposit/describe-records/reserve-doi/) · [AAS community policy](https://zenodo.org/communities/aas/curation-policy)

The [Nexus technical justification](ROMAN_NEXUS_ALLOCATION_DRAFT.md) gives pilot sizing, verification and scaling criteria. Use the signed-in team account to confirm the team balance and working storage or to submit a new team request. [MyST team management](https://roman-docs.stsci.edu/data-handbook/roman-research-nexus/accounts-and-credit-allocations)

## Manual submission register

Manual submission is the workflow for Zenodo, RNAAS, and Nexus. The SQLite register at `outputs/roman-1272-release/submissions.sqlite3` starts empty. Once an actual receipt is available, record the service, receipt reference or DOI, and submission time with its time zone. The optional artifact argument stores the filename and SHA-256 of the exact file submitted.

```bash
python3 src/roman_submission_log.py list
python3 src/roman_submission_log.py record rnaas \
  --reference "$RNAAS_RECEIPT" --submitted-at "$SUBMISSION_TIMESTAMP" \
  --artifact outputs/roman-1272-release/RNAAS_LMC_SOURCE_1272.tex
```

Use `zenodo` for a submitted dataset using its real record reference or DOI, and `nexus` for a submitted allocation request using the request receipt. A prepared application, draft manuscript, or unsubmitted upload does not generate a register entry.
