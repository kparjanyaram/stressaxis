# StressAxis Option 1 — progress up to the 6 December 2026 cut-off

## ▶ Resume point (end of day 19 Nov 2026, 16:27 UTC)

- **Pipeline:** GSE42983 done (18/18 samples, 0 excluded under Amendment 02). GSE226082 running with low-memory settings (1 download, 6 jobs). If the PC was shut down or slept, resume with `setsid nohup scripts/run_pipeline.sh 6 > logs/run_pipeline.out 2>&1 &`; finished runs are skipped.
- **Amendments:** 01 = `641b721`, 02 (replicate-correlation floor 0.90) = `5fcc751`.
- **GitHub:** github.com/kparjanyaram/stressaxis, `main` pushed up to `bae4489`. Newer local commits still need a push from the user's terminal: `git -C "$env:USERPROFILE\OneDrive\Desktop\StressAxis NGS Reprocessing" push` (after running update_progress.ps1).
- **Google Drive:** zip backup `StressAxis_backup_2026-11-19.zip` uploaded by the user. Only the Chrome web-app shortcut is installed (no G: drive); install Google Drive for desktop for automatic backups.
- **Disk:** WSL virtual disk compacted (C: free 161 GB). After reprocessing, re-run `C:\Users\Public\shrink_wsl_disk.ps1` as admin to shrink it again.
- **Still blocked on the user:** Phase 2 contrast table → `data/metadata/contrasts.tsv`; frozen GRI weights; partner signatures (by 25 Nov, now covering Amendment 02 too).
- **Next for Claude:** check `logs/progress.tsv`; review QC for each finished study; run `concordance.py` on finished studies with deposited counts; fill in the Methods draft numbers; push; copy results to Drive.

Last updated: 2026-11-19. Live status: `logs/progress.tsv` (one line per study start/finish).
The working repository is in WSL at `~/stressaxis` (`\\wsl.localhost\Ubuntu\home\parjanyaram\stressaxis`). This Desktop folder is a copy without the large files; run `update_progress.ps1` to refresh it.

## Done

| Workflow item | Status | Where |
|---|---|---|
| Amendment 01 (H4 withdrawn, wet lab dropped, cut-off fallback) | Written and committed **before any quantification**: commit `641b721`, to cite in the OSF registration | `preregistration/amendment_01.md` |
| Frozen decisions: QC thresholds, library-type rule, study list and priority | Committed in `641b721` | `config/qc_rules.yaml`, `config/config.yaml` |
| Stage 0: environment | micromamba env `stressaxis-ngs`: Python 3.11, Snakemake 9.27.2, fastp 1.1.0, Salmon 1.10.3, SRA Toolkit 3.4.1, MultiQC, PyDESeq2 0.5.4, pytest. Lock file committed | `envs/ngs.yml`, `envs/ngs.lock.yml` |
| Reference (step 1) | Ensembl 115 R64-1-1 files with SHA256SUMS; decoy-aware Salmon index, k = 23; tx2gene (6,612 transcripts and genes) | `ref/` (index is git-ignored) |
| Stage 1: run manifest | 693 runs from 9 projects; 656 included; every included sample has FASTQ and MD5 | `data/metadata/runs.tsv`, `data/metadata/ena/` |
| Stages 2–5: download → fastp → Salmon | Snakemake workflow and helper scripts. One-sample test passed (SRR636640: spot count matches ENA, 88.4 % mapped, library type U, 3 min). **Full run started 2026-11-19 14:30 UTC** | `workflow/Snakefile`, `scripts/` |
| Stage 5: aggregate counts + QC + exclusion log | Script written; runs automatically after each study | `workflow/scripts/aggregate_counts.py` → `data/processed/counts/`, `qc/exclusions.tsv` |
| Stage 6: concordance | Script written; deposited GEO matrices downloaded for 5 studies | `workflow/scripts/concordance.py`, `data/external/deposited/` |
| Stage 7: differential expression | Script written; **waiting on the Phase 2 contrast table** | `workflow/scripts/run_deseq2.py` |
| Methods draft | Written (timeline: 26 Nov – 6 Dec) | `docs/methods_draft.md` |
| Unit tests | 5/5 pass | `tests/test_rules.py` |

## Processing order (frozen)

1. Tier 1, H2O2 studies with reads only: GSE42983 (18 runs), GSE226082 (8 mRNA runs; 24 Ribo-seq runs excluded), PRJNA435567 (4 RNA runs; 4 Ribo runs excluded)
2. Tier 2, previously excluded candidates: GSE339192 (54), GSE331206 (45), GSE94495 (48 runs = 24 samples). GSE276309 stays out (stationary phase)
3. Tier 3, the rest for uniformity: GSE312455 (88), GSE115556 (391)

Total ≈ 301 GB of reads, streamed and deleted run by run.

## Deviations from the workflow document (to note in Methods)

- **Download source.** ENA HTTPS ran at about 40 kB/s from this PC, so the full set could not have finished by 6 December. The protocol's SRA Toolkit fallback became the primary route: NCBI SRA Open Data on S3 (~0.7–4 MB/s), then `vdb-validate`, `fasterq-dump`, and a check that the spot count equals ENA's read count. ENA plus MD5 is now the fallback. The source of each run is logged in `qc/source/`.
- **Salmon version.** bioconda's current Salmon is 2.x, a Rust rewrite whose flags differ from the document's commands. Salmon is pinned to 1.10.3. `--validateMappings` is a no-op in that version, and `--gcBias` is used only for paired-end runs (it is beta for single-end).
- **Library rule in practice.** GSE226082 and PRJNA435567 also contain ribosome-footprint runs. These were excluded under the frozen library rule, using metadata only.

## Blockers and decisions for you

1. **No StressAxis repository on this PC.** WSL and C:\Users\parja were searched; only the workflow .docx was found. So the following are **not** recovered:
   - the Phase 2 contrast table, needed for DESeq2 (stage 7) and fold-change concordance. Put it at `data/metadata/contrasts.tsv` with columns `contrast_id, study, sample_id, role, batch`.
   - the frozen GRI weights (Session 3 artefacts). If they cannot be found, the document says to refit from the frozen specification with the same seed and record that a refit happened.
   This repo is new (`~/stressaxis`), not the original `src/stressaxis` package. Merge it into the real repo when you reach it.
2. **Partner sign-off on 25 Nov.** You confirmed sign-off is given, and the amendment records that. Collect the formal signatures by 25 Nov.
3. **GSE339192 and GSE331206** are still private on GEO, but their reads and supplementary files are public. Check this is acceptable to cite.
4. **No count-level concordance is possible** for GSE42983 and GSE226082 (GEO holds only coverage tracks) or for PRJNA435567 (no GEO series). These will be reported as such.
5. **Keep the PC on and plugged in** until the run finishes. Sleep or a WSL shutdown pauses it. It can be resumed: rerun `scripts/run_pipeline.sh`, and finished runs are skipped.

## Commands (WSL, from `~/stressaxis`)

```bash
cat logs/progress.tsv                                  # status per study
setsid nohup scripts/run_pipeline.sh 10 > logs/run_pipeline.out 2>&1 &   # (re)start / resume
scripts/sx python workflow/scripts/concordance.py      # after studies finish
scripts/sx python workflow/scripts/run_deseq2.py       # once data/metadata/contrasts.tsv exists
```

## Next hard dates

- 25 Nov: partner sign-off
- 6 Dec: reprocessing cut-off (the driver stops starting new studies after this date and logs a deposited-count fallback)
- 14 Dec: OSF preregistration and the `prereg-v1.0` tag; no benchmark before this
- 31 Dec: preprint
