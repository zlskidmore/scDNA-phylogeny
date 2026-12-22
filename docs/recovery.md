# Restart and recovery

## Start a fresh comparison

Use a separate launch directory per donor with fresh work and output directories. Keep older results for comparison. Omit `-resume`, `gvcf_dir` and `scan2_objects` when testing both raw callers. To exercise MT9 generation also omit `hc_annotated` and `hc4k_sites` and supply the tumor alignment, blacklist and four thresholds. Use the historical `bulk_sites` checkpoint when comparing against an archived intersection.

## Failure policy

Use Nextflow 26.10.9, pinned in `nextflow.config`. For task failures, `finish` stops scheduling new work and lets active tasks finish before exiting unsuccessfully. A running native SCAN2 master can take days to finish. This policy cannot protect against a killed driver, workflow-level errors or failure of the master itself.

In [scdna-status](full.md#monitor-a-run), `RETRY` tracks retried attempts separately from final failures. `FINISHING AFTER FAILURE` means the run will exit unsuccessfully once active tasks finish. Wait for the driver to exit before resuming.

The WashU profile retries a failed HaplotypeCaller task up to twice when its task logs report a JVM out-of-memory error or a memory-limit kill. An unexplained exit 137 alone is insufficient. Values below are LSF memory / Java heap in GB.

| Caller | Initial | Retry 1 | Retry 2 |
| --- | --- | --- | --- |
| Germline | 4 / 3 | 8 / 6 | 16 / 12 |
| Single-cell scatter | 20 / 16 | 32 / 24 | 64 / 48 |
| Single-cell whole genome | 32 / 24 | 48 / 36 | 64 / 48 |

Within this revision, changing only the WashU SCAN2 child limit, Docker mount list or launcher heap settings preserves eligibility for cache reuse. Keep the same input files and analysis settings. Upgrading from an earlier revision changes task definitions and can rerun callers. For expensive completed work, use the explicit checkpoints below.

Only complete chromosome groups go to the gather steps. The local `CHECK_SCATTER`
tasks verify the normal chromosome set and compare generated GVCFs with the
expected cell IDs in both scatter and whole-genome modes. Joint calling requires
at least two cells. Check `.nextflow.log` for the first failed task.

Before releasing count tables to downstream steps, the local `CHECK_RECOUNT` task
checks for one read-count group and one table directory per requested label, with
one result per expected cell in each group. For HC bulk counts the expected IDs
are `tumor` and `normal`. For single-cell counts use the samplesheet’s `cell_id` values.

If a recount fails, the joins tolerate unmatched inputs while Nextflow shuts down.
This lets an active SCAN2 master finish under `finish`. The run still fails. Check
`.nextflow.log` for the first failed task and correct any missing or duplicate
labels or cell IDs before resuming.

## Resume a failed run

For a run started on Nextflow 23.10.0, keep its original checkout, environment and single-dash `-entry FULL` command. Start a fresh launch directory for 26.10.9. Cross-version cache reuse has not been validated.

1. Identify the run with `nextflow log` from the original launch directory. Check its trace, driver log and failing task's `.command.err`.
2. Check `bjobs -w` and `bjobs -l JOB_ID` for this run. Native SCAN2 launches its own jobs. Confirm the driver, master and children have stopped before starting another driver against the same work directory. A child can outlive its master. Match the working directory and job IDs before stopping anything.
3. Restore the original environment, profile and inputs. Preserve `.nextflow/` and the work directory, including `work/.helpers`. Use the original work directory option if it was customized. Supply the previous run name explicitly.

```bash
nextflow run "$project/main.nf" --entry FULL -profile washu \
    -params-file "$run_config" -resume "$run_name" \
    -ansi-log false -with-trace -with-report
```

On resume, newly computed and cached tasks both replace matching files in the
output directory. Files that the current run does not publish may remain from an
earlier run. Use a different `--outdir` to keep threshold comparisons separate.

Inspect cached and submitted process names. Changing a threshold should allow reuse of independent tasks. Changes to process names, task commands, input metadata or helper contents can invalidate cache entries. This refactor changes process scopes, so older runs may need explicit checkpoints. Small repository helpers are staged from content-specific snapshots under the work directory. Identical code can reuse those files across worktrees. Large input alignments are never copied by this mechanism.

## Explicit checkpoints

Use either or both options with FULL. Only reuse checkpoints from the same donor, reference, sample set and compatible caller settings. The original samplesheet and alignments remain necessary for other branches.

| Option | Directory contents | Expected next task |
| --- | --- | --- |
| `--gvcf_dir` | One `<cell_id>.hc.g.vcf.gz` and adjacent `.tbi` per cell, published under `haplotypecaller/gvcf` by `HAPLOTYPECALLER` or `FULL --publish_intermediates` | HC_COMBINE |
| `--scan2_objects` | One `<sample_id>/scan2_object.rda` per cell under the completed analysis's `call_mutations` directory | SCAN2_RESCUE |

GVCF files and indexes must be nonempty. Joint calling checks each embedded sample name against the samplesheet. The SCAN2 object lookup checks the expected paths and sizes. This cannot verify the biological provenance of an R object. For raw SCAN2 results use `scan2/object_names.txt` and point `--scan2_objects` at the published `scan2/analysis/call_mutations/` directory. Standalone and verbose runs also publish `scan2/scan2_objects.path`, which points into the original work directory.

## If native SCAN2 failed midway

Nextflow caches the native master as one task. It cannot resume individual Snakemake jobs. Locate the failed START_SCAN2 work directory using the trace and inspect `analysis/.snakemake/log`, the master log and LSF child errors. Keep the original analysis and logs. Never pass a partial object directory to rescue.

If all objects were produced and the native run finished successfully, use the completed directory above. Otherwise correct the failure and resume without `--scan2_objects`. Budget for a fresh native master. Reusing partial Snakemake state requires a separate manual recovery in the original analysis directory. Do not start a second master while that recovery is active. The experimental Nextflow GATK backend is outside the version 1 recovery path.
