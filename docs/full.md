# One-donor analysis on WashU

The `FULL` entry point starts from indexed single-cell BAMs and matched normal and tumor BAMs or CRAMs. Supply a filtered somatic VCF or a list of bulk sites. Every run generates HC4K sites using the MT9 blacklist and four thresholds.

## Required inputs

Copy the synthetic [JSON](full.example.json) and [samplesheet](samplesheet.example.csv) to a private run directory as `full.json` and `full.csv`. Replace the example paths, identifiers and thresholds. Keep donor files outside version control. Use absolute paths visible on the shared filesystem.

| Key | Contents |
| --- | --- |
| donor_id | One donor identifier |
| samplesheet | CSV with donor_id,cell_id,cell_type,bam and optionally sample_id. The latter must match the read-group SM field and defaults to cell_id. Supply at least two distinct cells, unique BAM basenames, and adjacent .bam.bai files. |
| normal_bam or cram | Normal alignment with adjacent .bam.bai or .cram.crai. The workflow converts a CRAM once and shares the resulting indexed BAM. |
| normal_sample | Optional VCF/BAM normal sample name, defaulting to donor_id followed by _normal |
| fasta | Reference FASTA, adjacent .fai and sibling .dict |
| dbsnp | Common dbSNP VCF.gz and adjacent .tbi |
| tumor_bam or tumor_cram | One indexed tumor alignment for generating the HC master table. |
| hc_mt9_blacklist | Exclusion BED for generating MT9. |
| hc_mt9_max_tumor_depth, hc_mt9_max_normal_depth | Maximum bulk depths for MT9. |
| hc_mt9_max_tumor_vaf, hc_mt9_max_normal_vaf | Maximum bulk allele fractions for MT9. |
| scan2_resources | For raw SCAN2 only. Directory containing the uncompressed SCAN2 dbSNP VCF and index, Eagle resources and 6 Mb BED described in [downstream.md](downstream.md) |
| scan2_gatk | Optional. Keep `native` for the historical workflow. See [experimental Nextflow scatter and gather](downstream.md#optional-nextflow-gatk-scatter-and-gather). |
| bulk_vcf | Matched hard-filtered somatic VCF or VCF.gz. Required unless bulk_sites is supplied or singlecell mode runs without assignment. |
| bulk_sites | Optional checkpoint TSV with CHROM, POS, REF, ALT columns. Takes precedence over bulk_vcf. |

### WashU scheduling

The WashU profile sets `LSF_DOCKER_PRESERVE_ENVIRONMENT=false` through LSF's `-env` option so each image supplies its own Python and Java paths. SCAN2 tasks and their Snakemake children retain the submission environment for nested LSF jobs. Keep the volume mounts and networking settings in the launch instructions below.

These optional positive integers apply per workflow run. Existing values in
`full.json` override the defaults. For new runs, remove an old override to use the new default. When resuming an earlier workflow revision, read [recovery](recovery.md) first.

| Key | Default | Purpose |
| --- | ---: | --- |
| `scan2_joblimit` | 100 | Maximum outstanding Snakemake child jobs |
| `scan2_master_cpus` | 4 | LSF CPUs for the SCAN2 parent |
| `sc_hc_max_forks` | 25 | Concurrent single-cell HaplotypeCaller tasks across all cells |
| `sc_hc_cpus` | 2 | LSF CPUs per single-cell scatter task |

At these defaults, scattered single-cell calling can request up to 50 CPU slots at once.
SCAN2 children can each request multiple slots. Neither limit reserves queue capacity.

The WashU profile initially requests 20 GB per single-cell scatter task (16 GB Java heap),
4 GB per germline call (2 CPUs, 3 GB heap), and 4 GB per CRAM conversion
(8 CPUs). Germline and scattered calls use the allocated CPU count for native PairHMM threads.
Whole-genome mode starts with 4 CPUs, 32 GB and a 24 GB heap, leaving PairHMM threading at the original GATK default. The concurrency cap still applies.

### Bulk sites and tree reconstruction

```bash
nextflow run "$project/main.nf" -profile washu --entry BULK_EXCLUSION \
    --donor_id "$donor" --bulk_vcf "$filtered_vcf"
```

The process retains exact PASS records with one distinct A/C/G/T base on each side, skips multiallelic records and writes unique, lexicographically sorted rows to `sequoia/<donor>.bulk_sites.tsv`. It stops if no sites qualify. FILTER=. does not qualify. No depth or VAF cutoffs are applied.

Set `"phylogeny_mode": "singlecell"` in JSON or pass `--phylogeny_mode singlecell` to change which sites contribute to the tree. All three single-cell callers still run. Every mode uses read depths from single-cell BAMs.

| Mode | Single-cell only | Shared with bulk | Bulk only |
| --- | --- | --- | --- |
| `allcallers` (default) | Include | Include once | Include |
| `singlecell` | Include | Include once | Omit |
| `exclude_bulk` | Include | Omit | Omit |

All modes restrict tree matrices to chromosomes 1–22, X and Y. Mitochondrial and alternate contigs remain eligible for OR consensus and variant assignment. Matrix and tree filenames use the mode name.

`FULL` needs `bulk_sites` or `bulk_vcf` unless you select `singlecell` and disable variant assignment. The matched tumor and normal alignments are still required for HC filtering. Tree building and assignment share the same bulk-site recount when both need it. The OR consensus and the four sources used for assignment are unchanged. Changing the tree can change the resulting assignments.

Use separate output directories when comparing trees so the assignment reports stay separate. Reuse the same work directory and `-resume` to reuse completed counts.

The single-VCF method replaces the historical intersection of two somatic call sets. For historical replay use the archived intersection as `bulk_sites`.

### HC inputs

For a fresh run, the tumor alignment and prepared normal feed [bulk read counting](downstream.md#bulk-tumor-and-normal-counts) at single-cell HC candidate sites. The [master table](downstream.md#hc-master-table), [MT9 filtering](downstream.md#hc-mt9) and [normal annotation](downstream.md#hc-normal-annotation) produce the input for HC4K selection.

Remove `hc_annotated` and `hc4k_sites` from older `FULL` parameter files. To reuse saved inputs, run `HC4K` with `hc_annotated` or use `hc4k_sites` in `RECOUNT`, `MATRICES`, `SEQUOIA` or `VARIANT_ASSIGNMENT`. Bulk exclusion is independent.

The samplesheet maps alignment `sample_id` to the downstream `cell_id`. Choose the exact label you want in consensus, tree tips and assignment reports. For example, set `sample_id` to `library_A` and `cell_id` to `sc_1`. The workflow preserves prefixes and checks every caller’s reported cell IDs against the samplesheet. A cell may have no calls. By default, `FULL` recounts bulk sites in each single cell for [variant assignment](downstream.md#variant-assignment). Set `"variant_assignment": false` in the JSON to skip assignment. Including bulk sites in the tree still requires the recount. To restart from saved SCAN2 cell objects instead of submitting a new master, set `scan2_objects` to the call_mutations directory containing one subdirectory per sample_id. That path requires no job limit or SCAN2 reference bundle.

For saved single-cell calls, set `gvcf_dir` to the directory of indexed GVCFs named by cell ID. This skips single-cell HaplotypeCaller and still runs joint genotyping. See [restart and recovery](recovery.md) for both caller checkpoints and fresh-run instructions.

## Install Nextflow

Use [`zlskidmore/nextflow:26.10.9`](https://hub.docker.com/r/zlskidmore/nextflow/tags) for the Nextflow driver. It includes Java 21. The analysis tasks still use their own images.

On a Docker host, check the image version with

```bash
docker run --rm zlskidmore/nextflow:26.10.9 nextflow -version
```

For WashU, run the following commands inside a driver session with the shared filesystem mounted at the same paths as the compute nodes. The session needs access to the cluster’s LSF client and configuration. Check that it can reach the scheduler before launching.

```bash
export NXF_SYNTAX_PARSER=v2
nextflow -version
command -v bsub bjobs bkill
bqueues general
```

Keep the session alive until the workflow exits. Use the same shared launch directory when resuming.

## Launch

Complete the [Nextflow setup](#install-nextflow) first. In strict DSL2, use `--entry FULL` with two dashes. Nextflow options like `-profile` and `-resume` still take one.

Use a fresh shared launch directory. Set `root` to a shared directory containing the checkout, inputs, references, work and outputs. Mount both its logical and resolved paths. Add any other required mounts to `LSF_DOCKER_VOLUMES`. Sequoia uses the [pinned Docker image](downstream.md#run-sequoia-from-depth-matrices). The raw master needs host networking and IPC. Check active master and child jobs first. The cluster enforces a user slot limit across concurrent projects.

```bash
root=/path/to/shared/root
project="$root/scDNA-phylogeny"
run_config="$PWD/full.json"
resolved=$(realpath "$root")
export LSF_DOCKER_VOLUMES="/opt/thpc:/opt/thpc $root:$root"
if [[ "$resolved" != "$root" ]]; then
    export LSF_DOCKER_VOLUMES="$LSF_DOCKER_VOLUMES $resolved:$resolved"
fi
export LSF_DOCKER_NETWORK=host LSF_DOCKER_IPC=host

nextflow run "$project/main.nf" --entry FULL -profile washu \
    -params-file "$run_config" -ansi-log false -with-trace -with-report
```

To preview the workflow without submitting tasks, append `-preview`. A preview does not test the containers or execute the analysis.

Keep the driver alive until the workflow ends. When recovering, check that no previous master or child jobs are using the same paths before using `-resume`. Use fresh trace and report filenames on each restart.

## Monitor a run

From the launch directory, run the following with `project` set to the checkout path.

```bash
python3 "$project/bin/scdna-status"
watch -n 60 python3 "$project/bin/scdna-status"
```

Pass a launch directory as an argument to check another run. This read-only command
uses Python 3.6+ and the existing `.nextflow.log`, trace and SCAN2 task log. It queries
LSF once for outstanding job IDs. It writes no files and requires no workflow changes.

Counts cover observed task attempts in the current invocation, including cache hits
on resume. For `FULL`, the command groups processes by stage and distinguishes
repeated tasks such as bulk and single-cell read counting. It compares the manifest
in `bin/scdna-status` with the processes Nextflow registered for this invocation.
Update the manifest when changing workflow names or adding stages.

- `WAITING` means Nextflow registered the process but no task has been observed.
- `SKIPPED` means the run omitted an optional process, for example because it used
  saved GVCFs, SCAN2 objects, or a different caller mode. This requires the final
  Sequoia registration in the log. Incomplete startup logs can show `UNKNOWN`.
- `PENDING` and `RUNNING` reflect LSF. `COMPLETE`, `CACHED` and `FAILED` describe
  observed attempts. More tasks may arrive for a process as inputs become available.
- `RETRY` counts failed attempts that Nextflow explicitly retried. A successful
  run with retries shows `COMPLETED WITH RETRIES`. A separate failed shard or
  an exhausted retry still counts under `FAIL`.
- `FINISHING AFTER FAILURE` means the run failed and Nextflow is waiting for
  active tasks. Wait for them to finish before restarting. The final status is
  `FAILED` even if a long-running task completes successfully.

Standalone entries list observed tasks only. SCAN2 steps are reported separately
and do not predict time remaining.
`ACTIVE` means LSF reports running or pending jobs. `UNKNOWN` means the available
records cannot confirm a state. The sample label comes from `full.json` when present,
otherwise the directory name. Keep one donor per launch directory.

## Published results

`FULL` defaults to `"publish_intermediates": false`. It publishes the following
products when generated, using the existing filenames.

| Directory | Contents |
| --- | --- |
| `germline/` | PASS SNPs with depth ≥6 and tabix index |
| `conbase/` | Statistics and mutation tables for both marker sets, normalized calls |
| `haplotypecaller/` | Normalized calls, master table, MT9 and HC4K sites |
| `scan2/` | Per-cell objects, sample list, rescued mutations and normalized calls |
| `consensus/` | OR calls, missed calls and summary metrics |
| `sequoia/` | Bulk sites, total and variant depth matrices, phylogeny results and per-branch variant lists |

Use `--publish_intermediates` or set `"publish_intermediates": true` in the JSON
to restore the previous output set, including converted BAMs, per-cell GVCFs,
per-cell counts and the presence matrices generated during assignment. Other entry
points retain their usual outputs. This option only controls copies to the
output directory. Keep `work/` and `.nextflow/` for resume. Switching the flag
off does not delete files published earlier.

## Dependencies and validation

1. A read-group header check gates germline, single-cell calling and native SCAN2 on the expected normal sample. Germline GATK runs on 24 chromosomes. Independent single-cell HaplotypeCaller tasks feed joint calling and subtraction against the unfiltered normal VCF.
2. Conbase preparation is shared. The consensus branch uses dbSNP-restricted normal markers. A second, separately published Conbase run uses all heterozygous normal SNPs for the phylogeny. Its mutation table supplies the four site columns. These outputs live in conbase/calls and conbase/het.
3. SCAN2 runs its own scheduler. The master validates the expected set of nonempty object files before rescue. Rescue yields the third site list.
4. The workflow recounts each cell against each of the Conbase-het, HC4K and SCAN2 site lists. It normalizes SCAN2 at 6/3 and builds the three-way OR from the three normalized tables. The assignment matrices use 1/1. A valid header-only site list contributes no rows and retains the cell columns. Check the caller and filtering thresholds if this is unexpected. Invalid headers and a final matrix without variants still fail.
5. The depth branch independently constructs paired NR/NV matrices, applies the selected phylogeny mode, checks row and column identity, and invokes Sequoia and MPBoot. Inspect the assigned mutation table, Newick tree and PDFs under sequoia/phylogeny.
6. `VARIANT_ASSIGNMENT` matches four presence matrices to the resulting tree. See `sequoia/variant_assignment/` for counts, caller evidence and deduplicated lists.

A complete execution is still subject to biological comparison. Check sample identities, caller site and genotype records, matrix axes, excluded sites, tree topology and branch assignments. Record bootstrap label differences separately. A successful preview or synthetic test alone does not establish agreement.

### Single-cell HaplotypeCaller

By default, `--sc_hc_mode scatter` calls chr1–22, chrX and chrY separately for each cell.
Each contiguous group of remaining sequences in the reference dictionary gets one
additional task. As soon as a cell's tasks finish, GatherVcfs combines them in dictionary
order. A local `CHECK_SCATTER` task verifies the complete set of gathered cell IDs before downstream analysis. The `HAPLOTYPECALLER` entry point and `FULL` runs with `--publish_intermediates true` publish the final GVCF and index under `haplotypecaller/gvcf/`.

Use `--sc_hc_mode whole` for the original whole-genome call per cell.
Providing `--gvcf_dir` bypasses both modes. For validation, use separate output
directories and compare GVCF records and downstream calls against whole-genome results.
