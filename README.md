# scDNA-phylogeny

This project is a stepwise Nextflow port of the Walter Lab single-cell DNA analysis. The goal is to reconstruct a donor’s cell lineage tree and assign somatic single-nucleotide variants to its branches.

**Start here** — [Run the integrated FULL workflow](docs/full.md) from indexed alignments and the study-specific input tables. Validation against the historical donor is in progress.

The repository includes germline preparation, Conbase, single-cell HaplotypeCaller, SCAN2, recounting, consensus and Sequoia/MPBoot. See [downstream commands and validation boundaries](docs/downstream.md). Historical checkpoint replay is validated separately from fresh alignment-to-tree runs.

For fresh runs and reuse of saved GVCFs or SCAN2 objects, see [restart and recovery](docs/recovery.md).

For standalone SCAN2, see [WashU and local Docker execution](docs/downstream.md#scan2).

Already have NR and NV matrices? [Run Sequoia locally with Docker](docs/downstream.md#run-sequoia-from-depth-matrices) or use the WashU profile.

## Analysis overview

The analysis starts with single-cell alignments, a matched bulk normal and a reference genome. Bulk germline markers support Conbase. HaplotypeCaller uses per-cell GVCFs, joint genotyping and normal subtraction. SCAN2 includes rescue and read counting.

The three callers contribute to distinct downstream products.

| Product | How it is built |
| --- | --- |
| OR consensus | Retain a cell and variant pair if any caller reports a passing call. |
| Historical presence matrix | Merge caller-specific presence calls under the historical read thresholds. |
| Phylogeny | Build NR (total depth) and NV (alternate read count) matrices directly from caller-specific counts for Sequoia and MPBoot. |

## Repository map

| Path | Intended role |
| --- | --- |
| `main.nf` | Connect the analysis stages |
| `nextflow.config` | Shared defaults |
| `conf/washu.config` | WashU LSF and container settings |
| `conf/scan2_docker.config` | Standalone SCAN2 on local Docker |
| `modules/` | Individual processes grouped by analysis stage |
| `subworkflows/` | Connect related processes as the workflow grows |
| `bin/` | Helper scripts invoked by processes |
| `docs/` | Methodology and local copies of the SOP and appendix |
| `legacy/` | Original Bash scripts for local reference |

## Prepare the bulk normal BAM

Use the WashU environment setup below. Run this entry point independently of germline calling.

```bash
nextflow run main.nf -entry NORMAL_BAM -profile washu \
    --donor_id example --cram "$root/example.cram" --fasta "$root/reference.fa"
```

Provide a coordinate-sorted CRAM and its matching reference with adjacent `example.cram.crai`, `reference.fa.fai` and `reference.dict`. The task converts, indexes and runs samtools quickcheck. Nextflow copies the new BAM and BAI to `results/alignment/example_normal.bam` and `results/alignment/example_normal.bam.bai`. Allow space for the work and published copies.

To reuse an existing alignment, supply its BAM path with an adjacent `.bam.bai` file.

```bash
nextflow run main.nf -entry NORMAL_BAM -profile washu \
    --donor_id example --normal_bam "$root/example_normal.bam"
```

An explicit BAM takes precedence over CRAM inputs. This path checks file presence only and skips conversion and publication. Both paths emit the sample ID (`example_normal`), BAM and BAI through the subworkflow’s `bam` output. The standalone command prints the paths used by the workflow.

## Run bulk germline HaplotypeCaller

Use the WashU environment setup below with a shared root containing the run directory, reference and CRAM. Start with one chromosome.

```bash
nextflow run main.nf -entry GERMLINE -profile washu -with-trace \
    --donor_id example --cram "$root/example.cram" \
    --fasta "$root/reference.fa" --chromosomes chr22 --outdir check
```

Place `example.cram.crai`, `reference.fa.fai` and `reference.dict` alongside their respective inputs. Use an uncompressed FASTA. Nextflow reuses the sample and reference tuples across chromosome tasks. Each task stages all five files and runs GATK 4.3.0.0 with four PairHMM threads and a 6 GB Java heap on WashU. LSF requests four cores and 8 GB per task.

Use `--chromosomes chr21,chr22` for two tasks. **Omitting the flag submits all 24 chromosomes** (chr1 through chr22, chrX and chrY). Use a fresh output directory for each subset. Each task publishes a VCF and tabix index under `check/germline/`, for example `example.chr22.hc.vcf.gz` and `example.chr22.hc.vcf.gz.tbi`. Full runs automatically concatenate the 24 VCFs in genomic order and run the germline filtering subworkflow. For a full run, replace `--chromosomes chr22` with `--dbsnp "$root/common_all_20180418.vcf.gz"`. Subsets stop after calling and need no dbSNP input.

## Concatenate existing chromosome VCFs

To skip variant calling, point the following command at one donor’s complete chromosome directory. Omit `--chromosomes`.

```bash
nextflow run main.nf -entry GERMLINE_CONCAT -profile washu -with-trace \
    --donor_id example --vcf_dir "$root/chromosome_calls" --outdir check
```

Use one naming convention for all 24 files. The workflow looks for `example.chr1.hc.vcf.gz` first and otherwise expects legacy names such as `1.hc.vcf.gz` and `X.hc.vcf.gz`. Each VCF needs its adjacent `.tbi`. For legacy names, verify that the directory belongs to the donor before running.

Both entry points group calls by donor and order them from chr1 through chr22, then chrX and chrY. Under `check/germline/`, bcftools 1.23 produces `example_normal.vcf.gz`, its `.tbi` and `example_normal.stats.tsv` with per-contig index statistics. The normal VCF is unfiltered.

## Filter germline SNPs

The full `GERMLINE` workflow runs this step automatically. `GERMLINE_CONCAT` stops after concatenation. To start from an existing unfiltered normal VCF and adjacent `.tbi`, run

```bash
nextflow run main.nf -entry GERMLINE_FILTER -profile washu -with-trace \
    --donor_id example --normal_vcf "$root/example_normal.vcf.gz" \
    --dbsnp "$root/common_all_20180418.vcf.gz" --outdir check
```

One WashU task runs GATK 4.3.0.0 SelectVariants and VariantFiltration. It publishes two indexed files under `check/germline/`. The SNP-only file is `example_normal.snps.vcf.gz`. The annotated file is `example_normal.snps.filtered.vcf.gz`. All SNPs remain in the annotated file, including those failing any of the seven legacy filters. Keep the original unfiltered VCF for normal subtraction.

The shared `GERMLINE_FILTERING` subworkflow then runs bcftools 1.15 in a second task. It publishes two indexed VCFs under `check/germline/`.

- `example_normal.snps.pass.vcf.gz` retains records marked PASS.
- `example_normal.snps.pass.dp6.vcf.gz` additionally excludes records with site-level `INFO/DP < 6`.

The task checks the final VCF sample list before publishing either depth-task output. It requires exactly one sample named `<donor_id>_normal`. For the example above, that is `example_normal`. A missing, mismatched or additional sample fails the task.

The third task runs GATK 4.5.0.0 SelectVariants directly through Java. It selects SNPs where the verified normal genotype satisfies `isHet()` and publishes `example_normal.snps.het.vcf.gz` and its tabix index. The subworkflow emits this pair with the donor ID as `hets`.

The fourth task intersects the donor’s heterozygous SNPs with the common dbSNP VCF using bcftools 1.15. Supply the matching genome build and adjacent `.tbi` index. The original analysis used `common_all_20180418.vcf.gz`. Full `GERMLINE` and `GERMLINE_FILTER` runs require this resource.

The donor VCF goes first so `intersection/0002.vcf` contains its shared records. The intersection VCFs stay in the work directory. This task publishes only `check/germline/example.germline_sites.tsv` with columns `CHROM`, `POS`, `REF` and `ALT`. The subworkflow emits the donor ID and this table as `sites` for Conbase.

## Prepare Conbase

Copy [the example CSV](docs/samplesheet.example.csv) to a private `samplesheet.csv`. Supply one donor per run and one row per single cell, in the desired analysis order. Keep the bulk alignment separate. Use the same cell identifiers as the other callers.

| Column | Meaning |
| --- | --- |
| `donor_id` | Must match `--donor_id` |
| `cell_id` | Unique ID starting with a letter or digit, followed by letters, digits, dots, underscores or hyphens. BULK is reserved. |
| `cell_type` | Required metadata such as HSC or MPP. Both Conbase groups use every cell. |
| `bam` | Distinct single-cell BAM path with adjacent `.bam.bai`. Use absolute paths or paths relative to the launch directory. |

Use at least two cells. The reusable `READ_SAMPLESHEET` workflow emits a metadata map, BAM and BAI for each cell. The preparation entry point collects these into a single task. Ensure all input directories are mounted inside the WashU container.

```bash
nextflow run main.nf -entry PREPARE_CONBASE -profile washu \
    --donor_id example --samplesheet "$root/samplesheet.csv" \
    --normal_bam "$root/example_normal.bam" --outdir check
```

Alternatively, replace `--normal_bam` with `--cram` and `--fasta` to trigger normal conversion. Conbase preparation needs no germline table and does not launch the caller. Use `PREPARE_CONBASE` to stop before statistics collection.

The WashU profile runs preparation in the same pinned `gru4/conbase-libnss` image as the caller. Preparation copies `/conbase/bin` and `/conbase/data` from the image into the task. It applies [the WashU patch](assets/conbase/washu.patch) to upstream commit `01fd54e` for chromosome labels, single-worker handling and matplotlib compatibility. It then uses [the bundled defaults](assets/conbase/Params.py) to generate the donor configuration. For N cells, both tree1 and all use MIN_HET 2, MIN_HOM 0, MAX_HET N and the historical inferred MAX_HOM of N − 2.

The configured source stays in the work directory. The task publishes `bam_path_file.run.tsv`, `cell_names.txt` and `Params.py` under `check/conbase/preparation/`. The manifest paths are relative to the caller’s working directory. The statistics task stages `bams/normal.bam`, then `bams/cell0001.bam`, `bams/cell0002.bam` and so on in sheet order, each with its matching index.

## Run Conbase

**The explicit `CONBASE` entry point now runs the full caller.** Use the WashU mounts described below. Start with a completed germline table and a separate output directory for each donor. The published caller filenames are shared across donors.

```bash
nextflow run main.nf -entry CONBASE -profile washu -with-trace \
    --donor_id example --samplesheet "$root/samplesheet.csv" \
    --normal_bam "$root/example_normal.bam" \
    --fasta "$root/reference.fa" --germline_sites "$root/example.germline_sites.tsv" \
    --outdir check
```

The reference needs its adjacent `.fai`. Supplying `--cram` instead of `--normal_bam` also requires the conversion inputs documented above. Use `-entry CONBASE_STATS` with the same inputs to stop after collecting evidence.

The two caller tasks each request 10 cores and 64 GB on WashU. Each runs inside its own `run/` directory so that Conbase writes to `../results/` within the task. The statistics task publishes `check/conbase/calls/single_cell_mutations.json`. The analysis task publishes the TSV, HTML and PDF alongside it. The TSV feeds normalization automatically. Keep the work directory and Nextflow cache to allow `-resume` with the same entry point.

### Reuse saved statistics

Supply the statistics JSON for the requested donor. Preparation reads the ordered cell IDs from its first line and rebuilds both groups using the bundled settings. The header supplies the cell IDs, so this mode cannot independently verify donor identity or recover custom tree settings from a prior installation.

```bash
nextflow run main.nf -entry CONBASE_ANALYZE -profile washu \
    --donor_id example \
    --conbase_json check/conbase/calls/single_cell_mutations.json --outdir reanalysis
```

This starts at analysis and runs normalization without BAMs or statistics collection. Validate the bundled configuration against saved calls before using it for production reanalysis.

## Run Conbase normalization

Use `-entry NORMALIZE_CONBASE` or omit the entry point for the same behavior.

From the repository root on WashU, use Nextflow and Python 3 with an existing Conbase mutation table. Replace the example ID and path. Choose a fresh output directory to protect earlier results.

```bash
nextflow run main.nf --donor_id example --mutations /path/to/single_cell_mutations.tsv --outdir check
```

The workflow pairs the donor ID and input file, then calls CONBASE_NORMALIZE once for the whole table. The unchanged Python converter reads cell columns ending in `:DP` and keeps passing calls. Nextflow publishes a copy at `check/conbase/example.conbase.normalized.tsv`. Omitting `--outdir` defaults to `results`.

Tested on WashU with Nextflow 23.10.0 using the local executor. The pilot output matched the reference header and all 6,120 sorted data rows, including duplicate counts. The module invokes Python explicitly because the shared volume denied direct script execution.

### WashU LSF

On the WashU login node, use a fresh shared run directory containing the project files. Set `root` to the smallest shared directory containing the project, input and work directories. Use the logical storage path. The container needs both that path and its resolved filesystem path.

```bash
root=/path/to/shared/run-root
export NXF_HOME="$HOME/.nextflow"
export LSF_DOCKER_VOLUMES="$root:$root $(realpath "$root"):$(realpath "$root")"
nextflow run main.nf -profile washu -ansi-log false -with-trace \
    --donor_id example --mutations "$root/conbase/results/single_cell_mutations.tsv" --outdir check
```

For normalization, Nextflow submits one job to the general queue under compute-oncology. LSF launches Python 3.12.8 in Docker with one core, 1 GB of memory and a ten-minute limit. The full Bookworm image includes the process tools needed for tracing. The trace file records the LSF job ID under `native_id`.

The published LSF result matched the pilot reference header and all 6,120 sorted records with Nextflow 23.10.0. Without `-profile washu`, execution stays local.

## Private reference material

The original SOP, appendix and legacy shell scripts contain internal paths and sample identifiers. They are ignored by Git and will be absent from a fresh clone. Keep these files and real data on approved storage. Some legacy scripts submit jobs when run. Read them before use.
