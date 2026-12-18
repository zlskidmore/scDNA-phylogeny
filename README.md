# scDNA-phylogeny

This project is a stepwise Nextflow port of the Walter Lab single-cell DNA analysis. The goal is to reconstruct a donor’s cell lineage tree and assign somatic single-nucleotide variants to its branches.

**Status** — Conbase normalization is implemented. The other stages below are planned.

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
| `modules/` | Individual processes grouped by analysis stage |
| `subworkflows/` | Connect related processes as the workflow grows |
| `bin/` | Helper scripts invoked by processes |
| `docs/` | Methodology and local copies of the SOP and appendix |
| `legacy/` | Original Bash scripts for local reference |

## Run Conbase normalization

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

Nextflow submits one job to the general queue under compute-oncology. LSF launches Python 3.12.8 in Docker with one core, 1 GB of memory and a ten-minute limit. The full Bookworm image includes the process tools needed for tracing. The trace file records the LSF job ID under `native_id`.

The published LSF result matched the pilot reference header and all 6,120 sorted records with Nextflow 23.10.0. Without `-profile washu`, execution stays local.

## Private reference material

The original SOP, appendix and legacy shell scripts contain internal paths and sample identifiers. They are ignored by Git and will be absent from a fresh clone. Keep these files and real data on approved storage. Some legacy scripts submit jobs when run. Read them before use.
