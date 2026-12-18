# scDNA-phylogeny

This project is a stepwise Nextflow port of the Walter Lab single-cell DNA analysis. The goal is to reconstruct a donor’s cell lineage tree and assign somatic single-nucleotide variants to its branches.

**Status** — Repository scaffold only. The Nextflow files are empty. There is no runnable pipeline yet.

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

## First milestone

Start with one donor and normalize an existing Conbase mutation table. Compare the header, cell identities and sorted records against the verified output before adding a second process. This lets us test the conversion without repeating variant calling.

The first execution target is WashU LSF with Docker. Keep scheduler settings and storage locations configurable so AWS and Google Cloud can be evaluated later. Neither cloud environment has been tested.

## Private reference material

The original SOP, appendix and legacy shell scripts contain internal paths and sample identifiers. They are ignored by Git and will be absent from a fresh clone. Keep these files and real data on approved storage. Some legacy scripts submit jobs when run. Read them before use.
