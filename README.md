# scDNA-phylogeny

A Nextflow DSL2 workflow for reconstructing a donor’s cell lineage tree from single-cell DNA sequencing. The workflow runs on WashU LSF using Docker containers.

[**Workflow overview and diagram →**](https://github.com/zlskidmore/scDNA-phylogeny/wiki)

## Results

- **Variant calls** — The OR consensus lists each variant and cell reported by Conbase, GATK HaplotypeCaller or SCAN2, with the callers that support it. See `results/consensus/`.
- **Phylogeny** — Sequoia and MPBoot use single-cell read depths to infer the tree and assign mutations to branches. The default includes bulk candidates. See [phylogeny modes](docs/full.md#bulk-sites-and-tree-reconstruction) to change the site selection. See `results/sequoia/phylogeny/`.
- **Variant assignment** — After building the tree, `FULL` matches bulk and single-cell candidates to clades and tips using the single-cell reads. See [assignment outputs and replay](docs/downstream.md#variant-assignment).

## Quick start

Use the `zlskidmore/nextflow:26.10.9` driver image with strict DSL2. See [WashU setup](docs/full.md#install-nextflow). For a fresh run, prepare indexed single-cell BAMs, matched bulk normal and tumor alignments, a filtered somatic VCF and hg38 resources. Follow the [input and WashU setup guide](docs/full.md) to configure the MT9 thresholds, create a private `full.json` and set `project` to the checkout directory.

Run from a separate shared directory for each donor. Select the full workflow with `--entry FULL`. Omitting it runs only Conbase normalization.

```bash
nextflow run "$project/main.nf" -profile washu --entry FULL \
    -params-file full.json -ansi-log false -with-trace -with-report > driver.log 2>&1
```

The terminal stays quiet while Nextflow writes to `driver.log`. To monitor progress, run `python3 "$project/bin/scdna-status"` in the launch directory from a second terminal. See the [restart guide](docs/recovery.md) before resuming a failed run.

## Documentation

| Topic | Guide |
| --- | --- |
| Workflow steps, inputs and outputs | [GitHub wiki](https://github.com/zlskidmore/scDNA-phylogeny/wiki) |
| Run the full workflow | [WashU setup](docs/full.md) · [Example samplesheet](docs/samplesheet.example.csv) |
| Monitor a run | [Read-only status command](docs/full.md#monitor-a-run) |
| Resume a run or reuse saved calls | [Restart and recovery](docs/recovery.md) |
| Run individual stages | [Germline and Conbase](docs/upstream.md) · [Single-cell calling, consensus and Sequoia](docs/downstream.md) |
| Software versions | [Tools and analysis settings](https://github.com/zlskidmore/scDNA-phylogeny/wiki/Analysis-Methods#software-versions) |
| Validation status | [Validation scope](docs/downstream.md#validation-boundary) |

Keep donor data, samplesheets and run configurations outside version control.
