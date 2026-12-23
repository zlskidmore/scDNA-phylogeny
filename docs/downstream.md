# Downstream workflows

On WashU, start each independent run in a fresh directory on shared storage. Keep donor parameters and manifests private. Mount both the logical and physical paths to the project, inputs, reference resources, work directory and outputs. Use the [WashU environment setup](full.md#launch). Supply one donor per run.

Use a private JSON parameter file for repeated runs. Its keys are the parameter names below without leading dashes. Give file inputs absolute paths. For example, after setting `project` to the checkout on WashU, run

```bash
nextflow run "$project/main.nf" -profile washu --entry CHECKPOINTS \
    -params-file /path/to/private.json -with-trace -ansi-log false
```

Keep the run directory and Nextflow cache for restart. Use the same entry point and inputs with `-resume` after checking the previous driver and LSF jobs are no longer active.

## Historical checkpoint replay

- `REPLAY_CALLERS` requires `donor_id`, `conbase_json`, `subtracted_vcf`, `rescued_muts` and `scan2_counts`. It regenerates normalized calls and OR consensus. If VCF sample names differ from cell IDs, provide `--samplesheet` with donor_id, cell_id and sample_id. Replay only reads the identifiers. Without a sheet, the VCF names must match the Conbase and SCAN2 cells, allowing historical name normalization when `historical_cell_names` is enabled. Ambiguous or inconsistent cell sets stop replay.
- `CONSENSUS` alone accepts `conbase_calls`, `hc_calls` and `scan2_calls` as normalized long TSVs plus `donor_id`. Check that the same cell namespace and genome build are used. Each distinct passing CHROM/POS/REF/ALT/CELL tuple contributes once.
- `CHECKPOINTS` runs both `REPLAY_CALLERS` and `SEQUOIA`. Include the inputs for both workflows. Neither the OR table nor the wide presence table is an input to phylogeny.

## Single-cell HaplotypeCaller

`HAPLOTYPECALLER` takes `donor_id`, `samplesheet` and `fasta` with its adjacent FAI and dictionary. A reduced sheet supports a one-cell test. GATK 4.6.1.0 writes one GVCF and TBI per cell under `haplotypecaller/gvcf/`. The GVCF sample must equal the alignment sample_id, which defaults to cell_id. The default `--sc_hc_mode scatter` gathers complete sets of regions per cell and checks the gathered cell IDs. Use `--sc_hc_mode whole` for the [whole-genome comparison](full.md#single-cell-haplotypecaller). On WashU, scatter tasks start with two CPUs, 20 GB and a 16 GB heap. Whole-genome tasks start with four CPUs, 32 GB and a 24 GB heap using GATK’s default PairHMM threading. Both modes use local scratch and a 48-hour limit. See [recovery](recovery.md) for memory retries.

Supply the original unfiltered `normal_vcf` to continue through joint genotyping for at least two cells. To reuse indexed GVCFs, use `HC_JOINT` with `gvcf_dir`, `samplesheet` (or `cell_names` with one ID per line when alignment and cell IDs agree), `donor_id`, `normal_vcf` and `fasta`. Each filename must be `<cell_id>.hc.g.vcf.gz`. This route checks the embedded sample ID before combining.

Five single-cell quality filters precede PASS selection. Subtraction uses positional overlap, including a different alternate at the same position. `HC_P21` resumes from `subtracted_vcf` and `donor_id`. P21 excludes multiallelic sites and homozygous alternate calls and requires QD ≥ 6, GQ ≥ 30, DP ≥ 6 and ≥ 3 alternate reads in at least two qualifying cells. The final table retains chr1–22, X and Y.

### HC master-table candidates

`JOINT_HC` branches at the normal-subtracted PASS SNP VCF. Consensus still counts only passing cell calls. For the master table, `HC_CANDIDATE_SITES` retains primary biallelic SNPs with QD ≥ 6 and at least two heterozygous cells meeting DP ≥ 6, alternate depth ≥ 3 and GQ ≥ 30. At retained sites, `ncells` counts every heterozygous cell meeting the depth thresholds, including low or missing GQ.

To run just this branch with an existing normal-subtracted VCF, use

```bash
nextflow run "$project/main.nf" --entry HC_CANDIDATES -profile washu \
    --donor_id example --subtracted_vcf /path/to/subtracted.vcf.gz
```

Under `haplotypecaller/master_table/`, the file `<donor>.hc_candidates.tsv` contains CHROM, POS, REF, ALT and ncells. The matching `<donor>.hc_sites.tsv` contains the four site columns for recounting. Replaying the archived filtered candidate VCF reproduced all 21,121 historical site keys and counts. This checks counting on retained sites. Selection from a new upstream call set needs separate validation.

### Bulk tumor and normal counts

Use the four-column candidate site list before MT9 selection. Run in a separate directory per donor.

```bash
nextflow run "$project/main.nf" -profile washu --entry HC_BULK_COUNTS \
    --donor_id example --hc_sites /path/to/example.hc_sites.tsv \
    --normal_bam /path/to/normal.bam --tumor_bam /path/to/tumor.bam \
    --fasta /path/to/reference.fa -with-trace
```

For CRAM, replace `--normal_bam` with `--cram` or `--tumor_bam` with `--tumor_cram`. Supply adjacent `.bam.bai` or `.cram.crai` indexes, FASTA and `.fai`, plus the reference dictionary for CRAM conversion. The role comes from the input parameter. Verify you selected the intended tumor and matched normal.

`COUNT_SITES` runs bam-readcount with `-w1` once per alignment. The historical bulk targets use one-based CHROM/POS/POS. Single-cell recount retains its existing BED convention. The files `counts/hc_bulk/tumor.counts` and `counts/hc_bulk/normal.counts` contain CHROM, POS, cov, A, C, T, G and N. Zero-filled missing positions follow observed positions within each chromosome. Join the tables by CHROM and POS because row order can differ. VAF calculation and MT9 selection are separate steps.

The historical interval list and both count tables matched byte for byte when regenerated from the original candidate list and archived bam-readcount files. Recounting the original alignments still needs validation.

### HC master table

`FULL` builds the table automatically when supplied with a tumor alignment. To reuse saved candidates and counts without recalling or recounting variants, run

```bash
nextflow run "$project/main.nf" -profile washu --entry HC_MASTER_TABLE \
    --donor_id example --hc_candidates /path/to/example.hc_candidates.tsv \
    --tumor_counts /path/to/tumor.counts --normal_counts /path/to/normal.counts
```

Use the five-column candidate table and two count tables from the same donor. The process joins on CHROM and POS, rejects missing or duplicate count records and preserves all candidate sites. It calculates each VAF as the ALT base count divided by coverage, using -0.1 for zero coverage. Output is `haplotypecaller/master_table/<donor>.hc_master_table.tsv` under the output directory. The table retains the original 19 fields and sorts chromosome and position as text. It omits the original R row numbers and uses tabs.

Historical replay from the archived filtered HC VCF and both bulk bam-readcount files matched all 21,121 ordered rows across 19 fields within an absolute VAF tolerance of 1e-14. This checks the transformations downstream of those inputs. MT9 selection is separate.

### HC MT9

Run on the workflow's 19-column master TSV. Set the four inclusive maxima for this analysis. Depths are positive integers and VAFs are fractions from 0 to 1. There are no default thresholds.

```bash
nextflow run "$project/main.nf" -profile washu --entry HC_MT9 \
    --donor_id "$donor" --hc_master_table "$master" \
    --hc_mt9_blacklist "$blacklist" \
    --hc_mt9_max_tumor_depth "$tumor_depth" --hc_mt9_max_normal_depth "$normal_depth" \
    --hc_mt9_max_tumor_vaf "$tumor_vaf" --hc_mt9_max_normal_vaf "$normal_vaf"
```

Use the [hg38 v2 blacklist](https://github.com/Boyle-Lab/Blacklist/blob/master/lists/hg38-blacklist.v2.bed.gz) as plain or gzipped BED with matching chromosome names. The process excludes blacklisted positions, positions immediately following any master-table position on the same chromosome, zero coverage in either bulk sample and sites with A, C, G and T all observed in both samples. Output `haplotypecaller/master_table/<donor>.hc_mt9.clean.tsv` preserves row order and uses the historical dotted column names.

The reconstructed rules reproduced 85,968 retained rows across six archived analyses using each retained table's observed maxima. The original threshold calculation remains unknown. Record the chosen values per analysis and avoid rounding historical maxima.

### HC normal annotation

```bash
nextflow run "$project/main.nf" -profile washu --entry HC_NORMAL_ANNOTATION \
    --donor_id "$donor" --hc_mt9 "$mt9" --normal_bam "$normal" --fasta "$fasta"
```

Use the clean 19-column MT9 TSV and an indexed normal BAM, or replace `--normal_bam` with `--cram` for an indexed CRAM. The workflow recounts one-based MT9 sites with bam-readcount -w1 and reads allele mapping qualities from the raw BRC. A pysam pileup supplies coverage, counts, mean mapping qualities and proper-pair fractions. Missing allele statistics stay blank. The output is `haplotypecaller/master_table/<donor>.hc_mt9.clean_with_normal_stats.tsv`.

The two BRC mapping-quality fields matched all 5,148 archived rows. A synthetic BAM exercised the full annotation entry. Historical pileup fields still need a replay from the original BAM.

**HC4K is a separate selection.** `HC4K` accepts a normal-annotated MT9 table as `hc_annotated` and a `donor_id`. It applies N.cov > 14 and N.VAF < 0.1. Where alt_count is nonzero the absolute BRC mapping-quality difference must be < 5 and alt_ppairs > 0.9. This reproduced 4,469 sites from 5,148 annotated candidates. `FULL` always generates the annotation and selects HC4K sites. Never substitute the entire P21 result.

## SCAN2

The `SCAN2_MASTER` entry point runs raw calling. Both profiles use the same pinned SCAN2 image and Snakemake rules, including GATK4 joint calling at minimum mapping qualities 1 and 60, Eagle phasing and the historical hg38 intervals. Only the scheduling changes. Keep a separate work and output directory for each donor and backend. Check for existing masters and child jobs before restarting.

Supply `donor_id`, `samplesheet`, `normal_bam` or `cram`, `fasta` and `scan2_resources`. Use distinct BAM basenames without spaces and supply `sample_id` when the read group SM differs from `cell_id`. The resource directory needs `common_all_20180418.vcf` and its `.idx`, `eagle_1000g_panel/`, `genetic_map_hg38_withX.txt.gz` and `all_sequences.6Mbp.bed`.

**WashU** uses `-profile washu` for `FULL` and `SCAN2_MASTER`. Keep the shared Docker mounts and host networking/IPC described in [the run instructions](full.md#launch). The parent requests 4 CPUs and Snakemake allows 100 child jobs by default. See [WashU scheduling](full.md#washu-scheduling) for overrides. The WashU profile overrides only the Snakemake `pregenotype` rule to request 64,000 MB per cell. Its `--set-resources` value feeds the existing LSF memory request and placement constraint.

**Local Docker** runs Snakemake inside one Linux AMD64 container without LSF. Use a dedicated machine with enough memory and disk for the full analysis. The local CPU budget defaults to four and is independent of the WashU job limit. It does not impose a memory limit. This profile covers the standalone SCAN2 entry points only. The integrated `FULL` workflow still uses WashU.

```bash
nextflow run "$project/main.nf" --entry SCAN2_MASTER -profile scan2_docker \
    -params-file scan2.json --scan2_local_cpus 4
```

After successful completion, use the same profile and run `SCAN2` with `scan2_objects` pointing to `<outdir>/scan2/analysis/call_mutations/`, `cell_names` pointing to `<outdir>/scan2/object_names.txt` and `donor_id`. Existing runs can start at `rescued_muts` instead. The rescue target FDR is 0.01. Primary SNVs with pass or rescue set are retained. Provide `scan2_counts` for saved counts or `samplesheet` plus `fasta` for a new recount. Without either, this stops at the site list. SCAN2 normalization uses coverage ≥ 6 and alternate depth ≥ 3. The two scheduling modes were checked with mock commands. Real local SCAN2 execution and agreement with historical calls still need validation. Processing existing rescued calls with real counts was tested on WashU.

### Optional Nextflow GATK scatter and gather

Keep `--scan2_gatk native` (default) for historical reproduction. `SCAN2_MASTER` and `FULL` accept `--scan2_gatk nextflow` for an experimental handoff. The latter option applies only when generating fresh SCAN2 objects. Use a separate launch and output directory for each validation run. Changing the workflow can invalidate existing task hashes.

First run one interval on the historical alignments. Use the same FASTA, dbSNP, interval BED, samplesheet and indexed normal as the native run. Set `normal_sample` to the normal BAM's SM if it differs from `<donor_id>_normal`. Keep the existing WashU shared mounts. The following entry point stops after gathering, without launching Snakemake.

```bash
nextflow run "$project/main.nf" -profile washu --entry SCAN2_GATK \
    -params-file "$run_config" --scan2_chunk 1 --outdir check-scan2 -with-trace
```

The chunk number is the one-based non-comment row in `all_sequences.6Mbp.bed`. Its zero-based half-open coordinates become a one-based inclusive interval. The first historical interval is chr1:1-6000000. Compare both MQ1 and MQ60 outputs under `check-scan2/scan2/validation/chunk1/` with the original shard records or the corresponding records from the native gathered VCFs. Check the sample header, chromosome, position, alleles, quality, filters, INFO, FORMAT and genotypes. Account for run-specific metadata and boundary-spanning records. Do not use a single interval for downstream analysis.

Omit `--scan2_chunk` to run every BED row. The historical BED gives 982 HaplotypeCaller tasks and two GatherVcfs tasks. Both passes include the normal and every single cell in sample-ID order. Each uses the pinned SCAN2 image, the original soft-clip exclusion, dbSNP and direct multisample calling. Gathering requires all expected chunks in numeric order. The published files are `scan2/gatk/hc_raw.mmq{1,60}.vcf` and their `.idx` files. Keep the work directory for resume and allow disk space for shards, gathered VCFs and published copies. Nextflow schedules these tasks independently of the nested `scan2_joblimit`.

After full VCF comparison, run `SCAN2_MASTER` with `--scan2_gatk nextflow` to validate the handoff. Changing entry points may recompute tasks. The master uses its own task-local copy of the SCAN2 rules with the two GATK producers disabled. Both VCFs and indexes must be present. Use Nextflow trace data for those stages instead of Snakemake benchmarks. DepthOfCoverage, phasing, modeling, mutation calling and rescue remain native. Check that the Snakemake job list omits `gatk_scatter` and `gatk_gather`, then compare per-cell calls and rescued variants to the historical analysis before considering a default change.

## Recount, depth matrices and Sequoia

1. `RECOUNT` takes `donor_id`, `samplesheet`, `fasta` with .fai and one or more of `conbase_sites`, `hc4k_sites`, `scan2_sites`. Each is a tab-separated CHROM, POS, REF, ALT table with a header and one-based positions. Use the historical Conbase-het, HC4K and rescued SCAN2 lists for replication. Each site list is converted into zero-based BED intervals for bam-readcount and one-based positions for the count tables. Two recount jobs may run concurrently. Outputs are under `counts/{conbase,hc4k,scan2}`.
2. `MATRICES` requires `donor_id`, all three site tables, the corresponding directories `conbase_counts`, `hc4k_counts`, `scan2_counts`, and any inputs needed for the [phylogeny mode](full.md#bulk-sites-and-tree-reconstruction). For `allcallers` (default), provide `--bulk_sites` and `--bulk_counts` (the single-cell counts in `counts/bulk/`). For `singlecell`, no bulk inputs are needed. For `exclude_bulk`, supply `bulk_nr` and `bulk_nv` with CHROM, POS, REF, ALT columns for exclusion. Each count directory should contain exactly one .counts per cell with columns CHROM, POS, cov, A, C, T, G, N. Use the same cells in every directory. With `historical_cell_names` enabled, historical filenames containing _sc_ followed by digits are reduced to sc_<number> for Sequoia. Missing coverage has NR=0 and NV=0. Reference support has positive NR and NV=0.
3. `SEQUOIA` accepts the same inputs as `MATRICES` or a precomputed pair of depth matrices as shown below.

## Run Sequoia from depth matrices

For local Docker, set `project` to the checkout directory and use Nextflow and an AMD64 runtime supporting AVX. The `sequoia_docker` profile covers Sequoia and its matrix preparation steps only. Use `-profile washu` instead for LSF.

```bash
nextflow run "$project/main.nf" --entry SEQUOIA -profile sequoia_docker \
    --donor_id example \
    --nr /path/to/allcallers_totaldepth.tsv \
    --nv /path/to/allcallers_variantdepth.tsv
```

Tree reconstruction uses only chromosomes 1–22, X and Y, with or without the `chr` prefix. This also applies to precomputed `--nr` and `--nv` matrices. The original files stay unchanged. No caller or bulk selection is repeated for precomputed matrices. Set `--phylogeny_mode` to match how they were built for correct output naming. Use matching tab-separated matrices with a header of cell IDs and rows beginning with a site ID such as `1_12345_A_G`. The site column has no header. Sequoia infers sex from mean depth, so the matrices need autosomal sites and sites on X or Y. Find filtered matrices, branch assignments, the MPBoot tree and PDFs under `results/sequoia/phylogeny/`.

Both profiles use the digest pinned in `nextflow.config` for [zlskidmore/sequoia:29a62df](https://github.com/zlskidmore/bio-containers/tree/main/sequoia). The image supplies R 4.5.3, the upstream script, treemut and MPBoot. The workflow sets `--min_cov=5`, `--germline_cutoff=1` and `--min_clonal_mut=20` to preserve the lab settings. The upstream default for the last option is 35. Remove the old `phylogeny_script`, `mpboot` and `r_libs` keys from private parameter files. No R module, local R library or THPC mount is needed for this step.

## Validation boundary

Nextflow 26.10.9 passed strict lint, synthetic local tests and a WashU `FULL` preview. These checks cover orchestration. A real end-to-end comparison on this version remains outstanding.

The historical 14-cell replay with the earlier WashU R environment reproduced the three caller tables, 94,211 OR calls, the 23,836-site NR/NV pair, 22,312 filtered sites and 18,452 branch assignments. Tree topology and branch lengths matched. Bootstrap labels varied. These checks started at saved caller and count checkpoints. New-donor MT9 generation, caller-specific site set selection and matched bulk exclusion data require separate provenance. These checks do not establish equivalence between scattered and whole-genome GVCFs or validate a fresh end-to-end run.

## Variant assignment

`FULL` runs this step by default. Regardless of `phylogeny_mode`, assignment evaluates bulk sites alongside HC4K, Conbase-het and rescued SCAN2 sites. Every source uses evidence from **single-cell reads**. Sequoia's own statistical branch assignments remain in `phylogeny/`.

Use the following synthetic example to rerun only assignment from an existing MPBoot Newick tree and three directories of `<cell_id>.counts` files. The tree needs a single `Ancestral` or `MRCA` outgroup and the same cells as the matrices. Use the original `historical_cell_names` setting. Preserve the counts in `work/` or use `--publish_intermediates true` on the original run.

```bash
nextflow run "$project/main.nf" -profile washu --entry VARIANT_ASSIGNMENT \
    --donor_id demo --tree demo_snv_for_MPBoot.fa.treefile \
    --hc4k_sites hc4k.tsv --hc4k_counts counts/hc4k \
    --conbase_sites conbase.tsv --conbase_counts counts/conbase \
    --scan2_sites scan2.tsv --scan2_counts counts/scan2 \
    --samplesheet cells.csv --fasta ref.fa --bulk_sites bulk.tsv --outdir replay
```

Each sites TSV has `CHROM POS REF ALT` columns separated by tabs. Provide a samplesheet with indexed single-cell BAMs, a reference FASTA with an adjacent `.fai`, and either `--bulk_sites` or `--bulk_vcf`. Only the bulk sites are recounted. A sites list takes priority over extracting PASS biallelic SNVs from the VCF.

A covered cell with at least one alternate read is present (1). Covered cells without alternate reads are absent (0). Missing coverage (-1) disqualifies that row. A row matches a branch only when the present cells are exactly its descendant tips, with all other cells absent. This includes individual tips and the common branch of all sampled cells.

Under `sequoia/variant_assignment/`:

| Output | Contents |
| --- | --- |
| `clade_and_tips_counts.all_dedup.tsv` | Branch IDs, descendant cells, counts by source, total rows and unique variants per branch |
| `variants_by_source.tsv` | Each matching variant with its branch ID and caller, including repeated observations |
| `merged_per_clade_or_tip/*.merged.uniq.refalt.list` | One deduplicated site list per branch or tip |
| `merged.uniq.refalt.list` | Unique assigned sites across the tree |

Deduplication uses chromosome, position, reference and alternate allele. Branch IDs are local to the rooted assignment tree. Compare branches by descendant cell membership across runs, since Sequoia's branch numbers can differ.
