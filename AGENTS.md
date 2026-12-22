# Working on scDNA-phylogeny

## Version 1 objectives

- Reproduce the historical analysis, including its tool versions, thresholds, site selection and output conventions. Document and validate any necessary differences.
- Use Nextflow to coordinate restartable steps. Preserve completed work and verify recovery with `-resume`, including nested SCAN2 jobs.
- Keep all analysis code in this repository or versioned Docker images. Require no private WashU script directories or personal software installations.
- Run on WashU and support other LSF sites through configuration. Keep site settings separate from analytical logic.
- Validate against historical intermediates and final results before changing methods. Keep native SCAN2 as the default. Defer cloud support, optimization and unrelated redesign.

## Collaboration

- For every commit Codex helps create, keep the user's Git identity as author and include the trailer `Co-authored-by: Codex <noreply@openai.com>` exactly once after a blank line at the end of the commit message.
- Treat this as a Nextflow learning project. Discuss architecture before writing code.
- Implement one process at a time. Explain new concepts briefly and trace how the input reaches the task and where the output goes.
- Work with one donor at a time. Compare each new stage against its historical counterpart before proceeding.
- Keep examples small. Introduce a subworkflow when there are related processes to connect.

## Implementation

- Use Nextflow DSL2 with one process per module under the relevant analysis directory. Keep orchestration in main.nf and reusable helper scripts in bin/.
- Target Nextflow 26.10.9 with the strict parser. Run `nextflow lint .` and use `--entry` for named analyses. Keep the dispatcher and examples in sync.
- Target WashU LSF first. Keep queue, container runtime and cluster settings in conf/washu.config. Pin software versions and declare file inputs and outputs explicitly.
- Let Nextflow submit ordinary tasks. Review SCAN2 separately because its current Snakemake workflow submits LSF jobs internally.
- Avoid hardcoded donor IDs and institutional paths in tracked files. Defer cloud profiles until needed.

## Reproducibility and privacy

- Once the port is complete, validate it end to end against a previously analyzed sample before making improvements. Compare intermediate records and final results with the original run and investigate discrepancies. Smoke tests alone do not establish equivalence.

- Preserve the original scripts, documents and existing results. Write new outputs separately. Check job status before considering reruns.
- For Conbase, identify cell columns by the :DP suffix and verify the stripped IDs against the cell list. Preserve the original passing states. Compare the header and sorted rows, including duplicates, against the same donor’s reference. Label synthetic checks as smoke tests.
- Preserve missing coverage separately from observed reference support. Keep OR consensus, historical presence and Sequoia depth matrices distinct. Resolve HC4K selection before building phylogeny inputs.
- Review staged changes for identifiers, private paths, credentials and data before committing. Keep private reference copies out of Git.
