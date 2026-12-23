#!/usr/bin/env Rscript
# Historical exact-pattern assignment on the MPBoot tree, separate from treemut.
library(ape)
library(data.table)
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)
tree <- read.tree(args[1])
out <- args[4]
historical <- as.logical(args[5])
sources <- c("bulk", "hc", "conbase", "scan2")
paths <- c(args[2], file.path(args[3], sources[-1], "var_presence.tsv"))
site <- c("CHROM", "POS", "REF", "ALT")

ancestor <- which(tree$tip.label %in% c("Ancestral", "MRCA"))
if (length(ancestor) != 1 || anyDuplicated(tree$tip.label))
    stop("Expected unique tips and one Ancestral or MRCA outgroup")
tree <- root(tree, outgroup = ancestor, resolve.root = TRUE)
tips <- tree$tip.label
cells <- tips[-ancestor]

# Each edge defines one clade. Index by the sorted tip numbers so that
# hyphens in a cell ID cannot be mistaken for separators between cells.
members <- as.list(seq_along(tips))
for (i in postorder(tree)) {
    parent <- tree$edge[i, 1]
    child <- tree$edge[i, 2]
    if (length(members) < parent) length(members) <- parent
    members[[parent]] <- c(members[[parent]], members[[child]])
}
nodes <- setdiff(tree$edge[, 2], ancestor)
groups <- lapply(members[nodes], sort)
key <- function(ids) paste(ids, collapse = ",")
patterns <- vapply(groups, key, character(1))
branches <- data.table(
    branch = paste0("node_", nodes),
    cells = vapply(groups, function(ids) key(tips[ids]), character(1))
)
if (anyDuplicated(patterns)) stop("Ambiguous clades in tree")

assign_source <- function(path, source) {
    x <- fread(path, sep = "\t", colClasses = "character", na.strings = NULL, check.names = FALSE)
    if (anyDuplicated(names(x)) || !all(site %in% names(x)))
        stop("Invalid presence header for ", source)
    columns <- which(!names(x) %in% site)
    labels <- names(x)[columns]
    if (historical)
        labels <- sub("^(.*[-_])?((sc|hsc|mpp)_[0-9]+)(\\..*)?$", "\\2", labels)
    if (anyDuplicated(labels) || !setequal(labels, cells))
        stop("Tree and ", source, " cell IDs differ. Missing: ", key(setdiff(cells, labels)),
             " Extra: ", key(setdiff(labels, cells)))
    values <- as.matrix(x[, columns[match(cells, labels)], with = FALSE])
    if (!all(values %in% c("-1", "0", "1"))) stop("Invalid presence code for ", source)
    # Missing coverage is neither presence nor evidence of absence.
    covered <- which(rowSums(values == "-1") == 0)
    ids <- which(tips != tips[ancestor])
    observed <- vapply(covered, function(i) key(ids[values[i, ] == "1"]), character(1))
    hits <- match(observed, patterns)
    result <- x[covered, ..site]
    result[, branch := branches$branch[hits]]
    result[, caller := rep(source, .N)]
    result[!is.na(branch)]
}

calls <- rbindlist(Map(assign_source, paths, sources))
distinct <- unique(calls[, c("branch", site), with = FALSE])
for (source in sources)
    branches[[source]] <- tabulate(match(calls[caller == source, branch], branches$branch), nrow(branches))
branches$all <- rowSums(branches[, ..sources])
branches$all_dedup <- tabulate(match(distinct$branch, branches$branch), nrow(branches))

dir.create(file.path(out, "merged_per_clade_or_tip"), recursive = TRUE)
write_tsv <- function(x, name) fwrite(x, file.path(out, name), sep = "\t", quote = FALSE)
write_tsv(branches, "clade_and_tips_counts.all_dedup.tsv")
write_tsv(calls, "variants_by_source.tsv")
write_tsv(unique(distinct[, ..site]), "merged.uniq.refalt.list")
for (id in branches$branch)
    write_tsv(distinct[branch == id, ..site],
              file.path("merged_per_clade_or_tip", paste0(id, ".merged.uniq.refalt.list")))
