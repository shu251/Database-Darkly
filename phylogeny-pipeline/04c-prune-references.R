# 04c: remove unstable references from the finished reference trees and the trimmed
# alignment, so that step 05 places ASVs on a tree without them.
#
# Why prune instead of rerunning 02-04: a reference whose position changes between
# searches (a long, wandering branch) can pull ASVs from unrelated groups onto it.
# Dropping it from the finished tree removes that risk without another multi-day tree
# search. The cost: the tree was inferred with the reference present, so the remaining
# topology is not exactly the ML tree for the reduced set. Step 05 re-fits branch
# lengths and model parameters on the pruned tree (raxml-ng --evaluate), so lengths
# around the removed tip are re-estimated. See PROTOCOL.md, section 6.
#
# Input
#   prune-references.tsv (in this folder), tab-separated, no header:
#     1. reference ID (tree tip label / FASTA header)
#     2. lineage, for the reader
#     3. reason it was pruned
#   Edit that file, not this script, to change which references are removed.
#
# Output (originals are never changed; each pruned file sits next to its source)
#   04-tree/reference-pruned.treefile          chosen tree; step 05 places on this
#   04-tree/reference-support-pruned.treefile  same tree with unconstrained SH-aLRT, for reporting
#   04-tree/search-N/reference-pruned.treefile every search, for placing on the top 2 later
#   03-alignment/reference-trimmed-pruned.fasta reference alignment step 05 adds ASVs to
#
# Usage (on Grace; a few seconds, fine on a login node), from phylogeny-pipeline/:
#   module load GCC/13.3.0 OpenMPI/5.0.3 R-bundle-CRAN/2024.11
#   Rscript 04c-prune-references.R
# Rerun it whenever 04/04b are rerun or prune-references.tsv changes. It overwrites
# its own outputs.

suppressPackageStartupMessages(library(ape))

# Same output folder as config.sh (WORKDIR); change both together. TEST_WORKDIR is
# only set by smoke-test.slurm, as in config.sh.
WORKDIR  <- Sys.getenv("TEST_WORKDIR",
                       "/scratch/group/hu-lab/deepsea-18S-merged-outputs/phylo-placement")
TREE_DIR <- file.path(WORKDIR, "04-tree")
ALN_DIR  <- file.path(WORKDIR, "03-alignment")
PRUNE_FILE <- "prune-references.tsv"

if (!file.exists(PRUNE_FILE)) stop("run from phylogeny-pipeline/: ", PRUNE_FILE, " not found")
prune <- read.delim(PRUNE_FILE, header = FALSE, col.names = c("id", "lineage", "reason"),
                    colClasses = "character", comment.char = "#")
cat("References to prune:", nrow(prune), "\n")
for (i in seq_len(nrow(prune))) cat("  ", prune$id[i], " ", prune$lineage[i], "\n", sep = "")

# --- Trees -----------------------------------------------------------------------
# drop.tip() removes the tip and merges the two branches left on either side of it,
# so the tree stays strictly bifurcating. Node labels (SH-aLRT on the support tree)
# are kept on the nodes that remain.
prune_tree <- function(src, dst) {
  t <- read.tree(src)
  missing <- setdiff(prune$id, t$tip.label)
  # A missing ID means the list and the tree are out of step (e.g. a new reference set);
  # stop rather than write a tree that silently still holds a wandering reference.
  if (length(missing) > 0) stop(src, " lacks ", paste(missing, collapse = ", "))
  p <- drop.tip(t, prune$id)
  write.tree(p, dst)
  cat(sprintf("  %s: %d -> %d tips\n", dst, Ntip(t), Ntip(p)))
  p
}

cat("Trees\n")
chosen <- prune_tree(file.path(TREE_DIR, "reference.treefile"),
                     file.path(TREE_DIR, "reference-pruned.treefile"))
invisible(prune_tree(file.path(TREE_DIR, "reference-support.treefile"),
                     file.path(TREE_DIR, "reference-support-pruned.treefile")))
for (d in sort(Sys.glob(file.path(TREE_DIR, "search-*")))) {
  f <- file.path(d, "reference.treefile")
  if (file.exists(f)) invisible(prune_tree(f, file.path(d, "reference-pruned.treefile")))
}

# --- Alignment ---------------------------------------------------------------------
# Read as text, not with read.FASTA(), so every kept record is written back byte for
# byte (same case, same wrapping, same gap characters). Columns are not touched: an
# all-gap column left by the removed reference is harmless to raxml-ng and EPA-ng.
cat("Alignment\n")
aln_in  <- file.path(ALN_DIR, "reference-trimmed.fasta")
aln_out <- file.path(ALN_DIR, "reference-trimmed-pruned.fasta")
lines <- readLines(aln_in)
is_head <- startsWith(lines, ">")
ids <- sub("^>(\\S+).*", "\\1", lines[is_head])
record <- cumsum(is_head)                       # record number of every line
drop <- which(ids %in% prune$id)
if (length(drop) != nrow(prune)) stop(aln_in, " holds ", length(drop), " of ", nrow(prune), " references to prune")
writeLines(lines[!(record %in% drop)], aln_out)
cat(sprintf("  %s: %d -> %d sequences\n", aln_out, length(ids), length(ids) - length(drop)))

# --- Check -----------------------------------------------------------------------------
# Step 05 needs the tree and the alignment to hold exactly the same references.
kept <- setdiff(ids, prune$id)
if (!setequal(kept, chosen$tip.label)) stop("pruned tree and pruned alignment hold different references")
cat("Pruned tree and alignment match:", length(kept), "references\n")
