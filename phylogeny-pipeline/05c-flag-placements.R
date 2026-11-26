# 05c: flag ASVs whose placement should not be trusted, on each tree placed on by 05b,
# and write one table that lines up every ASV across those trees.
#
# Why: reviewing 05b (2026-11-23) showed that ASVs which match no reference well are
# not spread at random. EPA-ng attaches them to the longest branches, mostly
# Amoebozoa (Myxogastria), Excavata and the root, with very long pendant branches.
# Without flags they inflate those groups and dominate the differences between trees
# (1,479 of the 2,986 ASVs whose supergroup differs between searches are assigned to
# Amoebozoa on at least one tree). See PROTOCOL.md, section 7.
#
# Flags, checked in this order (the first that applies is reported):
#   artifact      the ASV sequence holds Illumina adapter sequence (Nextera or
#                 TruSeq). Adapter read-through, often with long poly-G/poly-C runs.
#                 It does not depend on the tree. Some of these still place well,
#                 because a real insert sits between the adapters, but the
#                 sequence is not a clean amplicon, so it is reported separately.
#   long_pendant  the pendant length of the best placement (highest LWR) is above
#                 MAX_PENDANT substitutions/site: the ASV is far from every
#                 reference at its best spot. On search 1 these ASVs are 50-70%
#                 identical to their closest reference (VSEARCH, 2026-11-23).
#                 Possibly novel, chimeric or non-18S; their placement is not used.
#   ok            neither of the above.
# Uncertainty among the ok ASVs (spread over branches) is kept as numbers, not a
# flag: top_lwr and edpl.
#
# Input (05-placement/, from 05a and 05b)
#   asvs-screened.fasta                ASV sequences as placed (before alignment)
#   search-N/epa/epa_result.jplace     all placements
#   search-N/gappa/per_query.tsv       per-ASV taxonomy (gappa assign --best-hit)
#   search-N/gappa/edpl_list.csv       EDPL per ASV
#
# Output (05-placement/)
#   search-N/placement-flags.tsv   one row per ASV for that tree:
#     asv, flag, n_placements, top_lwr, pendant, edpl, taxopath
#   placement-flags-all.tsv        one row per ASV, every tree side by side:
#     asv, flag_N and taxopath_N for each search, and ok_all (TRUE if ok on every
#     tree). The across-tree comparison uses only the rows with ok_all TRUE.
#
# Usage (a minute or so; fine on a login node), from phylogeny-pipeline/:
#   module load GCC/13.3.0 OpenMPI/5.0.3 R-bundle-CRAN/2024.11
#   Rscript 05c-flag-placements.R
# Rerun it whenever 05a or 05b is rerun. It overwrites its own outputs.

suppressPackageStartupMessages(library(jsonlite))

# Same output folder as config.sh (WORKDIR); change both together. TEST_WORKDIR is
# only set by smoke-test.slurm, as in config.sh.
WORKDIR   <- Sys.getenv("TEST_WORKDIR",
                        "/scratch/group/hu-lab/deepsea-18S-merged-outputs/phylo-placement")
PLACE_DIR <- file.path(WORKDIR, "05-placement")

# The searches 05b placed on (its --array). Change both together.
SEARCHES <- 1:4

# Pendant length (substitutions/site) above which a placement is not used. On search 1
# the median pendant is 0.105 and 1,946 of 26,888 ASVs exceed 1.
MAX_PENDANT <- 1

# Illumina adapter cores: Nextera (both orientations) and TruSeq (both orientations).
# None of these occurs in 18S. Homopolymer runs were tested as a second rule but add
# nothing: 2 ASVs have a run of 12 or more bases and no adapter, and both place well.
ADAPTERS <- c("CTGTCTCTTATACACATCT", "AGATGTGTATAAGAGACAG",
              "AGATCGGAAGAGC", "GCTCTTCCGATCT")

# --- ASV sequences: artifact flag (the same on every tree) ---------------------------

read_fasta <- function(path) {
  lines <- readLines(path)
  is_head <- startsWith(lines, ">")
  ids <- sub("^>(\\S+).*", "\\1", lines[is_head])
  # Join each record's sequence lines, whatever the line width
  seqs <- vapply(split(lines[!is_head], cumsum(is_head)[!is_head]),
                 paste, character(1), collapse = "")
  setNames(toupper(seqs), ids)
}

asv_seq <- read_fasta(file.path(PLACE_DIR, "asvs-screened.fasta"))
artifact <- grepl(paste(ADAPTERS, collapse = "|"), asv_seq)
names(artifact) <- names(asv_seq)
cat("ASVs with adapter sequence:", sum(artifact), "of", length(artifact), "\n")

# --- Per tree --------------------------------------------------------------------------

# Best placement of each ASV from the jplace. Columns are looked up by name in
# "fields" rather than assumed, since jplace writers order them differently.
best_placements <- function(jplace_path) {
  jp <- fromJSON(jplace_path, simplifyVector = FALSE)
  f <- unlist(jp$fields)
  i_lwr <- match("like_weight_ratio", f)
  i_pend <- match("pendant_length", f)
  rows <- lapply(jp$placements, function(pl) {
    p <- matrix(unlist(pl$p), ncol = length(f), byrow = TRUE)
    b <- which.max(p[, i_lwr])
    # EPA-ng writes one name per placement record ("n"); gappa merges identical
    # queries as "nm". Handle both.
    nm <- if (!is.null(pl$n)) unlist(pl$n) else vapply(pl$nm, function(x) x[[1]], "")
    data.frame(asv = nm, n_placements = nrow(p),
               top_lwr = p[b, i_lwr], pendant = p[b, i_pend])
  })
  do.call(rbind, rows)
}

per_tree <- list()
for (n in SEARCHES) {
  dir <- file.path(PLACE_DIR, paste0("search-", n))
  bp <- best_placements(file.path(dir, "epa", "epa_result.jplace"))

  edpl <- read.csv(file.path(dir, "gappa", "edpl_list.csv"))
  bp$edpl <- edpl$EDPL[match(bp$asv, edpl$Pquery)]

  # per_query.tsv from --best-hit has one row per ASV
  pq <- read.delim(file.path(dir, "gappa", "per_query.tsv"), quote = "")
  bp$taxopath <- pq$taxopath[match(bp$asv, pq$name)]

  stopifnot(!anyNA(bp$taxopath), !anyNA(bp$edpl), all(bp$asv %in% names(artifact)))

  bp$flag <- ifelse(artifact[bp$asv], "artifact",
             ifelse(bp$pendant > MAX_PENDANT, "long_pendant", "ok"))
  bp <- bp[, c("asv", "flag", "n_placements", "top_lwr", "pendant", "edpl", "taxopath")]
  write.table(bp, file.path(dir, "placement-flags.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  cat(sprintf("search %d: %s\n", n,
              paste(names(table(bp$flag)), table(bp$flag), sep = " ", collapse = ", ")))
  per_tree[[as.character(n)]] <- bp
}

# --- All trees side by side ------------------------------------------------------------

# Every tree placed the same query set (05a ran once); stop if not
asvs <- per_tree[[1]]$asv
for (bp in per_tree) stopifnot(setequal(bp$asv, asvs))

all_trees <- data.frame(asv = asvs)
for (n in names(per_tree)) {
  bp <- per_tree[[n]][match(asvs, per_tree[[n]]$asv), ]
  all_trees[[paste0("flag_", n)]] <- bp$flag
  all_trees[[paste0("taxopath_", n)]] <- bp$taxopath
}
flag_cols <- grep("^flag_", names(all_trees))
all_trees$ok_all <- apply(all_trees[, flag_cols, drop = FALSE] == "ok", 1, all)
write.table(all_trees, file.path(PLACE_DIR, "placement-flags-all.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("ok on every tree:", sum(all_trees$ok_all), "of", nrow(all_trees), "\n")
cat("Done\n")
