# 05d: how robust is each ASV's taxonomic assignment to the choice of reference tree?
#
# Why: the AU test (04d) cannot tell searches 1-4 apart, although they differ at
# 23-27% of bipartitions. Search 1 is the tree results are reported on. An ASV's
# search-1 label is only as trustworthy as its agreement with the labels the same ASV
# gets on trees that fit the data equally well. See PROTOCOL.md, section 7.
#
# Only ASVs flagged ok on every tree (ok_all, from 05c-flag-placements.R) are
# compared. Artifact and long-pendant ASVs are reported by 05c, not here.
#
# Definitions
#   depth            number of ranks in a gappa taxopath (Eukaryota = 1, supergroup = 2)
#   robust label     the ranks all four trees agree on, from Eukaryota down
#                    (longest common prefix of the four taxopaths)
#   robust_depth     depth of the robust label
#   lost_depth       depth of the search-1 label minus robust_depth: how many of the
#                    reported ranks depend on the tree
# Report the robust label, not the search-1 label, wherever ranks below it are lost.
#
# Edge checks (each tree): where ASVs sit on the tree, from the best placement edge.
#   - The clade below each edge is named by the ranks its references share. "Below"
#     is taken with the tree rooted on Amorphea (root-outgroup.txt), as for gappa
#     assign, without rerooting the file: for an edge inside Amorphea the side inside
#     Amorphea, otherwise the side without Amorphea.
#   - Watched references (PROTOCOL.md, open items): ASVs on the terminal edge of
#     Nephroselmidaceae GU825178, Paravannella KF895375 and Malawimonadidae PP680531,
#     or on the edge just above it, and ASVs on the Foraminifera stem edge.
#
# Input (05-placement/)
#   placement-flags-all.tsv          from 05c
#   search-N/placement-flags.tsv     from 05c (pendant, top_lwr, edpl)
#   search-N/epa/epa_result.jplace   placement edges and the tree they refer to
#   placement-taxonomy.tsv, root-outgroup.txt   from 05a
#
# Output (05-placement/compare/)
#   assignment-robustness.tsv   one row per ok_all ASV: search-1 label, robust label,
#                               depths, and search-1 pendant / top_lwr / edpl
#   robustness-by-group.tsv     per search-1 group at depth 3: share of ASVs whose
#                               label is the same on all trees at depths 2-6
#   robustness-by-pendant.tsv   the same by search-1 pendant length bin
#   supergroup-moves.tsv        ASVs whose supergroup changes: search-1 supergroup
#                               against the supergroup on the other tree
#   edge-pileup-search-N.tsv    the 30 edges with the most ASVs, with clade name
#   watched-edges.tsv           ASV counts on the watched edges, each tree
#
# Usage (a couple of minutes; fine on a login node), from phylogeny-pipeline/:
#   module load GCC/13.3.0 OpenMPI/5.0.3 R-bundle-CRAN/2024.11
#   Rscript 05d-compare-assignments.R
# Rerun it whenever 05c is rerun. It overwrites its own outputs.

suppressPackageStartupMessages({
  library(jsonlite)
  library(ape)
})

# Same output folder as config.sh (WORKDIR); change both together.
WORKDIR   <- Sys.getenv("TEST_WORKDIR",
                        "/scratch/group/hu-lab/deepsea-18S-merged-outputs/phylo-placement")
PLACE_DIR <- file.path(WORKDIR, "05-placement")
OUT_DIR   <- file.path(PLACE_DIR, "compare")
dir.create(OUT_DIR, showWarnings = FALSE)

SEARCHES <- 1:4          # as in 05b --array and 05c
REPORTED <- "1"          # the tree results are reported on
DEPTHS   <- 2:6          # ranks summarized in the robustness tables
WATCHED  <- c(Nephroselmidaceae = "GU825178.1.1416_U",
              Paravannella      = "KF895375.1.2066_U",
              Malawimonadidae   = "PP680531.1.3998_U")
STEM_GROUP <- "Foraminifera"   # rank name in placement-taxonomy.tsv

split_path <- function(x) strsplit(x, ";", fixed = TRUE)

# Longest common prefix of a list of rank vectors
common_prefix <- function(paths) {
  n <- min(lengths(paths))
  k <- 0
  while (k < n && all(vapply(paths, `[`, "", k + 1) == paths[[1]][k + 1])) k <- k + 1
  paths[[1]][seq_len(k)]
}

# --- Assignment robustness -------------------------------------------------------------

all_trees <- read.delim(file.path(PLACE_DIR, "placement-flags-all.tsv"), quote = "")
ok <- all_trees[all_trees$ok_all, ]
cat("ASVs ok on every tree:", nrow(ok), "of", nrow(all_trees), "\n")

paths <- lapply(paste0("taxopath_", SEARCHES), function(col) split_path(ok[[col]]))
robust <- lapply(seq_len(nrow(ok)), function(i) common_prefix(lapply(paths, `[[`, i)))

flags1 <- read.delim(file.path(PLACE_DIR, paste0("search-", REPORTED), "placement-flags.tsv"),
                     quote = "")
f1 <- flags1[match(ok$asv, flags1$asv), ]
p1 <- paths[[match(REPORTED, SEARCHES)]]

rob <- data.frame(
  asv = ok$asv,
  taxopath_reported = ok[[paste0("taxopath_", REPORTED)]],
  robust_taxopath = vapply(robust, paste, "", collapse = ";"),
  depth_reported = lengths(p1),
  robust_depth = lengths(robust),
  pendant = f1$pendant, top_lwr = f1$top_lwr, edpl = f1$edpl
)
rob$lost_depth <- rob$depth_reported - rob$robust_depth
write.table(rob, file.path(OUT_DIR, "assignment-robustness.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Same on all trees at depth d: robust to depth d, or every tree stops above d with
# the same label (then nothing below it was claimed on any tree)
same_at <- function(d) rob$robust_depth >= d |
  (rob$robust_depth == rob$depth_reported & rob$depth_reported < d &
   vapply(seq_len(nrow(rob)), function(i) length(unique(lengths(lapply(paths, `[[`, i)))) == 1, TRUE))
same <- sapply(DEPTHS, same_at)
colnames(same) <- paste0("same_d", DEPTHS)

cat("Search-1 label fully robust (no rank lost):",
    sum(rob$lost_depth == 0), sprintf("(%.1f%%)\n", 100 * mean(rob$lost_depth == 0)))
for (d in DEPTHS) cat(sprintf("  same on all trees at depth %d: %.1f%%\n", d, 100 * mean(same[, paste0("same_d", d)])))

summarize_by <- function(group) {
  g <- split(seq_len(nrow(rob)), group)
  out <- data.frame(group = names(g), n = lengths(g))
  for (cn in colnames(same)) out[[cn]] <- round(vapply(g, function(i) mean(same[i, cn]), 0), 3)
  out$median_lost_depth <- vapply(g, function(i) median(rob$lost_depth[i]), 0)
  out[order(-out$n), ]
}

group3 <- vapply(p1, function(p) paste(p[2:min(3, length(p))], collapse = ";"), "")
group3[lengths(p1) < 2] <- "Eukaryota only"
by_group <- summarize_by(group3)
write.table(by_group, file.path(OUT_DIR, "robustness-by-group.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

pend_bin <- cut(rob$pendant, c(-Inf, 0.05, 0.1, 0.25, 0.5, 0.75, 1),
                labels = c("<=0.05", "0.05-0.1", "0.1-0.25", "0.25-0.5", "0.5-0.75", "0.75-1"))
by_pend <- summarize_by(pend_bin)
by_pend <- by_pend[match(levels(pend_bin), by_pend$group), ]
write.table(by_pend, file.path(OUT_DIR, "robustness-by-pendant.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Where do ASVs go when their supergroup changes?
sg <- function(p) if (length(p) >= 2) p[2] else "Eukaryota only"
moves <- do.call(rbind, lapply(setdiff(as.character(SEARCHES), REPORTED), function(n) {
  pn <- paths[[match(n, SEARCHES)]]
  a <- vapply(p1, sg, ""); b <- vapply(pn, sg, "")
  if (!any(a != b)) return(NULL)
  data.frame(search = n, from_reported = a[a != b], to = b[a != b])
}))
moves <- aggregate(list(n = rep(1, nrow(moves))), moves, sum)
moves <- moves[order(-moves$n), ]
write.table(moves, file.path(OUT_DIR, "supergroup-moves.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- Edge checks -------------------------------------------------------------------------

ref_tax <- read.delim(file.path(PLACE_DIR, "placement-taxonomy.tsv"), header = FALSE,
                      col.names = c("id", "taxopath"), quote = "")
ref_path <- setNames(split_path(ref_tax$taxopath), ref_tax$id)
amorphea <- readLines(file.path(PLACE_DIR, "root-outgroup.txt"))

# Read a jplace tree: ape cannot parse the {edge} labels, so move each one into the
# label of the node below the edge ("A:0.1{3}" -> "A@3:0.1", "):0.2{7}" -> ")@7:0.2").
# Returns the tree and, for every edge number, the tips on its "below" side.
read_jplace_tree <- function(tree_string) {
  nwk <- gsub(":([^:{}(),;]+)\\{(\\d+)\\}", "@\\2:\\1", tree_string)
  tr <- read.tree(text = nwk)
  tip_edge <- as.integer(sub(".*@", "", tr$tip.label))
  tr$tip.label <- sub("@\\d+$", "", tr$tip.label)
  node_edge <- suppressWarnings(as.integer(sub("^@", "", tr$node.label)))

  ntip <- Ntip(tr)
  parts <- prop.part(tr)                    # tips below each internal node
  is_amo <- tr$tip.label %in% amorphea
  below <- vector("list", max(c(tip_edge, node_edge), na.rm = TRUE) + 1)
  pick_side <- function(desc) {
    comp <- setdiff(seq_len(ntip), desc)
    if (all(is_amo[desc])) desc else if (all(is_amo[comp])) comp
    else if (!any(is_amo[desc])) desc else if (!any(is_amo[comp])) comp else NA
  }
  for (i in seq_len(ntip)) below[[tip_edge[i] + 1]] <- pick_side(i)
  for (j in seq_along(node_edge)) if (!is.na(node_edge[j]))
    below[[node_edge[j] + 1]] <- pick_side(parts[[j]])
  list(tree = tr, tip_edge = tip_edge, node_edge = node_edge, below = below)
}

clade_name <- function(tips, tr) {
  if (length(tips) == 1 && is.na(tips)) return(NA_character_)
  p <- common_prefix(ref_path[tr$tip.label[tips]])
  sprintf("%s (%d refs)", paste(p, collapse = ";"), length(tips))
}

watched_rows <- list()
for (n in SEARCHES) {
  jp <- fromJSON(file.path(PLACE_DIR, paste0("search-", n), "epa", "epa_result.jplace"),
                 simplifyVector = FALSE)
  jt <- read_jplace_tree(jp$tree)
  tr <- jt$tree
  f <- unlist(jp$fields)
  i_edge <- match("edge_num", f); i_lwr <- match("like_weight_ratio", f)
  best <- do.call(rbind, lapply(jp$placements, function(pl) {
    p <- matrix(unlist(pl$p), ncol = length(f), byrow = TRUE)
    data.frame(asv = unlist(pl$n), edge = p[which.max(p[, i_lwr]), i_edge])
  }))
  flags <- read.delim(file.path(PLACE_DIR, paste0("search-", n), "placement-flags.tsv"), quote = "")
  best <- best[best$asv %in% flags$asv[flags$flag == "ok"], ]

  # Pile-up: edges holding the most ok ASVs
  counts <- sort(table(best$edge), decreasing = TRUE)[1:30]
  pile <- data.frame(edge = as.integer(names(counts)), n_asvs = as.integer(counts))
  pile$clade_below <- vapply(pile$edge, function(e) clade_name(jt$below[[e + 1]], tr), "")
  write.table(pile, file.path(OUT_DIR, sprintf("edge-pileup-search-%d.tsv", n)),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # Watched references: terminal edge and the edge above its parent node
  for (nm in names(WATCHED)) {
    tip <- match(WATCHED[[nm]], tr$tip.label)
    parent <- tr$edge[tr$edge[, 2] == tip, 1]
    parent_edge <- jt$node_edge[parent - Ntip(tr)]
    watched_rows[[length(watched_rows) + 1]] <- data.frame(
      search = n, target = nm,
      on_terminal_edge = sum(best$edge == jt$tip_edge[tip]),
      on_parent_edge = if (is.na(parent_edge)) NA else sum(best$edge == parent_edge),
      parent_clade = if (is.na(parent_edge)) "root" else clade_name(jt$below[[parent_edge + 1]], tr))
  }

  # Foraminifera stem: the edge whose below side is exactly the Foraminifera references
  fora <- which(vapply(ref_path[tr$tip.label], function(p) STEM_GROUP %in% p, TRUE))
  stem <- which(vapply(jt$below, function(b) !is.null(b) && !anyNA(b) && setequal(b, fora), TRUE)) - 1
  watched_rows[[length(watched_rows) + 1]] <- data.frame(
    search = n, target = paste(STEM_GROUP, "stem"),
    on_terminal_edge = if (length(stem)) sum(best$edge == stem) else NA,
    on_parent_edge = NA,
    parent_clade = if (length(stem)) sprintf("monophyletic (%d refs)", length(fora))
                   else sprintf("NOT monophyletic (%d refs)", length(fora)))
}
watched <- do.call(rbind, watched_rows)
write.table(watched, file.path(OUT_DIR, "watched-edges.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nBy pendant (search 1):\n"); print(by_pend, row.names = FALSE)
cat("\nBy group (search 1, n >= 100):\n"); print(by_group[by_group$n >= 100, ], row.names = FALSE)
cat("\nSupergroup moves (top 15):\n"); print(head(moves, 15), row.names = FALSE)
cat("\nWatched edges:\n"); print(watched, row.names = FALSE)
cat("Done\n")
