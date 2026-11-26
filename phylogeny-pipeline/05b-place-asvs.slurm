#!/bin/bash
##ENVIRONMENT SETTINGS; CHANGE WITH CAUTION
#SBATCH --export=NONE        #Do not propagate environment
#SBATCH --get-user-env       #Replicate login environment

##NECESSARY JOB SPECIFICATIONS
#SBATCH --job-name=phylo-05b-place
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=340GB
#SBATCH --array=1-4
#SBATCH --output=logs/phylo-05b-place-log.%A_%a

# 05b: place the ASVs prepared by 05a on one tree per array task. The task number is
# the search number: task N places on 04-tree/search-N/reference-pruned.treefile.
#
# Which searches: 1-4, the constrained searches the AU test in 04d did not reject
# (p-AU >= 0.05; search 5 was rejected). Search 1 is the chosen tree, the one results
# are reported on; searches 2-4 test whether each ASV's assignment holds on trees the
# data cannot tell apart from it. If 04d is rerun and gives a different set, change
# --array above (e.g. --array=1,2,4).
#
# Input: 05a outputs in 05-placement/, and search-N/reference-pruned.treefile (04c)
# Output, in 05-placement/search-N/:
#   reference-model.raxml.*  GTR+G4+F fitted on the fixed tree
#   epa/epa_result.jplace    all placements with likelihood weights
#   gappa/                   grafted tree, EDPL, and per-ASV taxonomy (per_query.tsv)
#
# Usage, from phylogeny-pipeline/:
#   sbatch --dependency=afterok:<05a job id> 05b-place-asvs.slurm
# One task can be rerun alone: sbatch --array=3 05b-place-asvs.slurm

set -eo pipefail
source "${SLURM_SUBMIT_DIR}/config.sh"
load_phylo_env

THREADS=${SLURM_CPUS_PER_TASK}
N=${SLURM_ARRAY_TASK_ID:?submit as an array: sbatch 05b-place-asvs.slurm}
TREE=${TREE_DIR}/search-${N}/reference-pruned.treefile

# The pruned tree must be newer than the search it came from, or 04c was not rerun
[ -s "${TREE}" ] || { echo "${TREE} missing: run Rscript 04c-prune-references.R"; exit 1; }
[ "${TREE}" -nt "${TREE_DIR}/search-${N}/reference.treefile" ] \
  || { echo "${TREE} is older than its search: rerun 04c-prune-references.R"; exit 1; }
for f in reference.fasta query-filtered.fasta placement-taxonomy.tsv root-outgroup.txt; do
  [ -s "${PLACE_DIR}/${f}" ] || { echo "${PLACE_DIR}/${f} missing: run 05a-prepare-asvs.slurm first"; exit 1; }
done
# 05a must have used the same pruned references as this tree
[ "${PLACE_DIR}/reference.fasta" -nt "${PLACE_REF_ALN}" ] \
  || { echo "05a outputs are older than ${PLACE_REF_ALN}: rerun 05a"; exit 1; }

OUT=${PLACE_DIR}/search-${N}
mkdir -p "${OUT}"
cd "${OUT}"
echo "Search ${N}: placing on ${TREE}"

echo "Fit GTR+G on the fixed reference tree, the model EPA-ng places with"
# raxml-ng stops here if the tree and reference.fasta hold different references
raxml-ng --evaluate \
  --msa "${PLACE_DIR}/reference.fasta" \
  --tree "${TREE}" \
  --model GTR+G4+F \
  --prefix reference-model \
  --threads "${THREADS}" \
  --redo

# The bestModel line reads: model string, partition name = sites
MODEL=$(cut -d',' -f1 reference-model.raxml.bestModel)
echo "Model: ${MODEL}"

echo "Place ASVs"
# --rate-scalers off: with per-rate scalers on, EPA-ng 0.3.8 misplaced ASVs on this
# tree. Only 58 of 150 ASVs >= 99.5% identical to a single reference landed on that
# reference's branch (113 with scalers off), results changed with the batch of queries
# placed together, and with --no-heur all queries went to one edge. Tested 2026-11-23,
# PROTOCOL.md section 7. Per-site scaling still guards against underflow.
mkdir -p epa
epa-ng \
  --ref-msa "${PLACE_DIR}/reference.fasta" \
  --tree reference-model.raxml.bestTree \
  --query "${PLACE_DIR}/query-filtered.fasta" \
  --model "${MODEL}" \
  --rate-scalers off \
  --threads "${THREADS}" \
  --outdir epa \
  --redo

echo "Summarize placements"
mkdir -p gappa
gappa examine graft \
  --jplace-path epa/epa_result.jplace \
  --threads "${THREADS}" \
  --out-dir gappa \
  --allow-file-overwriting

gappa examine edpl \
  --jplace-path epa/epa_result.jplace \
  --threads "${THREADS}" \
  --out-dir gappa \
  --allow-file-overwriting

# Rooted on Amorphea (root-outgroup.txt from 05a). Amorphea is a clade in every
# constrained search, because the constraint enforces it.
gappa examine assign \
  --jplace-path epa/epa_result.jplace \
  --taxon-file "${PLACE_DIR}/placement-taxonomy.tsv" \
  --root-outgroup "${PLACE_DIR}/root-outgroup.txt" \
  --per-query-results \
  --best-hit \
  --threads "${THREADS}" \
  --out-dir gappa \
  --allow-file-overwriting

echo "Done"
