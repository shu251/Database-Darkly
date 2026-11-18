#!/bin/bash
##ENVIRONMENT SETTINGS; CHANGE WITH CAUTION
#SBATCH --export=NONE        #Do not propagate environment
#SBATCH --get-user-env       #Replicate login environment
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=skhu@tamu.edu

##NECESSARY JOB SPECIFICATIONS
#SBATCH --job-name=phylo-04d-au
#SBATCH --time=06:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=40GB
#SBATCH --output=logs/phylo-04d-au-log.%j

# 04d: AU test among the five constrained searches only.
#
# Why: the AU test in 04b included the unconstrained search, which fits far better than
# every constrained tree, so it rejected all five and said nothing about whether search 1
# (the chosen tree) is significantly better than searches 2-5. This test answers that,
# and so decides which trees step 05 should place on for the robustness comparison:
#   - trees with p-AU < 0.05 are rejected against the best; leave them out
#   - trees with p-AU >= 0.05 fit the data about as well as the best; place on all of them
#
# Input (run after 04b and 04c-prune-references.R):
#   04-tree/search-1..5/reference-pruned.treefile  constrained searches, pruned
#   PLACE_REF_ALN (config.sh)                       the matching pruned alignment
# The pruned files are used so the test is on the same references step 05 places on.
#
# Output, in 04-tree/compare-constrained/:
#   au-constrained.iqtree   full IQ-TREE report; the USER TREES table holds the result
#   au-constrained.tsv      search number, logL, deltaL, p-AU, and whether it is rejected
#
# Settings match the 04b AU test (same model, 10,000 RELL replicates, same seed), so the
# two can be read side by side. Takes about 10 minutes on 24 cores and ~3 GB of RAM.
#
# Usage, from phylogeny-pipeline/:
#   sbatch 04d-au-constrained.slurm

set -eo pipefail
source "${SLURM_SUBMIT_DIR}/config.sh"
load_phylo_env

# Every pruned tree must exist and be newer than its source, or 04c was not rerun
for n in 1 2 3 4 5; do
  f="${TREE_DIR}/search-${n}/reference-pruned.treefile"
  [ -s "${f}" ] || { echo "${f} missing: run Rscript 04c-prune-references.R"; exit 1; }
  [ "${f}" -nt "${TREE_DIR}/search-${n}/reference.treefile" ] \
    || { echo "${f} is older than its source: rerun 04c-prune-references.R"; exit 1; }
done
[ -s "${PLACE_REF_ALN}" ] || { echo "${PLACE_REF_ALN} missing: run 04c-prune-references.R"; exit 1; }

OUT=${TREE_DIR}/compare-constrained
mkdir -p "${OUT}"
cd "${OUT}"

# Trees in search order, so tree k in the IQ-TREE report is search k
cat "${TREE_DIR}"/search-{1..5}/reference-pruned.treefile > constrained-pruned.trees

echo "=== AU TEST, CONSTRAINED SEARCHES 1-5 (pruned)"
# -n 0: no tree search, only evaluate the given trees
# -zb 10000 -au: 10,000 RELL replicates, with the AU test (Shimodaira 2002)
iqtree2 \
  -s "${PLACE_REF_ALN}" \
  -m "${TREE_MODEL}" \
  -z constrained-pruned.trees -n 0 -zb 10000 -au \
  -T "${SLURM_CPUS_PER_TASK}" \
  --prefix au-constrained \
  --seed "${TREE_SEED}" \
  -redo
sed -n '/^USER TREES/,/^deltaL/p' au-constrained.iqtree

# The USER TREES table: tree, logL, deltaL, bp-RELL, +/-, p-KH, +/-, p-SH, +/-, c-ELW, +/-, p-AU, +/-
# Pull search, logL, deltaL and p-AU into a small table (p-AU is the second-to-last field).
awk 'BEGIN { OFS = "\t"; print "search", "logL", "deltaL", "p_AU", "rejected_at_0.05" }
     /^USER TREES/ { on = 1; next }
     on && /^deltaL/ { exit }
     on && $1 ~ /^[0-9]+$/ { print $1, $2, $3, $(NF - 1), ($(NF - 1) < 0.05 ? "yes" : "no") }' \
  au-constrained.iqtree > au-constrained.tsv
echo "=== SUMMARY"
cat au-constrained.tsv
echo "Done"
