#!/bin/bash
##ENVIRONMENT SETTINGS; CHANGE WITH CAUTION
#SBATCH --export=NONE        #Do not propagate environment
#SBATCH --get-user-env       #Replicate login environment

##NECESSARY JOB SPECIFICATIONS
#SBATCH --job-name=phylo-05a-prepare
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=340GB
#SBATCH --output=logs/phylo-05a-prepare-log.%j

# 05a: everything in placement that does not depend on which tree is used. It runs
# once, and 05b-place-asvs.slurm then places the result on each tree (searches 1-4).
#   1. screen ASVs against SILVA and drop non-eukaryotes
#   2. orient ASVs to the references (vsearch --orient), then add them to the pruned
#      reference alignment without changing its columns
#   3. split references from queries and drop queries with too few aligned bases
#   4. write the taxonomy and Amorphea outgroup for exactly the references placed on
#
# Input: ASV_FASTA, PLACE_REF_ALN (from 04c-prune-references.R), reference-taxonomy.tsv
# Output, in 05-placement/ (shared by every 05b task):
#   reference.fasta          reference part of the alignment (from epa-ng --split)
#   query-filtered.fasta     ASVs to place
#   placement-taxonomy.tsv   taxonomy of the references in reference.fasta only
#   root-outgroup.txt        Amorphea references, for rooting gappa assign
#   silva-best-hit.tsv, asvs-non-eukaryote.txt, asv-aligned-bases.tsv (filter records)
#
# Usage, from phylogeny-pipeline/:
#   sbatch 05a-prepare-asvs.slurm
#   sbatch --dependency=afterok:<05a job id> 05b-place-asvs.slurm

set -eo pipefail
source "${SLURM_SUBMIT_DIR}/config.sh"
load_phylo_env

THREADS=${SLURM_CPUS_PER_TASK}
mkdir -p "${PLACE_DIR}"
cd "${PLACE_DIR}"

# The pruned alignment comes from 04c-prune-references.R. If 03 was rerun after it,
# it is stale, so stop instead of adding ASVs to an old alignment.
[ -s "${PLACE_REF_ALN}" ] || { echo "${PLACE_REF_ALN} missing: run Rscript 04c-prune-references.R"; exit 1; }
[ "${PLACE_REF_ALN}" -nt "${ALN_DIR}/reference-trimmed.fasta" ] \
  || { echo "${PLACE_REF_ALN} is older than reference-trimmed.fasta: rerun 04c-prune-references.R"; exit 1; }
echo "References from ${PLACE_REF_ALN}"

echo "Screen ASVs against SILVA for non-eukaryotes"
vsearch --usearch_global "${ASV_FASTA}" \
  --db "${DB_DIR}/silva-138-99-seqs.fasta" \
  --id "${SILVA_SCREEN_ID}" \
  --strand both \
  --maxaccepts 8 --maxrejects 64 --top_hits_only \
  --threads "${THREADS}" \
  --blast6out silva-hits.tsv

# Best hit per ASV, with its SILVA taxonomy
awk -F'\t' 'FNR == NR { tax[$1] = $2; next } !seen[$1]++ { print $1 "\t" $2 "\t" $3 "\t" tax[$2] }' \
  "${DB_DIR}/silva-138-99-tax.tsv" silva-hits.tsv > silva-best-hit.tsv
# Top hits can tie, so only flag an ASV if none of its top hits is eukaryotic
awk -F'\t' 'FNR == NR { tax[$1] = $2; next }
    { asv[$1]; if (tax[$2] ~ /^d__Eukaryota/) euk[$1] }
    END { for (q in asv) if (!(q in euk)) print q }' \
  "${DB_DIR}/silva-138-99-tax.tsv" silva-hits.tsv > asvs-non-eukaryote.txt
echo "ASVs flagged as non-eukaryote: $(wc -l < asvs-non-eukaryote.txt)"

if [ -s asvs-non-eukaryote.txt ]; then
  seqkit grep -v -f asvs-non-eukaryote.txt "${ASV_FASTA}" | seqkit seq -u -w 0 > asvs-screened.fasta
else
  seqkit seq -u -w 0 "${ASV_FASTA}" > asvs-screened.fasta
fi

# Safeguard: MAFFT aligns each ASV in the orientation it is given, so a
# reverse-complemented ASV would be misaligned and misplaced. Orient every ASV against
# the references first. In the 2026-11-23 run all 26,223 orientable ASVs were already
# forward (665 undetermined, mostly adapter artifacts), so this changed nothing for the
# current ASV set; it guards future ASV sets. Undetermined ASVs are kept as they are.
echo "Orient ASVs to the references"
seqkit seq -g -w 0 "${PLACE_REF_ALN}" > references-ungapped.fasta
vsearch --orient asvs-screened.fasta \
  --db references-ungapped.fasta \
  --fastaout asvs-oriented.fasta \
  --notmatched asvs-orient-undetermined.fasta \
  --tabbedout asv-orientation.tsv \
  --threads "${THREADS}"
echo "Orientation: $(cut -f2 asv-orientation.tsv | sort | uniq -c | tr '\n' ' ')"
cat asvs-oriented.fasta asvs-orient-undetermined.fasta | seqkit seq -u -w 0 > asvs-to-align.fasta
[ "$(grep -c '>' asvs-to-align.fasta)" -eq "$(grep -c '>' asvs-screened.fasta)" ] \
  || { echo "orientation step lost ASVs"; exit 1; }

echo "Add ASVs to the reference alignment without changing its columns"
mafft --6merpair --thread "${THREADS}" --keeplength \
  --addfragments asvs-to-align.fasta "${PLACE_REF_ALN}" \
  | seqkit seq -u -w 0 > reference-plus-asvs.afa

rm -f query.fasta.gz query.fasta reference.fasta
epa-ng --split "${PLACE_REF_ALN}" reference-plus-asvs.afa --outdir . --redo
[ -s query.fasta ] || { echo "epa-ng --split did not produce query.fasta"; exit 1; }

echo "Drop ASVs with fewer than ${MIN_ALIGNED_BP} aligned bases"
awk -v min="${MIN_ALIGNED_BP}" 'NR % 2 == 1 { h = $0; next }
    { s = $0; n = gsub(/[^-.]/, "", s); id = substr(h, 2); print id "\t" n > "asv-aligned-bases.tsv"
      if (n >= min) print h "\n" $0 }' \
  <(seqkit seq -w 0 query.fasta) > query-filtered.fasta
echo "ASVs in query: $(grep -c '>' query-filtered.fasta) of $(grep -c '>' asvs-to-align.fasta)"

# Taxonomy for exactly the references being placed on: reference-taxonomy.tsv still
# lists the pruned references, so filter it to the IDs in reference.fasta.
grep '>' reference.fasta | sed 's/^>//; s/[[:space:]].*//' > placed-references.txt
awk -F'\t' 'FNR == NR { keep[$1]; next } $1 in keep' placed-references.txt \
  "${REF_DIR}/reference-taxonomy.tsv" > placement-taxonomy.tsv
[ "$(wc -l < placement-taxonomy.tsv)" -eq "$(wc -l < placed-references.txt)" ] \
  || { echo "placement-taxonomy.tsv does not cover every reference"; exit 1; }
echo "References: $(wc -l < placement-taxonomy.tsv)"

# Taxonomic labels depend on the root, and the tree's own root is arbitrary, so root on Amorphea
awk -F'\t' '{ split($2, r, ";"); if (r[2] == "Obazoa" || r[2] == "Amoebozoa") print $1 }' \
  placement-taxonomy.tsv > root-outgroup.txt
echo "Outgroup references: $(wc -l < root-outgroup.txt)"

echo "Done"
