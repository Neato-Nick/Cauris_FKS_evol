# Reproducing `plot_pn_ps_nummuts_normalized.R`

This document describes how to regenerate all inputs for
`scripts/plot_pn_ps_nummuts_normalized.R` from the scripts and data files in
this repository.  The pipeline was designed for analysing FKS1 and FKS2 in
*C. auris* but most steps are gene- and organism-agnostic: **in principle**, the gene IDs,
reference genome, and clade map can be swapped out to apply the same approach
to any set of genes in any clonally structured organism.

Two upstream files are assumed to already be available:

- **SnpEff-annotated VCF**: multi-sample, all *C. auris* isolates, covering the
  FKS loci (CJI82_02060 = FKS1, CJI82_02004 = FKS2).
- **Clade map** (popmap): TSV with one row per isolate and columns `Analysis_ID`
  and `Clade` (values I, II, III, IV, V, VI).
  `Selection_analysis_metadata.tsv` in this repository serves this purpose
  (use columns 1 and 5; pass `--popmap-sample-col 0 --popmap-clade-col 4`).

The plot also requires a reference CDS FASTA
(used here, FKS1 and FKS2 coding sequences from *C. auris* strain B11205)
and, for the lollipop track, outputs from the RECUR ancestral-reconstruction tool. 
All other inputs are produced by scripts in `scripts/`.

A note on terminology: throughout this document **"genotyping"** (abbreviated
**geneo** in file names) herein refers to the per-gene, per-sample reconstruction of
amino acid variant haplotypes — i.e., which nonsynonymous changes each isolate
carries across the full coding sequence of a single target gene.  The term "geneo" is
used loosely as a shorthand, distinguishing from the variant genotyping upstream;
it is not standard population-genetics jargon.

---

## Dependency map

```
VCF + clade map
|
+-- scripts/compute_pn_ps_dn_ds.py ---------> data/pn_ps/**/*.csv          (steps 2a-b)
|
+-- scripts/identify_gene_variants.R -------> per-gene genotyping TSVs     (step 3)
|         |
|         +-- (clade_cons table) -----------> output/...clade_cons.tsv     (step 5)
|
+-- RECUR pipeline (step 4a) ---------------> per-clade .recur.tsv
          |
          +-- scripts/merge_recur_clades.py -> data/recur/**nummuts.tsv    (step 4b)

B11205 CDS FASTA
+-- scripts/nei_gojobori_sites.py ----------> data/annotations/...NG_per_codon.FKS.tsv (step 1)
```

---

## Step 0 — Obtain the B11205 FKS CDS FASTA

`nei_gojobori_sites.py` requires a nucleotide FASTA whose records are the
in-frame coding sequences for FKS1 and FKS2.  Extract them from the B11205
reference genome and GFF3 (available from NCBI; assembly GCA_002759435.2).

For single-exon genes the extraction is a one-liner with `samtools faidx`.
FKS2 (CJI82_02004) spans multiple exons on the minus strand; each exon must be
fetched separately, reverse-complemented, and concatenated in transcript order
(last exon in genomic coordinates is first in transcript order for minus-strand
genes).  The bash block below handles both cases:

```bash
# Identify CDS exon coordinates from GFF3 for each gene
# Output format: CHROM:START-END (1-based, inclusive, as used by samtools faidx)
awk '$3=="CDS"' Cand_auris_B11205.gff3 | grep 'CJI82_02060' \
    | awk '{print $1":"$4"-"$5}' > CJI82_02060.exons.txt
awk '$3=="CDS"' Cand_auris_B11205.gff3 | grep 'CJI82_02004' \
    | sort -t: -k1,1 -k2,2n \
    | awk '{print $1":"$4"-"$5}' > CJI82_02004.exons.txt

# FKS1 (single exon, plus strand)
samtools faidx Cand_auris_B11205.fasta \
    $(cat CJI82_02060.exons.txt) \
    | grep -v '^>' | tr -d '\n' \
    | awk 'BEGIN{print ">CJI82_02060.1"} {print}' \
    > CJI82_02060.cds.fasta

# FKS2 (multi-exon, minus strand: reverse exon order and reverse-complement each)
{
  echo ">CJI82_02004.1"
  tac CJI82_02004.exons.txt | while read region; do
    samtools faidx Cand_auris_B11205.fasta "$region" \
      | grep -v '^>' | tr -d '\n' \
      | tr 'ACGTacgt' 'TGCAtgca' | rev
  done
  printf '\n'
} > CJI82_02004.cds.fasta

cat CJI82_02060.cds.fasta CJI82_02004.cds.fasta > Caur_B11205.FKS.cds.fasta
```

For other genes, check the strand in the GFF3 and reverse-complement
accordingly if on the minus strand.

---

## Step 1 — Per-codon Nei-Gojobori normalization factors

Generates `data/annotations/Caur_B11205.cds_NG_per_codon.FKS.tsv`.

```bash
python3 scripts/nei_gojobori_sites.py \
    Caur_B11205.FKS.cds.fasta \
    data/annotations/Caur_B11205.cds_NG_per_codon.FKS.tsv \
    --table 12 \
    --per-codon
```

- `--table 12`: alternative yeast nuclear codon table (*C. auris* translates
  CUG as Ser, not Leu).  For other organisms use the appropriate NCBI table number.
- `--per-codon`: writes one row per codon position rather than gene-level totals;
  columns `s_i` and `n_i` are the synonymous and nonsynonymous site counts for
  that codon, used in the R script to normalize raw Pn/Ps/Dn/Ds counts.
- Rows with `status != "sense"` (stop or ambiguous codons) have empty
  `s_i`/`n_i`; the R script filters these with `filter(status == "sense")`.

---

## Step 2 — Per-site Pn/Ps/Dn/Ds

Generates four CSVs (one per gene x two allele-frequency filters).

### 2a — All variants (including singletons)

```bash
for GENE in CJI82_02060 CJI82_02004; do
  python3 scripts/compute_pn_ps_dn_ds.py \
      --vcf   <snpEff_annotated.vcf.gz> \
      --popmap Selection_analysis_metadata.tsv \
      --popmap-sample-col 0 \
      --popmap-clade-col  4 \
      --fixed-af 0.95 \
      --min-ac   1 \
      --include-invariant \
      --out data/pn_ps/segsites_hypermut_n22389/all_genes_all_vars/pn_ps.${GENE}.all_vars.csv
done
```

### 2b — Singletons excluded (min allele count = 2)

```bash
for GENE in CJI82_02060 CJI82_02004; do
  python3 scripts/compute_pn_ps_dn_ds.py \
      --vcf   <snpEff_annotated.vcf.gz> \
      --popmap Selection_analysis_metadata.tsv \
      --popmap-sample-col 0 \
      --popmap-clade-col  4 \
      --fixed-af 0.95 \
      --min-ac   2 \
      --include-invariant \
      --out data/pn_ps/segsites_hypermut_n22389/all_genes_no_sings/pn_ps.${GENE}.no_sings.csv
done
```

The script reads SnpEff `ANN=` fields to classify each allele as synonymous
(LOW impact -> Ps/Ds) or nonsynonymous (MODERATE/HIGH -> Pn/Dn) and to extract
the amino acid position (`aa_pos`).  Rows with `aa_pos == 0` are splice-site
variants that could not be assigned to a codon; the R script filters these with
`filter(aa_pos > 0)`.

The `--clade-tree phylogenies/Cauris_clade_tree.nwk` flag can optionally be
passed to apply Fitch parsimony correction to Dn counts, reducing
over-counting when the same allele is fixed in multiple clades due to shared
ancestry rather than convergent evolution.  The topology in
`phylogenies/Cauris_clade_tree.nwk` is:

```
((I,((V,(VI,IV)),II)),III);
```

Branch lengths in that file are ignored by the parsimony calculation (Fitch
parsimony is topology-only).

---

## Step 3 — Per-isolate FKS variant calls (genotyping)

`identify_gene_variants.R` reads the SnpEff-annotated VCF and produces one row
per isolate summarising its variant status at a given gene.  This per-gene
genotyping output is used both as input to `merge_recur_clades.py` (step 4)
and as the basis for the clade conservation table (step 5).

Run once per target gene, restricting to nonsynonymous variants (the `-s` flag
for hotspot regions is optional and not required for the RECUR input):

```bash
Rscript scripts/identify_gene_variants.R \
    --gene  CJI82_02060 \
    --vcf   <snpEff_annotated.vcf.gz> \
    --clade Selection_analysis_metadata.tsv \
    --out   geneo_auto_FKS1.tsv

Rscript scripts/identify_gene_variants.R \
    --gene  CJI82_02004 \
    --vcf   <snpEff_annotated.vcf.gz> \
    --clade Selection_analysis_metadata.tsv \
    --out   geneo_auto_FKS2.tsv
```

The clade file must have columns `Analysis_ID` and `Clade`.
`Selection_analysis_metadata.tsv` has these as columns 1 and 5; create a
two-column subset if needed:

```bash
awk 'BEGIN{OFS="\t"} NR==1{print "Analysis_ID","Clade"} NR>1{print $1,$5}' \
    Selection_analysis_metadata.tsv > clade_map.tsv
```

**Output columns** (key ones):

| Column        | Description                                                                |
| ------------- | -------------------------------------------------------------------------- |
| `Analysis_ID` | Isolate identifier                                                         |
| `Clade`       | Assigned *C. auris* clade                                                  |
| `Variants`    | Comma-separated nonsynonymous AA changes (e.g. `R1354G`), or `WT`         |
| `Variants_CC` | Same but `CC` substituted in-place of any clade-conserved alleles          |
| `CC_variants` | Clade-conserved variants for this isolate's clade                          |

The `CC_variants` column identifies alleles that are fixed across all isolates
of a clade (see step 5).

---

## Step 4 — Ancestral reconstruction (RECUR) and nummuts merge

RECUR estimates the minimum number of independent mutational events at each
site across a gene tree, which is used to build the lollipop track in the plot.
The pipeline runs once per gene per clade; steps 4a i-v below cover a single
clade, and must be repeated for each clade to be included.

### 4a — Build per-clade haplotype FASTAs and run RECUR

This is typically run on an HPC cluster.  The commands below use clade I as an
example; replace sample lists and output paths for other clades.

**i. Subset VCF to this clade's samples and find polymorphic sites:**

```bash
CLADE=clade1
CLADE_LIST=clade1.list          # one sample ID per line
OUTGROUP=IFRC2087 # clade V isolate
COMPANION=${CLADE_LIST%.list}_${OUTGROUP}.list   # ingroup + outgroup

# Polymorphic sites within this clade only (min 2 samples carry the alt allele)
bcftools view -S $CLADE_LIST --force-samples <phy_snp.vcf.gz> \
  | bcftools norm -m- \
  | bcftools view -e 'ALT="*" | FILTER!="PASS"' \
  | bcftools norm -m+any \
  | bcftools view --min-ac 2 -Oz -o ${CLADE}.for_phy.minAC2.vcf.gz
bcftools index -f ${CLADE}.for_phy.minAC2.vcf.gz

# Re-extract at those positions with the outgroup included
bcftools view -S $COMPANION --force-samples \
  -R ${CLADE}.for_phy.minAC2.vcf.gz <phy_snp.vcf.gz> \
  | bcftools norm -m- \
  | bcftools view -e 'ALT="*"' \
  | bcftools norm -m+any \
  | bcftools view -a --min-alleles 2 -Oz -o ${CLADE}_${OUTGROUP}.sub_for_phy.vcf.gz
bcftools index -f ${CLADE}_${OUTGROUP}.sub_for_phy.vcf.gz
```

**ii. Build a whole-genome SNP alignment and tree:**

The python script dependency is available from this repo: https://github.com/broadinstitute/broad-fungalgroup

```bash
# Convert VCF to multi-FASTA (vcfSnpsToFasta.py or equivalent)
python3 vcfSnpsToFasta.py --skip_ref_seq \
    ${CLADE}_${OUTGROUP}.sub_for_phy.vcf.gz \
    > ${CLADE}_${OUTGROUP}.sub_for_phy.fasta

FastTree -nt -gtr ${CLADE}_${OUTGROUP}.sub_for_phy.fasta \
    > ${CLADE}_${OUTGROUP}.sub_for_phy.nwk
```

**iii. Extract per-sample CDS haplotype FASTAs:**

Subset the genotype VCF to this clade + outgroup and filter to coding variants
of the target gene using SnpSift:

```bash
GENE_ID=CJI82_02060
GENE_NAME=FKS1

bcftools view -S $COMPANION --force-samples <snpEff_annotated.vcf.gz> \
  | bcftools view -a --min-alleles 2 -Oz \
  -o ${CLADE}_${OUTGROUP}.sub_for_gts.vcf.gz
bcftools index -f ${CLADE}_${OUTGROUP}.sub_for_gts.vcf.gz

java -jar SnpSift.jar filter \
    "((ANN[*].IMPACT == 'LOW') || (ANN[*].IMPACT == 'MODERATE') || \
      (ANN[*].IMPACT == 'HIGH')) && (ANN[*].GENEID = '${GENE_ID}')" \
    ${CLADE}_${OUTGROUP}.sub_for_gts.vcf.gz \
  | bgzip > ${CLADE}_${OUTGROUP}.${GENE_NAME}.vcf.gz
bcftools index -f ${CLADE}_${OUTGROUP}.${GENE_NAME}.vcf.gz
```

Then build one FASTA record per sample by applying sample-specific SNPs to the
reference CDS.  For multi-exon genes, process each exon separately and
concatenate; reverse-complement in reverse exon order for minus-strand genes
(same logic as step 0). Here' codon table 12 is used for C. auris (CUG is translated to Serine):

```bash
mkdir -p haplos
while read SAMPLE; do
  {
    echo ">$SAMPLE"
    # For each CDS exon region (e.g. "CP060340.1:3148450-3157098"):
    for REGION in <exon_region_1> [<exon_region_2> ...]; do
      samtools faidx Cand_auris_B11205.fasta "$REGION" \
        | bcftools consensus -i 'TYPE="snp"' -M N \
            -s "$SAMPLE" ${CLADE}_${OUTGROUP}.${GENE_NAME}.vcf.gz \
        | grep -v '^>' | tr -d '\n'
    done
    printf '\n'
  } > haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.${SAMPLE}.fasta
done < $COMPANION

# Merge per-sample FASTAs (do not glob -- picks up .pep.fasta from prior runs)
while read SAMPLE; do
  cat haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.${SAMPLE}.fasta
done < $COMPANION > haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.fasta

# Translate to peptide (requires EMBOSS transeq or equivalent)
transeq -sequence haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.fasta \
        -outseq   haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.pep.fasta \
        -frame=1 -table=12
# Strip transeq's _1 frame suffix from sequence names
sed -i 's/_1$//' haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.pep.fasta
```

**iv. Resolve polytomies and run treetime ancestral reconstruction:**

FastTree can produce polytomies when sequences are identical.  RECUR requires a
fully bifurcating tree.  `scripts/resolve_polytomies.py` handles this;
it iteratively splits non-seed polytomies into zero-length binary nodes while
leaving the root trifurcation intact (required by RECUR's bifurcation check).
Requires the `dendropy` Python package.

```bash
python3 scripts/resolve_polytomies.py \
    ${CLADE}_${OUTGROUP}.sub_for_phy.nwk \
    ${CLADE}_${OUTGROUP}.sub_for_phy.bifurcating.nwk

treetime ancestral \
    --outdir treetime_${CLADE}_${OUTGROUP} \
    --tree   ${CLADE}_${OUTGROUP}.sub_for_phy.nwk \
    --aln    haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.pep.fasta \
    --aa
```

**v. Run RECUR:**

Again, codon table 12 is used for translation.
Note that RECUR does *require* an outgroup sequence in the alignment.

```bash
# Uppercase and trim terminal stop codon from CDS FASTA before passing to RECUR
bioawk -c fastx '{
    $seq = toupper($seq)
    if (length($seq) >= 3) $seq = substr($seq, 1, length($seq) - 3)
    print ">" $name "\n" $seq
}' haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.fasta \
   > haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.upper.fasta

recur \
    -f haplos/${CLADE}_${OUTGROUP}.${GENE_NAME}.upper.fasta \
    -t 8 -nt 8 \
    --outgroups ${OUTGROUP} \
    -st CODON12 \
    -te ${CLADE}_${OUTGROUP}.sub_for_phy.bifurcating.nwk \
    --output recur_${CLADE}_${OUTGROUP}
```

RECUR outputs a directory containing (among other files) `AllSiteSubs.recur.tsv`,
which is the input to the merge step below.

### 4b — Merge RECUR outputs with genotyping data

After running RECUR for each clade, merge across clades with
`merge_recur_clades.py`.  The script does a full outer join between RECUR
per-clade mutation counts and the per-isolate genotyping calls from step 3:
variants observed in genotyped isolates but absent from RECUR (i.e., seen only
once in that clade) receive `num_muts_min = 1`, since RECUR only reports
recurrent mutations.  Cross-clade counts are then summed: a variant seen once
in clade I and once in clade III gets `num_muts_min = 2`.

```bash
python3 scripts/merge_recur_clades.py \
    --clade I   recur_clade1_${OUTGROUP}/AllSiteSubs.recur.tsv \
    --clade III recur_clade3_${OUTGROUP}/AllSiteSubs.recur.tsv \
    --clade IV  recur_clade4_${OUTGROUP}/AllSiteSubs.recur.tsv \
    --geneo     geneo_auto_FKS1.tsv \
    --gene      FKS1 \
    --output    data/recur/hypermutFks_mfgOnePerPt.recur_clade134_FKS1_nummuts_geneo.tsv

python3 scripts/merge_recur_clades.py \
    --clade I   recur_clade1_${OUTGROUP}/AllSiteSubs.recur.tsv \
    --clade III recur_clade3_${OUTGROUP}/AllSiteSubs.recur.tsv \
    --clade IV  recur_clade4_${OUTGROUP}/AllSiteSubs.recur.tsv \
    --geneo     geneo_auto_FKS2.tsv \
    --gene      FKS2 \
    --output    data/recur/hypermutFks_mfgOnePerPt.recur_clade134_FKS2_nummuts_geneo.tsv
```

The key output column used by the R plot is `n_muts_min` (after
`group_by(site) %>% summarise(n_muts_min = sum(num_muts_min))`), which drives
lollipop height.

**Note on shared ancestry vs. convergent evolution.** Step 2 applies a Fitch
parsimony correction (via `--clade-tree`) to Dn counts: when the same allele is
fixed in multiple clades, the clade topology is used to infer the minimum number
of independent fixation events, distinguishing shared inheritance from parallel
evolution.  The merge in this step does *not* apply an equivalent correction:
cross-clade counts are summed directly, so a variant observed in clade I and
clade III contributes `num_muts_min = 2` regardless of whether the two clades
could have inherited it from a common ancestor.

This asymmetry is intentional for two reasons.  First, the lollipops in the R
plot display variants that have already been filtered to exclude clade-fixed
alleles (step 5 removes rows where `clade_cons` is non-NA), so the variants
reaching this step are polymorphic within clades rather than fixed between them
— the scenario where ancestral sharing dominates.  Second, the target variants
(nonsynonymous changes at FKS drug-resistance hotspots) are under strong
directional selection and are biologically expected to arise convergently across
*C. auris* clades, which evolved as separate intercontinental lineages with
negligible gene flow.  Treating cross-clade co-occurrence as independent origins
is therefore the more defensible default for this use case.

If a cross-clade parsimony correction were desired, the same clade tree in
`phylogenies/Cauris_clade_tree.nwk` and the Fitch implementation already in
`compute_pn_ps_dn_ds.py` could in principle be reused: treat each clade as a
leaf with state = per-clade `num_muts_min` >= 1 (present/absent), infer the
minimum number of gain events on the topology, and replace the summed count
with that minimum.  This is not currently implemented in `merge_recur_clades.py`.

---

## Step 5 — Clade conservation annotation table

The R plot uses a table to identify which variants are fixed within a clade so
they can be excluded from the polymorphism lollipops.  The file is joined on
`(Gene, AA_pos)` and rows where `clade_cons` is non-NA are dropped (i.e., only
polymorphic, non-clade-fixed variants appear in the lollipops).

Required columns: `Gene`, `AA_pos`, `clade_cons` (non-NA for clade-fixed
alleles), `Annotation_Impact`, `AC`.

### Approach A — from `identify_gene_variants.R` output (recommended)

The genotyping TSVs from step 3 already contain clade conservation information.
The `CC_variants` column lists all alleles that are fixed across all isolates of
each isolate's clade.  To build the clade_cons table:

1. Load the genotyping TSV for each gene.
2. Extract rows where `CC_variants` is not `NA` and not `WT`, split the
   comma-separated string into individual alleles, and retain the unique set of
   `(Clade, AA_variant)` pairs.
3. Parse the amino acid position from each variant label (e.g. `R1354G` ->
   `AA_pos = 1354`).
4. Join to per-site SnpEff annotations (from the VCF or from the
   `compute_pn_ps_dn_ds.py` output) to add `Annotation_Impact` and `AC`.
5. Set `clade_cons = Clade` for all matched rows; leave `clade_cons = NA` for
   all polymorphic variants.

```r
library(tidyverse)

geneo_fks1 <- read_tsv("geneo_auto_FKS1.tsv")
geneo_fks2 <- read_tsv("geneo_auto_FKS2.tsv")

cc_tbl <- bind_rows(
  mutate(geneo_fks1, Gene = "FKS1"),
  mutate(geneo_fks2, Gene = "FKS2")
) %>%
  filter(!is.na(CC_variants), CC_variants != "WT") %>%
  separate_rows(CC_variants, sep = ",") %>%
  mutate(AA_pos = as.integer(str_extract(CC_variants, "\\d+"))) %>%
  distinct(Gene, AA_pos, Clade, CC_variants) %>%
  rename(clade_cons = Clade, AA_var = CC_variants)
```

Then join `cc_tbl` to a master per-variant annotation table derived from the
VCF (`Annotation_Impact`, `AC`) on `(Gene, AA_pos)` and write to
`output/...clade_cons.tsv`.  Variants absent from `cc_tbl` will have
`clade_cons = NA` after a left join, which is the state the R script filters
for.

### Approach B — from `Selection_analysis_metadata.tsv` (simpler, no VCF re-parsing)

`Selection_analysis_metadata.tsv` contains per-isolate FKS allele calls
(`FKS1_allele`, `FKS2_allele`) with clade assignments.  A variant is
clade-conserved if it appears as the non-reference allele in all (or nearly
all) isolates of a given clade.

```r
library(tidyverse)

meta <- read_tsv("Selection_analysis_metadata.tsv")

make_cc <- function(meta, allele_col, gene_label, threshold = 0.95) {
  meta %>%
    filter(!is.na(.data[[allele_col]]), .data[[allele_col]] != "reference") %>%
    separate_rows(!!sym(allele_col), sep = ",") %>%
    mutate(variant = str_trim(!!sym(allele_col)),
           AA_pos  = as.integer(str_extract(variant, "\\d+"))) %>%
    group_by(Clade, AA_pos, variant) %>%
    summarise(n_with = n(), .groups = "drop") %>%
    left_join(count(meta, Clade, name = "n_clade"), by = "Clade") %>%
    mutate(freq = n_with / n_clade) %>%
    filter(freq >= threshold) %>%
    transmute(Gene = gene_label, AA_pos, clade_cons = Clade, AA_var = variant)
}

cc_all <- bind_rows(
  make_cc(meta, "FKS1_allele", "FKS1"),
  make_cc(meta, "FKS2_allele", "FKS2")
)
```

This approach works without re-parsing the VCF but loses SnpEff annotation
fields (`Annotation_Impact`, `AC`) unless those are added from a separate join
to VCF-derived data.  The `Annotation_Impact` and `AC` values can be pulled
from the per-site rows in the `compute_pn_ps_dn_ds.py` output CSVs (steps 2a-b
already computed those) by matching on `(Gene, aa_pos)`.

---

## Step 6 — Run the plot

With all inputs in place:

```bash
mkdir -p figs
Rscript scripts/plot_pn_ps_nummuts_normalized.R
```

Outputs:

- `figs/pn_nummuts_ac_by_pos_fillAC_addWins.normalized.pdf` — full y-axis
- `figs/pn_nummuts_ac_by_pos_fillAC_addWins.normalized.zoomed.pdf` — y clipped to 0-0.1

---

## Full input checklist

| Input file | Produced by | Required? |
|------------|-------------|-----------|
| `data/pn_ps/.../pn_ps.CJI82_02060.all_vars.csv` | `compute_pn_ps_dn_ds.py` (step 2a) | Yes |
| `data/pn_ps/.../pn_ps.CJI82_02060.no_sings.csv` | `compute_pn_ps_dn_ds.py` (step 2b) | Yes |
| `data/pn_ps/.../pn_ps.CJI82_02004.all_vars.csv` | `compute_pn_ps_dn_ds.py` (step 2a) | Yes |
| `data/pn_ps/.../pn_ps.CJI82_02004.no_sings.csv` | `compute_pn_ps_dn_ds.py` (step 2b) | Yes |
| `data/annotations/Caur_B11205.cds_NG_per_codon.FKS.tsv` | `nei_gojobori_sites.py` (step 1) | Yes |
| `data/recur/...FKS1_nummuts_geneo.tsv` | `merge_recur_clades.py` (step 4b) | Yes |
| `data/recur/...FKS2_nummuts_geneo.tsv` | `merge_recur_clades.py` (step 4b) | Yes |
| `output/...fks_ann_coding.clade_cons.tsv` | custom R (step 5) | Yes |
| `geneo_auto_FKS1.tsv`, `geneo_auto_FKS2.tsv` | `identify_gene_variants.R` (step 3) | Intermediate |
| Per-clade `AllSiteSubs.recur.tsv` files | RECUR (step 4a) | Intermediate |
