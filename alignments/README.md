# Alignments

---

## *C. auris* GWAS FKS1 — clade phylogenetics

### Whole-genome SNP alignments — TreeTime inputs (Fig. 1B-D, Table 2, Supp. Table 3)

Small population dataset (`MFGstep_onePerPt_mutOk_n666`): 1 isolate per patient, mutation-quality-filtered. Variable sites only. Used as input to FastTree and TreeTime ancestral reconstruction per clade.

| File | n | Description |
|------|---|-------------|
| `MFGstep_onePerPt_mutOk_n666.clade1.sub_for_phy.fasta` | 289 | Clade I SNP alignment |
| `MFGstep_onePerPt_mutOk_n666.clade3.sub_for_phy.fasta` | 168 | Clade III SNP alignment |
| `MFGstep_onePerPt_mutOk_n666.clade4.sub_for_phy.fasta` | 186 | Clade IV SNP alignment |

### FKS1 amino acid alignments — RECUR inputs (Fig. 2C-D, Supp. Table 4)

Large population dataset (`mfg_gwas_1perpt.mut_ok.Cauris_snpClusts_2025-09-22_All_pairedFq.FKS1_FKS2.clades_only.unique`). Per-clade FKS1 peptide alignments including an outgroup isolate (IFRC2087, Clade V, for clades I–IV; B11220, Clade II, for clade V), used as input to RECUR (`-st CODON12`). Per-clade ASR results were merged for Fig. 2C-D.

| File | n (incl. outgroup) | Description |
|------|--------------------|-------------|
| `mfg_gwas_1perpt.mut_ok....clade1_IFRC2087.FKS1.upper.fasta` | 1250 | Clade I FKS1 amino acid alignment + IFRC2087 outgroup (Clade V) |
| `mfg_gwas_1perpt.mut_ok....clade2_IFRC2087.FKS1.upper.fasta` | 29 | Clade II FKS1 amino acid alignment + IFRC2087 outgroup (Clade V) |
| `mfg_gwas_1perpt.mut_ok....clade3_IFRC2087.FKS1.upper.fasta` | 422 | Clade III FKS1 amino acid alignment + IFRC2087 outgroup (Clade V) |
| `mfg_gwas_1perpt.mut_ok....clade4_IFRC2087.FKS1.upper.fasta` | 259 | Clade IV FKS1 amino acid alignment + IFRC2087 outgroup (Clade V) |
| `mfg_gwas_1perpt.mut_ok....clade5_B11220.FKS1.upper.fasta` | 11 | Clade V FKS1 amino acid alignment + B11220 outgroup (Clade II) |

---

## Interspecific FKS/GSL2 — CodeML selection analyses

Alignments use MAFFT (`mafft_auto`) trimmed with ClipKit (`mafft_auto.clipkit`). Codon alignments are generated with PAL2NAL then trimmed to match the clipkit protein alignment (`CDS_pal2nal.trimmed`). PHYLIP format (`.phy`) is the CodeML seqfile; FASTA (`.fasta`) is provided for other tools.

**Clade nomenclature:** The CTG clade (*sensu lato*) includes *C. auris*, *C. haemulonii*, *C. lusitaniae*, *C. guilliermondii*, *C. albicans*, *C. dubliniensis*, *C. tropicalis*, and *C. famata* (*Debaryomyces hansenii*). The MDR clade (*sensu stricto*) refers to the subset *C. auris* + *C. haemulonii* + *C. lusitaniae*. *C. krusei* (*Pichia kudriavzevii*) is an outgroup to the CTG clade, used for rooting.

### Used in main text

#### Full FKS OrthoGroup — Saccharomycotina and basal fungal outgroups (Fig. 3A)

Includes basal taxa from across fungal diversity:

- **Basidiomycota** — Agaricomycotina: *Cryptococcus neoformans* (Cneo)
- **Ascomycota — Taphrinomycotina**: *Pneumocystis jirovecii* (Pjir)
- **Ascomycota — Saccharomycotina**:
  - Lipomycetaceae: *Lipomyces starkeyi* (Lsta)
  - Dipodascaceae: *Yarrowia lipolytica* (Ylip)
  - Pichiaceae: *Candida krusei* (Ckru; *Pichia kudriavzevii*)
  - Saccharomycetaceae: *Candida kefyr* (Ckef; *Kluyveromyces marxianus*), *Candida glabrata* (Cgla; *Nakaseomyces glabratus*), *Saccharomyces cerevisiae* (Scer)
  - Metschnikowiaceae: *Candida* (*Clavispora*) *lusitaniae* (Clus), *C. auris* (Cau), *Candida haemulonii* (Chae; *Candidozyma haemuli*)
  - Debaryomycetaceae: *Candida* (*Meyerozma*) *guillermondii* (Cgui), *Candida parapsilosis* (Cpar), *C. tropicalis* (Ctrop), *C. albicans* (Calb), *C. dubliniensis* (Cdub)

| File | Description |
|------|-------------|
| `OG0000063.basal_sacchos.gt48.full.noOG.mafft_auto.clipkit.fasta` | Trimmed protein alignment of OrthoGroup 0000063 (>48% occupancy, all taxa, no outgroup sequences); used to infer the full FKS phylogeny displayed in Fig. 3A |

#### FKS1 — CTG clade site and branch tests (Supp. Tables 7 & 8; Fig. 3B)

Tree inferred from the CTG clade + *C. krusei* alignment; *C. krusei* / *Pichia kudriavzevii* (Ckru) is the proximal outgroup to the CTG clade, used for rooting. CDS seqfile contains CTG clade taxa only. CodeML `CodonFreq = 2`, `icode = 8` (Candida CTG code). Site tests (M0, M1a, M2a, M7, M8, M8a) reported in Supp. Table 8; branch test results in Supp. Table 7.

| File | Description |
|------|-------------|
| `FKS1.interspecific_OF3.CTGclade_Ckru.renamed.mafft_auto.clipkit.fasta` | Trimmed protein alignment (CTG clade + *C. krusei*); used to infer the CodeML treefile |
| `FKS1.interspecific_OF3.CTGclade.renamed.mafft_auto.clipkit.fasta` | Trimmed protein alignment (CTG clade only); basis for CDS trimming |
| `FKS1.interspecific_OF3.CTGclade.renamed.CDS_pal2nal.trimmed.phy` | Trimmed codon alignment (PHYLIP); CodeML seqfile |
| `FKS1.interspecific_OF3.CTGclade.renamed.CDS_pal2nal.trimmed.fasta` | Trimmed codon alignment (FASTA) |

### Used in supplementary analyses

#### FKS1 — Saccharomycetes branch test (Supp. Table 7)

Subset of species with 2 FKS paralog pairs; *C. auris* branches are foreground. CodeML M0 (single ω) vs. M1 (free-ratio, one ω per branch).

| File | Description |
|------|-------------|
| `FKS1.interspecific_OF3.2pairs.renamed.mafft_auto.clipkit.fasta` | Trimmed protein alignment; used to infer the 2pairs phylogeny for CodeML |
| `FKS1.interspecific_OF3.2pairs.renamed.CDS_pal2nal.trimmed.phy` | Trimmed codon alignment (PHYLIP); CodeML seqfile |
| `FKS1.interspecific_OF3.2pairs.renamed.CDS_pal2nal.trimmed.fasta` | Trimmed codon alignment (FASTA) |

#### FKS1 — CTG clade excluding *C. guilliermondii* and *C. lusitaniae* (noCgui_noClus) branch tests (Supp. Table 7)

Sensitivity analysis dropping Cgui and Clus. Supp. Table 7 reports branch test results for FKS1 and FKS2 from this subset.

| File | Description |
|------|-------------|
| `FKS1.interspecific_OF3.CTGclade_noCgui_noClus.renamed.mafft_auto.clipkit.fasta` | Trimmed protein alignment; used for tree inference and CDS trimming |
| `FKS1.interspecific_OF3.CTGclade_noCgui_noClus.renamed.CDS_pal2nal.trimmed.phy` | Trimmed codon alignment (PHYLIP); CodeML seqfile |
| `FKS1.interspecific_OF3.CTGclade_noCgui_noClus.renamed.CDS_pal2nal.trimmed.fasta` | Trimmed codon alignment (FASTA) |

#### FKS2 (GSL2 ortholog) — CTG clade excluding *C. guilliermondii* and *C. lusitaniae* (noCgui_noClus) branch tests (Supp. Table 7)

FKS2 branch test results for the noCgui_noClus subset are reported alongside FKS1 in Supp. Table 7.

| File | Description |
|------|-------------|
| `GSL2.interspecific_OF3.CTGclade_noCgui_noClus.renamed.mafft_auto.clipkit.fasta` | Trimmed protein alignment (noCgui_noClus); used for tree inference and CDS trimming |
| `GSL2.interspecific_OF3.CTGclade_noCgui_noClus.renamed.CDS_pal2nal.trimmed.phy` | Trimmed codon alignment (PHYLIP); CodeML seqfile |
| `GSL2.interspecific_OF3.CTGclade_noCgui_noClus.renamed.CDS_pal2nal.trimmed.fasta` | Trimmed codon alignment (FASTA) |

### Results not shown in manuscript

#### FKS2 (GSL2 ortholog) — CTG clade site tests

> **Note:** Results not presented in the manuscript. The alignment was found to be saturated when branch testing was performed, invalidating the site test results.

| File | Description |
|------|-------------|
| `GSL2.interspecific_OF3.renamed.mafft_auto.clipkit.fasta` | Trimmed protein alignment (all species); used to infer the FKS2 phylogeny for CodeML |
| `GSL2.interspecific_OF3.CTGclade.renamed.mafft_auto.clipkit.fasta` | Trimmed protein alignment (CTG clade only); basis for CDS trimming |
| `GSL2.interspecific_OF3.CTGclade.renamed.CDS_pal2nal.trimmed.phy` | Trimmed codon alignment (PHYLIP); CodeML seqfile — CTG clade site tests |
| `GSL2.interspecific_OF3.CTGclade.renamed.CDS_pal2nal.trimmed.fasta` | Trimmed codon alignment (FASTA) |
