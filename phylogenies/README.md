# Phylogenies

---

## *C. auris* GWAS FKS1 — clade phylogenetics

### Whole-genome SNP phylogenies — TreeTime inputs (Fig. 1B-D, Table 2, Supp. Table 3)

Small population dataset (`MFGstep_onePerPt_mutOk_n666`). Unrooted FastTree trees (`-nt -gtr`) from whole-genome SNP alignments (variable sites only, 1 isolate per patient, hypermutator-FKS filtered). Branch support values are FastTree local SH-like values (0–1 scale). Passed as `--tree` to `treetime ancestral --aa` for FKS1 ancestral state reconstruction.

| File | n | Description |
|------|---|-------------|
| `MFGstep_onePerPt_mutOk_n666.clade1.sub_for_phy.nwk` | 289 | Clade I unrooted FastTree phylogeny |
| `MFGstep_onePerPt_mutOk_n666.clade3.sub_for_phy.nwk` | 168 | Clade III unrooted FastTree phylogeny |
| `MFGstep_onePerPt_mutOk_n666.clade4.sub_for_phy.nwk` | 186 | Clade IV unrooted FastTree phylogeny |

### Bifurcating trees — RECUR inputs (Fig. 2C-D, Supp. Table 4)

Large population dataset (`mfg_gwas_1perpt.mut_ok.Cauris_snpClusts_2025-09-22_All_pairedFq.FKS1_FKS2.clades_only.unique`). Outgroup-rooted bifurcating FastTree trees (polytomies resolved with ETE3 `resolve_polytomies`). Outgroup isolate is IFRC2087 (Clade V) for clades I–IV and B11220 (Clade II) for clade V. Used as input to RECUR (`-st CODON12`). Per-clade ASR results were merged for Fig. 2C-D.

| File | n (incl. outgroup) | Description |
|------|--------------------|-------------|
| `mfg_gwas_1perpt.mut_ok....clade1_IFRC2087.sub_for_phy.bifurcating.nwk` | 1250 | Clade I bifurcating tree + IFRC2087 outgroup (Clade V) |
| `mfg_gwas_1perpt.mut_ok....clade2_IFRC2087.sub_for_phy.bifurcating.nwk` | 29 | Clade II bifurcating tree + IFRC2087 outgroup (Clade V) |
| `mfg_gwas_1perpt.mut_ok....clade3_IFRC2087.sub_for_phy.bifurcating.nwk` | 422 | Clade III bifurcating tree + IFRC2087 outgroup (Clade V) |
| `mfg_gwas_1perpt.mut_ok....clade4_IFRC2087.sub_for_phy.bifurcating.nwk` | 259 | Clade IV bifurcating tree + IFRC2087 outgroup (Clade V) |
| `mfg_gwas_1perpt.mut_ok....clade5_B11220.sub_for_phy.bifurcating.nwk` | 11 | Clade V bifurcating tree + B11220 outgroup (Clade II) |

---

## Interspecific FKS/GSL2 — CodeML selection analyses

Phylogenies inferred with RAxML-NG (1000 bootstrap replicates, `raxmlng_b1000`) from clipkit-trimmed protein alignments, used as treefiles for CodeML selection analyses and figures.

Tree filename suffixes:
- `.bestTree` — unrooted ML best tree
- `.bestTree.rt_mp` — midpoint-rooted best tree (used as CodeML treefile when no outgroup available)
- `.bestTree.rt_fixed` — outgroup-rooted best tree, fixed for CodeML
- `.bestTree.rt` — rooted best tree (pruned from full-set tree)
- `.supportFBP` — best tree topology with Felsenstein bootstrap proportions (FBP) mapped
- `.supportTBE` — best tree topology with transfer bootstrap expectation (TBE) mapped

**Clade nomenclature:** The CTG clade (*sensu lato*) includes *C. auris*, *C. haemulonii*, *C. lusitaniae*, *C. guilliermondii*, *C. albicans*, *C. dubliniensis*, *C. tropicalis*, and *C. famata* (*Debaryomyces hansenii*). The MDR clade (*sensu stricto*) refers to the subset *C. auris* + *C. haemulonii* + *C. lusitaniae*. *C. krusei* (*Pichia kudriavzevii*) is an outgroup to the CTG clade, used for rooting.

### Used in main text

#### Full FKS OrthoGroup — Saccharomycotina and basal fungal outgroups (Fig. 3A)

Approximately 38 taxa; inferred with the PMSF model in IQ-TREE. Includes basal taxa from across fungal diversity:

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
| `OG0000063.basal_sacchos.gt48.full.MULTIOUT.pmsf.treefile` | Full FKS protein phylogeny; displayed in Fig. 3A |

#### FKS1 — CTG clade site and branch tests (Supp. Tables 7 & 8; Fig. 3B)

Tree inferred from the CTG clade + *C. krusei* alignment; *C. krusei* / *Pichia kudriavzevii* (Ckru) is the proximal outgroup to the CTG clade, used for rooting. The branch mutation test results on this tree are shown in Fig. 3B; LRT results are in Supp. Table 7. Site tests (M2a vs. M1a; M8 vs. M8a) are in Supp. Table 8.

| File | Description |
|------|-------------|
| `FKS1.interspecific_OF3.CTGclade_Ckru.renamed...bestTree.rt_fixed` | Ckru-rooted best tree; CodeML treefile for site and branch tests |
| `FKS1.interspecific_OF3.CTGclade_Ckru.renamed...supportFBP` | FBP bootstrap-support tree |
| `FKS1.interspecific_OF3.CTGclade_Ckru.renamed...supportTBE` | TBE bootstrap-support tree |

### Used in supplementary analyses

#### FKS1 — Saccharomycetes branch test (Supp. Table 7)

Subset of species with 2 FKS paralog pairs. CodeML M0 (single ω, null) vs. M1 (free-ratio, one ω per branch; alternative), `CodonFreq = 7`.

| File | Description |
|------|-------------|
| `FKS1.interspecific_OF3.2pairs.renamed...bestTree.rt_mp` | Midpoint-rooted best tree; CodeML treefile for M1 run |
| `FKS1.interspecific_OF3.2pairs.renamed...bestTree` | Unrooted best tree; CodeML treefile for M0 run |
| `FKS1.interspecific_OF3.2pairs.renamed...supportFBP` | FBP bootstrap-support tree |
| `FKS1.interspecific_OF3.2pairs.renamed...supportTBE` | TBE bootstrap-support tree |

#### FKS1 — CTG clade excluding *C. guilliermondii* and *C. lusitaniae* (noCgui_noClus) branch tests (Supp. Table 7)

Sensitivity analysis dropping Cgui and Clus. Supp. Table 7 reports branch test results for FKS1 and FKS2 from this subset.

| File | Description |
|------|-------------|
| `FKS1.interspecific_OF3.CTGclade_noCgui_noClus.renamed...bestTree.rt_mp` | Midpoint-rooted best tree; CodeML treefile |
| `FKS1.interspecific_OF3.CTGclade_noCgui_noClus.renamed...supportFBP` | FBP bootstrap-support tree |
| `FKS1.interspecific_OF3.CTGclade_noCgui_noClus.renamed...supportTBE` | TBE bootstrap-support tree |

#### FKS2 (GSL2 ortholog) — CTG clade excluding *C. guilliermondii* and *C. lusitaniae* (noCgui_noClus) branch tests (Supp. Table 7)

FKS2 branch test results for the noCgui_noClus subset are reported alongside FKS1 in Supp. Table 7.

| File | Description |
|------|-------------|
| `GSL2.interspecific_OF3.CTGclade_noCgui_noClus.renamed...bestTree.rt_mp` | Midpoint-rooted best tree; CodeML treefile |
| `GSL2.interspecific_OF3.CTGclade_noCgui_noClus.renamed...supportFBP` | FBP bootstrap-support tree |
| `GSL2.interspecific_OF3.CTGclade_noCgui_noClus.renamed...supportTBE` | TBE bootstrap-support tree |

### Results not shown in manuscript

#### FKS2 (GSL2 ortholog) — CTG clade site tests

> **Note:** Results not presented in the manuscript. The alignment was found to be saturated when branch testing was performed, invalidating the site test results.

| File | Description |
|------|-------------|
| `GSL2.interspecific_OF3.renamed...bestTree.rt` | Rooted best tree (inferred from full FKS2 species set); CodeML treefile for CTG clade site tests |
| `GSL2.interspecific_OF3.renamed...supportFBP` | FBP bootstrap-support tree |
| `GSL2.interspecific_OF3.renamed...supportTBE` | TBE bootstrap-support tree |
