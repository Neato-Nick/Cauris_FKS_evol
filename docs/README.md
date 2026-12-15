# docs/

Reference documents, tutorials, and analytical reports for the FKS selection
analysis pipeline.

| Document | Scripts / tools covered | Type |
|----------|------------------------|------|
| [identify_gene_variants.md](identify_gene_variants.md) | `scripts/identify_gene_variants.R` | Reference / tutorial for the per-gene amino acid variant haplotyping script: inputs, CLI options, and outputs. |
| [nei_gojobori_sites.md](nei_gojobori_sites.md) | `scripts/nei_gojobori_sites.py` | Reference for the script that computes synonymous and nonsynonymous site counts per codon using the Nei-Gojobori (1986) method. |
| [reproduce_pn_ps_normalized_plot.md](reproduce_pn_ps_normalized_plot.md) | `scripts/compute_pn_ps_dn_ds.py`, `scripts/nei_gojobori_sites.py`, `scripts/identify_gene_variants.R`, `scripts/merge_recur_clades.py`, `scripts/resolve_polytomies.py`, `scripts/plot_pn_ps_nummuts_normalized.R`; also FastTree, TreeTime, RECUR, bcftools, SnpSift | End-to-end reproduction guide for the normalized pN/pS lollipop figure, tracing every input and pipeline step. |
