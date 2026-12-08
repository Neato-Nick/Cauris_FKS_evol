# Parallel evolution under constraint shapes echinocandin resistance in *Candida auris*

Nicholas C. Cauldron, Erika N. Dort, Garrett M. Weeks, P. David Rogers, Christina A. Cuomo

Data and code repository for population genomic analysis of *FKS* genes in *C. auris*.

* `scripts/`: Python and R scripts used to calculate selection statistics 
* `docs/`: Further documentation on usage of generalizable scripts.
* `alignments/` and `phylogenies/`: All nucleotide and protein alignments, and associated phylogenies, shown directly or used in presented analyses of the publication. Enter these folders to see READMEs explaining the purpose of each included file.
* `codeml_ctrls/`: Exemplar control files used to run CODEML.
* `GWAS_sample_metadata.tsv`: Metadata for samples used in GWAS (n=678). The column `MIC_source` indicates whether the MIC was extracted from the cited paper (“reported”), received from direct communication (“provided”), or determined for this study (“generated”). Echinocandin susceptibility test results provided to study authors are omitted here, as indicated with a dash.
* `Selection_analysis_metadata.tsv`: Metadata for samples used in selection analysis (n=22385).
