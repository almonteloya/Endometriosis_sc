## Downstream analysis 

Downstream analysis was divided in generate_data and generate figures. 

**Generate data**: General analysis used across several celltypes, including annotation, cell subset, DEG, and extra analysis. 


#### Broad annotation: 

First broad annotation based on Single-cell transcriptomic atlas of the human endometrium during the menstrual cycle (2020) by Wanxin et al. 

See: SingleR

Annotation of other subtypes were based on specific markers (see STable 2)

Note: After sub-setting cells and filtering, the output is three extra seurat objects:

* All cells (broad cell types)

* only Mesynchemal (subset)

* Only epithelial cells (subset)

* Only immune cells (subset)

These objects were then used for downstream analysis for both broad and specific cell types for immune, stromal fibroblast, perivascular, ciliated and unciliated epithelia. Endothelial cell analyis were performed based on object containing all cells.

#### Differential gene expression 

See: Code/Downstream_analysis/generate_data/DEG_analysis/

#### Pathway enrichment:

See: Code/Downstream_analysis/generate_data/GSEA_analysis/

#### extra_analysis:

Code/Downstream_analysis/generate_data/extra_analysis/



**Generate figures**: Code to generate the plots for most figures, including main and supplemental. 


