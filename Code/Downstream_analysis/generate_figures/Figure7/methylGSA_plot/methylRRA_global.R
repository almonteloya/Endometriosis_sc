#-- MethylGSEA
## Methyl methylRRA global
## Ana Laura Almonte

## R version 4.5
.libPaths("~/R/methylGSA")
.libPaths()

library("IlluminaHumanMethylationEPICanno.ilm10b4.hg19")
library(methylGSA)

dir_in ="~//DifMeth2/"
dir_out ="~/methylGSA2/"
dir.create(dir_out)

CPG_files=list.files(path=dir_in,pattern = "CPG",full.names = T)
CPG_files_names=list.files(path=dir_in,pattern = "CPG",full.names = F)
CPG_files_names
cpg_result = lapply(CPG_files, readRDS)


run_methylRRA = function(table_results,name_file){
  cpg_pval=table_results$P.Value
  names(cpg_pval)=row.names(table_results)
  
  res_rra = methylRRA(cpg.pval = cpg_pval, method = "GSEA",  array.type = "EPIC",
                   maxsize = 800)
  saveRDS(res_rra,paste0(dir_out,"GSEA_",name_file))
  
 
}


for (i in 1:length(cpg_result)) {
  run_methylRRA(cpg_result[[i]],CPG_files_names[[i]])
}
