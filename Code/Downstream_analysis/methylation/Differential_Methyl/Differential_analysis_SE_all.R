##-- Differentially methylated probes -- Secretory
## Ana Laura Almonte

.libPaths("~/R/methylation")
.libPaths()

library("IlluminaHumanMethylationEPICanno.ilm10b4.hg19")
library(limma)
library(SmartSVA)


dir_in ="/krummellab/data1/immunox/XREP1a/methylation/data_met/"
dir_out="/krummellab/data1/immunox/XREP1a/methylation/DifMeth2/"

## M_values normalized final
print("*** Reading data ****")
M_data=read.table(file=paste0(dir_in,"GSE223817_Endo_Normalised_M_Values.txt"),
                  header = T,sep = "\t",row.names =1)
HIF_Mdata_clean <- na.omit(M_data)  ## There were some NA 
rm(M_data)
gc()


###--- metadata
metadata=read.csv(paste0(dir_in,"metadata.csv"))

### Add ids
metadata$s_id <- paste0("Sample_", 1:984) ## same as Mvalues
####---- remove samples that overlap with sc
sc_data_ids=c("Sample_17" , "Sample_80",  "Sample_134",
              "Sample_142", "Sample_698" ,"Sample_822")
metadata_selected_ids=metadata$s_id[!(metadata$s_id %in%  sc_data_ids)]
##Subset
metadata = metadata[metadata$s_id %in% metadata_selected_ids,]
HIF_Mdata_clean=HIF_Mdata_clean[metadata$s_id]

###------
CP= c("ESE","MSE","LSE", "SE")

run_diff=function(cycle_phase){
  print(paste("***Processing",cycle_phase))
  ## Selecting only one phase
  filtered_metadata=metadata[metadata$cycle.phase==cycle_phase,]
  M_data_phase=HIF_Mdata_clean[,filtered_metadata$Sample_ID]
  #------ Run SVA 
  print("*** Running SVA ****")
  regressme <- data.frame(filtered_metadata$disease.state,
                          filtered_metadata$recruiment,filtered_metadata$batch,
                          filtered_metadata$euro)
  colnames(regressme) <-c("Endometriosis_Yes_No_",
                          "recruiment","batch","race")
  
  mod <- model.matrix(~Endometriosis_Yes_No_ , data=regressme)
  mod_0 <- model.matrix(~1, data=regressme)
  Y.r <- t(resid(lm(t(M_data_phase) ~ Endometriosis_Yes_No_, data=regressme)))
  n.sv <- EstDimRMT(Y.r, FALSE)$dim + 1 
  svaout <- smartsva.cpp(as.matrix(M_data_phase),n.sv=n.sv, mod, mod_0)
  svaout_sv <- svaout$sv
  saveRDS(svaout_sv,paste0(dir_out,cycle_phase,"_sva.RDS"))
  rownames(svaout_sv)<-colnames(M_data_phase)
  
  ####----### Test all 
  print("*** Testing ****")
  regressme <- data.frame(filtered_metadata$disease.state,
                          svaout_sv)
  colnames(regressme)[1] <- "Endometriosis_Yes_No_"
  # Design matrix with no intercept
  mymod <- model.matrix(~0 + Endometriosis_Yes_No_+., regressme)
  # Define contrast: Yes vs No
  contrast.matrix <- makeContrasts(Yes_vs_No = Endometriosis_Yes_No_Endometriosis - Endometriosis_Yes_No_Control,
                                   levels = mymod)
  # Fit model
  fit <- lmFit(M_data_phase, mymod)
  fit2 <- contrasts.fit(fit, contrast.matrix)
  fit2 <- eBayes(fit2)
  table_cpg=topTable(fit2, number = Inf)
  saveRDS(table_cpg,paste0(dir_out,cycle_phase,"_CPG.RDS"))
}

lapply(CP, run_diff)