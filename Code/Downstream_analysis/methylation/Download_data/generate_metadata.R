### Formating metadata from GSE223817_series_matrix.txt

## We pre-process processed the files, each file will be column

files_var=list.files( "/krummellab/data1/immunox/XREP1a/methylation/data_met/GEO/",
                     full.names = T )

read_get_data=function(f) {
  ## Read each file as a df, convert to character and format
  f1=read.delim(f, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  f1=(as.character(f1[1,])) ## Convert to vector
  f1=f1[-1]
  f1 <- sub(".*: ?", "", f1) ## Parse the name
  
}

read_get_names=function(f) {
  ## Read each file as a df get the name 
  f1=read.delim(f, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  f1=(as.character(f1[1,])) ## Convert to vector
  f1 <- sub(":.*", "", f1)
  
}

## Format column names
df_names <- lapply(files_var, read_get_names)
df_names=unique(unlist(df_names))
df_names=df_names[-1]

## Now generate dataframe 
df_list <- lapply(files_var, read_get_data)
names(df_list)=df_names
meta_info <- as.data.frame(df_list)

## Add the sample name 
samples <- paste0("Sample", "_" ,1:(nrow(meta_info)))
meta_info$Sample_ID=samples

##Save 
write_csv(meta_info,
          "/krummellab/data1/immunox/XREP1a/methylation/data_met/metadata.csv",col_names = T)
