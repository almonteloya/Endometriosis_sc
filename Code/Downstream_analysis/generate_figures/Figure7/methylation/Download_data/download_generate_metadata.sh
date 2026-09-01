### Get data from methylation and process metadata

cd /krummellab/data1/immunox/XREP1a/methylation/data_met/
  
## --- Download data
## M values
wget https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE223817&format=file&file=GSE223817%5FEndo%5FNormalised%5FM%5FValues%2Etxt%2Egz
# Metadata
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223817/matrix/GSE223817_series_matrix.txt.gz   

###-- Preprocess Metadata
less GSE223817_series_matrix.txt | grep "\!Sample_source_name_ch1" > name_samples.txt 
## They are ordered (sample 1 is data point 1)
less GSE223817_series_matrix.txt | grep "\!Sample_characteristics_ch1" > characteristic_samples.txt

## Each line is a column, we can generate files
count=1
while IFS= read -r line
do
# Create a file for each line 
filename="variable${count}.txt"
echo "$line" > "$filename"
((count++))
done < characteristic_samples.txt

## Now we have diffrent files, we combine using R
Rscript generate_meta.R

### The output is a csv with the info
