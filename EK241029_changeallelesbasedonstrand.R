library(data.table)
library(dplyr)
library(rtracklayer)

# prepare gencode file
an_path <- "/gpfs/home6/ekoornstra/resources/"
gc <- rtracklayer::import(paste0(an_path, "gencode.v19.annotation.gtf.gz"))
gc <- as.data.table(gc)
gc <- gc %>% 
      select(all_of(c("gene_name", "strand"))) %>%
      distinct(gene_name, .keep_all = TRUE)


# add information to snp file
df <- fread("/gpfs/home6/ekoornstra/neurompra/files_to_convert/Choudhury2023_S3_to_convert.txt")

a <- merge(df, gc, by.x="GeneName", by.y="gene_name", all.x=TRUE)


# fix alleles so they match the rsID
# option when the alleles are in the file
a <- a %>%
    mutate(ref = ifelse(a$strand == "+", a$ref_tested,
                  ifelse(a$strand == "-" & a$ref_tested == "A", "T",
                  ifelse(a$strand == "-" & a$ref_tested == "C", "G",
                  ifelse(a$strand == "-" & a$ref_tested == "G", "C", "A"))))) %>%
    mutate(alt = ifelse(a$strand == "+", a$alt_tested,
                  ifelse(a$strand == "-" & a$alt_tested == "A", "T",
                  ifelse(a$strand == "-" & a$alt_tested == "C", "G",
                  ifelse(a$strand == "-" & a$alt_tested == "G", "C", "A")))))           

# option when only a specific set of alleles is tested
a <- a %>%
    mutate(ref = ifelse(a$strand == "+", "A", "T")) %>%
    mutate(alt = ifelse(a$strand == "+", "G", "C"))  # in this case there are only A to G conversions tested

                  
# save file
fwrite(a, "/gpfs/home6/ekoornstra/neurompra/files_to_convert/CChoudhury2023_S3_converted-alleles_to_convert.txt", sep='\t', quote=FALSE, row.names=FALSE)
