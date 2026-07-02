library(data.table)
library(tidyverse)
library(GenomicRanges)
library(rtracklayer) # to import the chain

# paths
inpath <- "/gpfs/home6/ekoornstra/neurompra/files_to_convert/"
outpath <- "/gpfs/home6/ekoornstra/neurompra/converted_files/"
filename <- "Mulvey2021_bitbucket"
chain <- import.chain("/home/ekoornstra/resources/hg38ToHg19.over.chain")

# run settings
rsid_conversion <- TRUE
build_conversion <- FALSE


# conversion of rsid to coordinates 
# you must have run the grep section below. note: to do this you need a file containing only the rsids. rsidlist and coordinatelist names are replaced by the actual file names "matoba2020_rsidlist"

# zcat "/projects/AdamsLab/Projects/sure/resources/SNPs/281024_multiallelic_split_hg19.txt.gz" | grep -Fwf "/gpfs/home6/ekoornstra/neurompra/files_to_convert/rsidlist.txt" > 
#		"/gpfs/home6/ekoornstra/neurompra/files_to_convert/coordinatelist.txt"

if (rsid_conversion == TRUE) {
	ids <- fread(paste0(inpath, filename, "_to_convert.txt"))
	conv <- fread(paste0(inpath, filename, "_coordinatelist.txt"))
	
	conv <- conv %>% separate(coords, c("chrom", "pos_hg19"), sep="_") # split the coords column
	conv <- conv %>% 
		group_by(rsID) %>% 
		mutate(observed_alleles = paste(observed_alleles, collapse=",")) %>% 
		distinct()
	names(conv) <- c("chrom", "pos_hg19", "rsID", "reference", "alternative")
	
	df <- merge(ids, conv, by="rsID", all.x=TRUE)
	
	fwrite(df, paste0(outpath, name, "_rsid-hg19_conversion.txt"), quote = FALSE, row.names = FALSE, sep = "\t")

}



# conversion of hg38 to hg19
if (build_conversion == TRUE) {
	df <- fread(paste0(inpath, filename, "_to_convert.txt"))
	
	df$coords_hg38 <- paste0(df$chrom, "_", df$pos) # to merge the files
	
	rs_hg38 <- GRanges(seqnames = Rle(df$chrom),
						ranges=IRanges(df$pos))
	rs_hg38$coords_hg38 <- df$coords_hg38
	
	rs_hg19 <- liftOver(rs_hg38, chain) # liftover the coordinates
	
	rs_hg19 <- unlist(rs_hg19)
	hg19 <- as.data.table(rs_hg19)
	hg19 <- select(hg19, all_of(c("seqnames", "start", "coords_hg38")))
	names(hg19) <- c("chrom", "pos_h19", "coords_hg38")
	
	a <- merge(df, hg19, by = "coords_hg38", all.x=TRUE)

	fwrite(hg19, paste0(outpath, name, "_hg38-hg19_conversion.txt"), quote = FALSE, row.names = FALSE, sep = "\t")

}

