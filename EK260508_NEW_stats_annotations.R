library(readxl)
library(data.table)
library(dplyr)
library(purrr)
library(tidyr)
library(stringr)
library(IRanges)
library(rtracklayer)


### FUNCTIONS ###
collapse_study <- function(df) {
  df %>%
    group_by(study, variant_id) %>%
    summarise(significance = max(significance),
              .groups = "drop")
}


### SET UP DATA ###
file_path <- "V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/Variants/mpra_new_masterfiles_28042026.xlsx"

# Get sheet names (= studies)
study_names <- excel_sheets(file_path)

# Read all sheets into a named list
df_list <- map(study_names, ~ read_excel(file_path, sheet = .x, col_types = "text"))
names(df_list) <- study_names

# Combine into one file
df_combined <- imap_dfr(df_list, function(df, name) {
  df %>%
    mutate(study = name)
})

df_combined <- df_combined %>%
  mutate(significance = as.numeric(if ("significance" %in% colnames(.)) significance else NA),
         fragment_length = as.numeric(if ("fragment_length" %in% colnames(.)) fragment_length else NA),
         logFC = as.numeric(if ("logFC" %in% colnames(.)) logFC else NA))

# collapse based on variant id and study
df_global <- collapse_study(df_combined)


### GET STATS ###
# variants tested and significant in number of studies
df_stats <- df_global %>%
  group_by(variant_id) %>%
  summarise(N_tested = n(),
            N_significant = sum(significance))

table(df_stats$N_tested)
table(df_stats$N_significant)


### ANNOTATE WITH REGULATORY REGIONS ###
an_path <- "V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/"

# prepare file
df_global <- df_stats %>%
  separate_wider_delim(cols = variant_id, delim = ":", names = c("CHR", "POS", "REF", "ALT"), 
                       cols_remove = FALSE, too_few = "align_end")

df_annot <- df_global[!is.na(df_global$POS), ]
df_range <- GRanges(seqnames = Rle(df_annot$CHR), 
                    ranges=IRanges(start=as.numeric(df_annot$POS), width =1)) 
df_range$variant_id <- df_annot$variant_id

# TFBS



# DHS, NPC
n <- fread(paste0(an_path, "DHS/ENCFF818JZS_DHS_2018_hg19_NPC.bed"))
names(n) <- c("chr", "start", "end", "V4", "V5", "V6", "V7", "V8", "V9")
nr <- GRanges(seqnames=Rle(n$chr), ranges = IRanges(start=n$start, end=n$end))

closest <- distanceToNearest(df_range, subject = nr)
df_range$NPC_broadpeak_DHS_dist <- NA
df_range$NPC_broadpeak_DHS_dist[queryHits(closest)] <- mcols(closest)$distance

rm(n)
rm(nr)

# Active enhancers, NPC
chromhmm <- fread(paste0(an_path, "ROADMAP/E009_25_imputed12marks_dense.bed.gz"), skip=1)
names(chromhmm) <- c("chrom", "start", "end", "mark", "score", "strand", "thickStart", "thickEnd", "itemRgb")

hmm_range <- GRanges(seqnames=Rle(chromhmm$chrom),
                     ranges=IRanges(start=chromhmm$start, end = chromhmm$end))
hmm_range$chromHMM_mark <- chromhmm$mark

ov <- findOverlaps(df_range, hmm_range)
ov_raqtls <- df_range[queryHits(ov)]
ov_hmm <- hmm_range[subjectHits(ov)]
ov_raqtls$chromHMM_mark <- ov_hmm$chromHMM_mark

hit <- as.data.table(ov_raqtls)
hit <- hit %>%
  mutate(chromHMM_region = ifelse(hit$chromHMM_mark == "1_TssA" | hit$chromHMM_mark == "2_PromU", "TSS_Promoter",
                                  ifelse(hit$chromHMM_mark == "13_EnhA1" | hit$chromHMM_mark == "14_EnhA2", "Active_Enhancer", "Other")))

cols <- c("variant_id", "chromHMM_mark", "chromHMM_region")
hmm <- select(hit, all_of(cols))
hmm <- aggregate(. ~ variant_id, hmm, FUN = paste, collapse=",")

rm(chromhmm)
rm(hit)
rm(hmm_range)

### MAKE FINAL FILE ###
dt <- as.data.table(df_range)

# add chromhmm and tfbs columns
dt <- merge(dt, hmm, by = "variant_id", all.x=TRUE)

# add yes no columns
dt <- dt %>%
  mutate(E009_promoter = ifelse(base::grepl("TSS_Promoter",dt$chromHMM_region), "1", "0")) %>%
  mutate(E009_enhancer = ifelse(base::grepl("Active_Enhancer",dt$chromHMM_region), "1", "0")) %>%
  mutate(NPC_broadpeak_DHS = ifelse(NPC_broadpeak_DHS_dist == 0, "1", "0")) 


### STATS AFTER ANNOTATION ###
df_merge <- merge(df_stats, dt, by = "variant_id", all.x = TRUE)
df_merge$replicated <- ifelse(df_merge$N_significant > 1, "replicated", 
                              ifelse(df_merge$N_significant == 0, "not significant", "not replicated"))

table(df_merge$replicated, df_merge$E009_enhancer)
table(df_merge$replicated, df_merge$E009_promoter)
table(df_merge$replicated, df_merge$NPC_broadpeak_DHS)


