library(dplyr)
library(tidyr)
library(stringr)
library(data.table)

# Read in previously made file
df <- fread("V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/Variants/for-masterfile/rummel2023_for-masterfile.txt")

# Extract all unique cell types (excluding "non_signif")
all_cell_types <- df %>%
  filter(!is.na(significant_in)) %>%
  mutate(significant_in = str_split(significant_in, pattern = ",\\s*")) %>%
  unnest(significant_in) %>%
  mutate(significant_in = str_trim(significant_in)) %>%
  filter(significant_in != "non_signif") %>%
  distinct(significant_in) %>%
  pull(significant_in)

# Create full variant × cell type grid
expanded_df <- df %>%
  select(-significant_in) %>%
  crossing(cell_type = all_cell_types)

# Long format of significant = 1
df_long <- df %>%
  filter(!is.na(significant_in)) %>%
  mutate(significant_in = str_split(significant_in, pattern = ",\\s*")) %>%
  unnest(significant_in) %>%
  mutate(significant_in = str_trim(significant_in)) %>%
  filter(significant_in != "non_signif") %>%
  rename(cell_type = significant_in) %>%
  mutate(significance = 1) %>%
  select(c(snp_info_refbased, significance, cell_type))

# Join and fill missing with 0
final_df <- expanded_df %>%
  left_join(df_long, by = c("snp_info_refbased", "cell_type")) %>%
  mutate(significance = ifelse(is.na(significance), 0, significance))

final_df <- unique(final_df)

# Save the final data frame
fwrite(final_df, 
        "V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/rummel2023_temp.txt", 
        sep = "\t", quote = FALSE, row.names = FALSE)