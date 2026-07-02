library(readxl)
library(dplyr)
library(purrr)
library(tidyr)
library(stringr)
library(ggplot2)
library(data.table)
library(UpSetR)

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
  mutate(
    significance = as.numeric(if ("significance" %in% colnames(.)) significance else NA),
    fragment_length = as.numeric(if ("fragment_length" %in% colnames(.)) fragment_length else NA),
    logFC = as.numeric(if ("logFC" %in% colnames(.)) logFC else NA)
  )

df_combined <- df_combined %>%
  mutate(cell_group = case_when(str_detect(cell_type, "NSC|NPC") ~ "NPC/NSC",
                                str_detect(cell_type, "HEK293") ~ "HEK293",
                                str_detect(cell_type, "SY5Y") ~ "SH-SY5Y",
                                TRUE ~ "other"),
         admission_group = case_when(str_detect(admission, "AAV|episomal|transfected") ~ "episomal",
                                     str_detect(admission, "lentiviral") ~ "lentiviral",
                                     TRUE ~ "other")
  )

### METADATA ###
study_meta <- df_combined %>%
  group_by(study) %>%
  summarise(
    admission_group = first(admission_group),   # lenti / episomal
    promoter = first(promoter),
    orf = first(orf),
    fragment_length = first(fragment_length),
    average_barcode = first(avg_bc),
    tool = first(tool),
    .groups = "drop"
  )

                      
### METADATA PLOTS ###
study_meta # view so you can make the dts below

# Non-continuous variables
var_df <- data.table(
  category = c("admission", "admission", "admission",
               "promoter", "promoter",
               "ORF", "ORF", "ORF", "ORF",
               "processing", "processing", "processing"),
  subcategory = c("Episomal", "Lentiviral", "unknown",
                  "minP", "miniP",
                  "GFP", "dsRed", "Luciferase-like", "Fragment",
                  "mpralm", "MPRAnalyze", "other"),
  count = c(5, 3, 3,
            10, 1,
            4, 2, 4, 1,
            3, 4, 4)
)

varplot <- ggplot(var_df, aes(x = count, y = subcategory, fill = category)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~ category, scales = "free_y", space = "free_y", ncol = 1, strip.position = "left") +
  labs(x = "Number of studies", y = "") +
  theme_bw() +
  theme(strip.background = element_blank(), strip.placement = "outside", 
        legend.position = "none")

# Continuous variables
study_meta$average_barcode <- as.numeric(study_meta$average_barcode)

                       count_df <- study_meta %>%
  pivot_longer(cols = c("fragment_length", "average_barcode"),
               names_to = "Category",
               values_to = "Count")

countplot <- ggplot(count_df, aes(x = Count, y = Category, fill = Category)) +
  geom_boxplot() +
  geom_jitter() +
  labs(x = "Value (length or count)", y = "") +
  theme_bw() +
  theme(legend.position = "none")

                       
### STATS ###
summary_df <- unique(df_combined[, c("variant_id", "study")])
sig_df <- df_combined[, c("variant_id", "study", "significance")]

# Total number of tested variants (shared and unique)
summary_df <- summary_df %>% 
  group_by(variant_id) %>% 
  summarize(n_studies = n())

# Number of variants tested in more than one study
summary_df <- summary_df[summary_df$n_studies > 1, ]

# Significant variants among the shared tested variants
sig <- unique(sig_df[sig_df$variant_id %in% summary_df$variant_id & sig_df$significance == 1, ])

sig_sum <- sig %>% 
  group_by(variant_id) %>% 
  summarize(n_studies = n())

# Significant variants that are significant in more than one study
sig_sum[sig_sum$n_studies > 1, ]

# How many significant variants are always significant
sig_t <- unique(sig_df[sig_df$variant_id %in% summary_df$variant_id, ])
sig_t <- sig_t[sig_t$variant_id %in% sig$variant_id, ]

sig_t <- sig_t %>%
  group_by(variant_id, study) %>%
  summarize(significance = max(significance), .groups = "drop")

sig_t <- sig_t %>%
  group_by(variant_id) %>%
  summarize(
    n_tested = n(),
    n_signif = sum(significance),
    tested_is_sig = n_tested == n_signif,
    .groups = "drop")

table(sig_t$n_tested, sig_t$n_signif)
table(sig_t$tested_is_sig)

                       
### UPSET PLOT ##
# prepare file
sig_list <- list()
for(i in seq_along(sig$study)) {
  entry <- sig %>%
    filter(study == sig$study[i]) %>%
    pull(variant_id)
  sig_list[[sig$study[i]]] <- entry
}

# make plot
upset(fromList(sig_list), order.by = "freq", 
      nintersects = 65, nsets = 8)









