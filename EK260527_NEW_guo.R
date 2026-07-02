library(readxl)
library(dplyr)
library(purrr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)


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




### CELL TYPE GROUPINGS ###
df_combined <- df_combined %>%
  mutate(cell_group = case_when(str_detect(cell_type, "NSC|NPC") ~ "NPC/NSC",
                                str_detect(cell_type, "HEK293") ~ "HEK293",
                                TRUE ~ "other"),
         admission_group = case_when(str_detect(admission, "AAV|episomal") ~ "episomal",
                                     str_detect(admission, "lentiviral") ~ "lentiviral",
                                     TRUE ~ "other")
  )


### SELECT GUO ###
guo <- df_combined[df_combined$study == "guo", ]
guo_s <- df_combined[df_combined$study == "guo" & df_combined$significance == 1, ]

# Determine whether each variant is unique or shared
variant_class <- guo_s %>%
  group_by(variant_id) %>%
  summarise(n_celltypes = n_distinct(cell_type)) %>%
  mutate(category = case_when(n_celltypes == 1 ~ "1",
                              n_celltypes == 2 ~ "2",
                              n_celltypes == 3 ~ "3",
                              n_celltypes == 4 ~ "4",
                              n_celltypes >= 5 ~ "5+"))

plot_df <- guo_s %>%
  left_join(variant_class, by = "variant_id")

# Count variants per cell type and category
summary_df <- plot_df %>%
  group_by(cell_type, category) %>%
  summarise(n_variants = n_distinct(variant_id), .groups = "drop")

summary_df$category <- factor(summary_df$category, levels = c("1", "2", "3", "4", "5+"))

# Create stacked barplot
ggplot(summary_df, aes(x = cell_type, y = n_variants, fill = category)) +
  geom_bar(stat = "identity") +
  scale_fill_brewer(palette = "Set2", name = "# significant cell types") +
  theme_bw() +
  labs(x = "Cell type", y = "Number of significant variants") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


ggplot(summary_df, aes(x = cell_type, y = n_variants, fill = category)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_brewer(palette = "Set2", name = "# significant cell types") +
  theme_bw() +
  labs(x = "Cell type", y = "Percentage of significant variants") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")


### POSTIIVE RATE FOR GUO CELL TYPES ###
# First study of the pair 
df_discovery <- df_combined %>%
  filter(study != "guo") %>%
  group_by(study, variant_id, tool, admission_group) %>%
  summarise(significance = max(significance),
            logFC = mean(logFC),
            .groups = "drop")

# Guo split on cell type
df_guo <- df_combined %>%
  filter(study == "guo") %>%
  group_by(cell_type, variant_id, tool, admission_group) %>%
  summarise(significance = max(significance),
            logFC = mean(logFC),
            .groups = "drop")

# comparisons
discovery_studies <- unique(df_discovery$study)
guo_celltypes <- unique(df_guo$cell_type)

results_guo <- map_dfr(discovery_studies, function(studyA) {
  
  dfA <- df_discovery %>%
    filter(study == studyA)
  
  map_dfr(guo_celltypes, function(ct) {
    
    dfB <- df_guo %>%
      filter(cell_type == ct)
    
    # shared variants
    d <- inner_join(
      dfA,
      dfB,
      by = "variant_id",
      suffix = c("_A", "_B")
    )
    
    rep_stats <- calc_replication(d)
    
    tibble(
      discovery_study = studyA,
      guo_cell_type = ct
    ) %>%
      bind_cols(rep_stats)
  })
})

results_guo <- results_guo %>%
  filter(n_sig_A >= 5)

# stats
results_guo %>%
  group_by(guo_cell_type) %>%
  summarise(average_positive_rate_B = mean(positive_rate_B))

# plot
ggplot(results_guo, aes(x = guo_cell_type, y = positive_rate_B)) +
  geom_jitter(aes(color = discovery_study), 
              width = 0.2, height = 0, size = 2, alpha = 0.8) +
  stat_summary(fun = mean, geom = "crossbar",
               width = 0.5, linewidth = 0.3, color = "black") +
  labs(x = "Guo cell type", y = "Positive rate in Guo", color = "Discovery study") +
  scale_color_manual(values=c("#B2DF8A","#33A02C","#FB9A99","#FDBF6F")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")




