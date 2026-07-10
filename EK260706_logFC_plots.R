library(readxl)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(RColorBrewer)
library(data.table)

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
    logFC = as.numeric(if ("logFC" %in% colnames(.)) logFC else NA),
    cell_group = case_when(str_detect(cell_type, "NSC|NPC") ~ "NPC/NSC",
                           str_detect(cell_type, "HEK293") ~ "HEK293",
                           str_detect(cell_type, "SY5Y") ~ "SH-SY5Y",
                           TRUE ~ "other"),
    admission_group = case_when(str_detect(admission, "AAV|episomal|transfected") ~ "episomal",
                                str_detect(admission, "lentiviral") ~ "lentiviral",
                                TRUE ~ "other"),
    study_cell = paste0(study, "_", cell_type)
  )



### FUNCTION TO GENERATE THE DATA ###
make_pairwise_split <- function(df, studyA, studyB) {
  dfA <- df %>% filter(study_cell == studyA)
  dfB <- df %>% filter(study_cell == studyB)
  
  inner_join(dfA, dfB,
             by = "variant_id",
             suffix = c("_A", "_B"))
}

get_plot_data <- function(df, studyA, studyB) {
  
  d <- make_pairwise_split(df, studyA, studyB)
  
  if (nrow(d) == 0) return(NULL)
  
  d %>%
    transmute(
      study_A = studyA,
      study_B = studyB,
      logFC_A = as.numeric(logFC_A),
      logFC_B = as.numeric(logFC_B),
      concordant = sign(logFC_A) == sign(logFC_B)
    )
}


### BUILD DATASET ###
# define all comparisons
sstudies <- unique(df_combined$study_cell)
spairs <- expand.grid(study_A = sstudies, study_B = sstudies) %>%
  filter(study_A != study_B)

# subset to comparisons you actually want to plot
sub_file <- "V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/RESULTS/REDO/EK260703_eMPRA_split_on_cell-condition_different-studies_comparison.xlsx"
df_sub <- read_excel(sub_file)

spairs_filtered <- spairs %>%
  left_join(
    df_sub %>% select(study_cell_A, study_cell_B, n_sig_A),
    by = c("study_A" = "study_cell_A",
           "study_B" = "study_cell_B")
  ) %>%
  filter(n_sig_A >= 5)

# generate the data
plot_data <- map_dfr(1:nrow(spairs_filtered), function(i) {
  
  p <- spairs_filtered[i, ]
  
  get_plot_data(df_combined, p$study_A, p$study_B)
})

plot_data_filt <- plot_data[!is.na(plot_data$logFC_A) & !is.na(plot_data$logFC_B),]

### PLOT ###
example <- plot_data_filt %>%
  filter(study_A == "rummel_NPC" & study_B == "mcafee_NPC")


ggplot(example, aes(x= logFC_A, y=logFC_B)) +
  geom_point(aes(color = concordant)) +
  geom_smooth(method = "lm", se=TRUE, color = "black") +
  scale_color_manual(values = c("black", "grey")) +
  stat_cor(aes(label = after_stat(r.label))) +
  labs(x = "Rummel NPC (logFC)", y = "McAfee NPC (logFC)") +
  theme_bw()+
  theme(legend.position = "none")

