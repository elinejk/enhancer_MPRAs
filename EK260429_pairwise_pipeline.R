library(readxl)
library(dplyr)
library(purrr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)
library(data.table)

### SET UP DATA ###
## The file below has for each study a separate sheet. Each tab contains the following columns: 
# variant_id: in the format chr:pos:ref:alt, with alleles based on the reference strand
# snp_info_tested_based: in the format chr:pos:ref:alt. Alleles are the ones that were assigned REF and ALT by the study and can thereby differ from variant_id
# rsID
# study
# cell_type: in case the variant was tested in multiple cell types, it is listed once for each cell type to make sure each cell type has its own entry
# ref_eff, alt_eff, logFC, p_value, fdr_p_value: provided by the study
# significance: in the cell type
# fdr, tool, admission, promoter, fragment_length, variant_position, orf, avg_bc: metadata provided by the study that was used for segregation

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
                                str_detect(cell_type, "SY5Y") ~ "SH-SY5Y",
                                TRUE ~ "other"),
         admission_group = case_when(str_detect(admission, "AAV|episomal|transfected") ~ "episomal",
                                     str_detect(admission, "lentiviral") ~ "lentiviral",
                                     TRUE ~ "other")
  )

### PAIRWISE COMPARISON EFFECT FUNCTIONS ###
# Functions for effects
calc_direction <- function(d) {
  if (!all(c("logFC_A", "logFC_B") %in% names(d))) return(NA)
  
  valid <- d %>%
    filter(!is.na(logFC_A), !is.na(logFC_B)) 
  
  valid <- valid %>%
    mutate(match_logFC_B = ifelse(snp_info_testedbased_A == snp_info_testedbased_B, logFC_B, -logFC_B))
  
  if (nrow(valid) == 0) return(NA)
  
  mean(sign(valid$logFC_A) == sign(valid$match_logFC_B))
}

calc_correlation <- function(d) {
  if (!all(c("logFC_A", "logFC_B") %in% names(d))) return(NA)
  
  valid <- d %>%
    filter(!is.na(logFC_A), !is.na(logFC_B)) 
  
  valid <- valid %>%
    mutate(match_logFC_B = ifelse(snp_info_testedbased_A == snp_info_testedbased_B, logFC_B, -logFC_B))
  
  if (nrow(valid) < 2) return(NA) 
  
  cor(valid$logFC_A, valid$match_logFC_B,
      method = "pearson")
}

calc_top_effect_metrics <- function(d, top_fraction = 0.10) {

  d2 <- d %>%
    filter(!is.na(logFC_A),
           !is.na(logFC_B))

  if (nrow(d2) < 20) {
    return(tibble(
      n_top = NA,
      top_direction_concordance = NA,
      top_effect_correlation = NA
    ))
  }

  n_top <- ceiling(nrow(d2) * top_fraction)

  top_d <- d2 %>%
    arrange(desc(abs(logFC_A))) %>%
    slice_head(n = n_top)

  tibble(
    n_top = n_top,
    top_direction_concordance =
      mean(sign(top_d$logFC_A) ==
             sign(top_d$logFC_B)),

    top_effect_correlation =
      cor(top_d$logFC_A,
          top_d$logFC_B)
  )
}

calc_threshold_curve <- function(d) {

  fractions <- c(0.50,0.25,0.10,0.05,0.01)

  map_dfr(fractions, function(frac) {

    d2 <- d %>%
      filter(!is.na(logFC_A), !is.na(logFC_B))

    n_top <- ceiling(nrow(d2) * frac)

    top_d <- d2 %>%
      arrange(desc(abs(logFC_A))) %>%
      slice_head(n = n_top)

    tibble(fraction = frac,
           n_top = n_top,
           concordance = mean(sign(top_d$logFC_A) == sign(top_d$logFC_B)),
           correlation = cor(top_d$logFC_A, top_d$logFC_B))
  })
}

# Function to calculate the significance replication
calc_replication <- function(d) {
  n_tested <- nrow(d)
  n_sig_A <- sum(d$significance_A == 1, na.rm = TRUE)
  n_sig_B <- sum(d$significance_B == 1, na.rm = TRUE)
  n_sig_A_and_B <- sum(
    d$significance_A == 1 & d$significance_B == 1,
    na.rm = TRUE)
  
  positive_rate_A <- ifelse(n_tested == 0, NA, n_sig_A / n_tested)
  positive_rate_B <- ifelse(n_tested == 0, NA, n_sig_B / n_tested)
  replication_rate <- ifelse(n_sig_A == 0, NA, n_sig_A_and_B / n_sig_A)
  
  tibble(
    n_tested = n_tested,
    n_sig_A = n_sig_A,
    n_sig_B = n_sig_B,
    n_sig_A_and_B = n_sig_A_and_B,
    positive_rate_A = positive_rate_A,
    positive_rate_B = positive_rate_B,
    replication_rate = replication_rate
  )
}

# Function to calculate the Jaccard index: 
calc_jaccard <- function(d) {
  intersect <- sum(d$significance_A == 1 & d$significance_B == 1, na.rm = TRUE)
  union <- sum(d$significance_A == 1 | d$significance_B == 1, na.rm = TRUE)
  
  if (union == 0) return(NA)
  intersect / union
}

# Function for empirical p-values: is replication rate larger than by chance
calc_empirical_p <- function(d, n_permutations = 10000) {
  # define sets
  shared_ids <- d$variant_id
  A_sig_ids <- d$variant_id[d$significance_A == 1]
  B_sig_ids <- d$variant_id[d$significance_B == 1]
  
  n_A_sig <- length(A_sig_ids)
  n_overlap <- sum(A_sig_ids %in% B_sig_ids)
  
  # edge cases
  if (length(shared_ids) == 0 || n_A_sig == 0) {
    return(tibble(empirical_p = NA_real_,
                  random_replication_rate = NA_real_))
  }
  
  # permutation
  perm_overlaps <- replicate(n_permutations, {
    rand_ids <- sample(shared_ids, size = n_A_sig, replace = FALSE)
    sum(rand_ids %in% B_sig_ids)
  })
  
  empirical_p <- (sum(perm_overlaps >= n_overlap) + 1) / (n_permutations + 1)
  
  random_replication_rate <- mean(perm_overlaps) / n_A_sig
  
  tibble(empirical_p = empirical_p,
         random_replication_rate = random_replication_rate)
}


### PAIRWISE COMPARISON DATASET FUNCTIONS ###
# Function to combine on variant_id alone
collapse_study <- function(df) {
  df %>%
    group_by(study, variant_id, snp_info_testedbased, tool, admission_group) %>%
    summarise(significance = max(significance),
              logFC = mean(logFC), 
              .groups = "drop")
}

make_pairwise_global <- function(df, studyA, studyB) {
  dfA <- df %>% filter(study == studyA)
  dfB <- df %>% filter(study == studyB)
  
  inner_join(dfA, dfB,
             by = "variant_id",
             suffix = c("_A", "_B"))
}

# Function to combine on variant_id and cell_group
collapse_study_group <- function(df) {
  df %>%
    group_by(study, variant_id, snp_info_testedbased, cell_group) %>%
    summarise(significance = max(significance),
              logFC = mean(logFC), 
              .groups = "drop")
}

make_pairwise_matched <- function(df, studyA, studyB) {
  dfA <- df %>% filter(study == studyA)
  dfB <- df %>% filter(study == studyB)
  
  inner_join(dfA, dfB,
             by = c("variant_id", "cell_group"),
             suffix = c("_A", "_B"))
}

# Function to combine specific cell lines only (e.g. NSC or HEK)
make_pairwise_group <- function(df, studyA, studyB, group_name) {
  dfA <- df %>% filter(study == studyA, cell_group == group_name)
  dfB <- df %>% filter(study == studyB, cell_group == group_name)
  
  inner_join(dfA, dfB,
             by = c("variant_id", "cell_group"),
             suffix = c("_A", "_B"))
}

# Function to combine on variant id and tool
make_pairwise_tool <- function(df, studyA, studyB) {
  dfA <- df %>% filter(study == studyA)
  dfB <- df %>% filter(study == studyB)
  
  inner_join(dfA, dfB,
             by = c("variant_id", "tool"),
             suffix = c("_A", "_B"))
}

# Function to combine on variant id and admission
make_pairwise_ad <- function(df, studyA, studyB) {
  dfA <- df %>% filter(study == studyA)
  dfB <- df %>% filter(study == studyB)
  
  inner_join(dfA, dfB,
             by = c("variant_id", "admission_group"),
             suffix = c("_A", "_B"))
}


### PAIRWISE COMPARISONS ###
studies <- unique(df_combined$study)
pairs <- expand.grid(
  study_A = studies,
  study_B = studies
) %>%
  filter(study_A != study_B)

# Pairwise comparison on variant_id only
df_global <- collapse_study(df_combined)

results_global <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- pairs[i, ]
  
  d <- make_pairwise_global(df_global, p$study_A, p$study_B)
  
  rep_stats <- calc_replication(d)
  perm_stats <- calc_empirical_p(d)
  top_stats <- calc_top_effect_metrics(d,top_fraction = 0.10)
  
  tibble(
    study_A = p$study_A,
    study_B = p$study_B
  ) %>%
    bind_cols(rep_stats) %>%
	bind_cols(perm_stats) %>%
	bind_cols(top_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d),
      type = "id"
    )
})

results_global <- results_global[results_global$n_sig_A >= 5, ]

results_global %>%
  group_by(study_B) %>%
  summarise(average_positive_rate_B = mean(positive_rate_B))

# Pairwise comparison on cell group and variant_id
df_cell <- collapse_study_group(df_combined)

results_matched <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- pairs[i, ]
  
  map_dfr(unique(df_cell$cell_group), function(cell) {
    
    d <- make_pairwise_group(df_cell,p$study_A,p$study_B,cell)
    
    if (nrow(d) == 0)
      return(NULL)
    
    rep_stats <- calc_replication(d)
    perm_stats <- calc_empirical_p(d)
    top_stats <- calc_top_effect_metrics(d, top_fraction = 0.10)
    
    tibble(
      study_A = p$study_A,
      study_B = p$study_B,
      cell_group = cell
    ) %>%
      bind_cols(rep_stats) %>%
      bind_cols(perm_stats) %>%
      bind_cols(top_stats) %>%
      mutate(
        jaccard = calc_jaccard(d),
        direction_concordance = calc_direction(d),
        effect_correlation = calc_correlation(d),
        type = "id + cell"
      )
  })
})

results_matched <- results_matched[results_matched$n_sig_A >= 5 & !results_matched$cell_group == "other", ]

# Pairwise comparison for NSC + NPC
df_cell <- collapse_study_group(df_combined)

results_npc <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- pairs[i, ]
  
  d <- make_pairwise_group(df_cell, p$study_A, p$study_B, "NPC/NSC")
  
  rep_stats <- calc_replication(d)
  perm_stats <- calc_empirical_p(d)
  top_stats <- calc_top_effect_metrics(d,top_fraction = 0.10)
  
  tibble(
    study_A = p$study_A,
    study_B = p$study_B
  ) %>%
    bind_cols(rep_stats) %>%
	bind_cols(perm_stats) %>%
	bind_cols(top_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d),
      type = "NSC/NPC"
    )
})

results_npc <- results_npc[results_npc$n_sig_A >= 5, ]

					
# Pairwise comparison on tool
results_tool <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- pairs[i, ]
  
  d <- make_pairwise_tool(df_global, p$study_A, p$study_B)
  
  rep_stats <- calc_replication(d)
  
  tibble(
    study_A = p$study_A,
    study_B = p$study_B
  ) %>%
    bind_cols(rep_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d),
      empirical_p = calc_empirical_p(d),
      type = "id + tool"
    )
})

results_tool <- results_tool[results_tool$n_sig_A >= 5, ]

# Pairwise comparison on admission
results_admission <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- pairs[i, ]
  
  d <- make_pairwise_ad(df_global, p$study_A, p$study_B)
  
  rep_stats <- calc_replication(d)
  perm_stats <- calc_empirical_p(d)
  top_stats <- calc_top_effect_metrics(d,top_fraction = 0.10)
  
  tibble(
    study_A = p$study_A,
    study_B = p$study_B
  ) %>%
    bind_cols(rep_stats) %>%
	bind_cols(perm_stats) %>%
	bind_cols(top_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d),
      type = "id + admission"
    )
})

results_admission <- results_admission[results_admission$n_sig_A >= 5, ]


### PLOTS ###
library(RColorBrewer)

# create extra data tables
diag_rows <- tibble(study_A = studies,
                    study_B = studies,
                    n_tested = NA,
                    n_sig_A = NA,
                    n_sig_B = NA,
                    n_sig_A_and_B = NA,
                    positive_rate_A = NA,
                    positive_rate_B = NA,
                    replication_rate = 1,
                    empirical_p = NA,
                    n_top = NA,
                    top_direction_concordance = NA,
                    top_effect_correlation = NA,
                    random_replication_rate = 1,
                    jaccard = 1,
                    direction_concordance = NA,
                    effect_correlation = NA,
                    type = "id")

res_global_plot <- rbind(results_global, diag_rows)
res_global_filt <- res_global_plot %>%
  complete(study_A = studies, study_B = studies)

# heatmaps for replication rate and jaccard index
global_heatmap <- ggplot(res_global_filt, aes(y=study_A, x=study_B, fill = replication_rate)) +
  geom_tile(color = "black") + 
  geom_text(aes(label = round(replication_rate, 2)), color = "black", size = 4) +
  coord_fixed() +
  scale_fill_distiller(palette = "GnBu", na.value = "white", direction = 1, limits = c(0,1)) +
  labs(x = "Replicating study", y = "Discovery study") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

global_ji <- ggplot(res_global_filt, aes(y=study_A, x=study_B, fill = jaccard)) +
  geom_tile(color = "black") + 
  geom_text(aes(label = round(jaccard, 2)), color = "black", size = 4) +
  coord_fixed() +
  scale_fill_distiller(palette = "RdPu", na.value = "white", direction = 1, limits = c(0,1)) +
  labs(x = "Replicating study", y = "Discovery study") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

# correlation and concordance
res_corr <- results_global[!is.na(results_global$direction_concordance), ]

res_corr$label <- paste0(res_corr$study_A, "_", res_corr$study_B)

conc_plot <- ggplot(res_corr, aes(x = label, y = direction_concordance)) +
  geom_bar(stat = "identity", fill = "#009E73") +
  labs(y = "Concordance", x = "Comparison") +
  coord_flip() +
  theme_bw()

corr_plot <- ggplot(res_corr, aes(x = label, y = effect_correlation)) +
  geom_bar(stat = "identity", fill = "#0072B2") +
  labs(y = "Correlation", x = "Comparison") +
  coord_flip() +
  theme_bw()

# positive rate
# full color range = c("#A6CEE3","#1F78B4","#B2DF8A","#33A02C","#FB9A99","#E31A1C",
#"#FDBF6F","#FF7F00","#CAB2D6","#6A3D9A", "#B15928")

pos_plot <- ggplot(results_global, aes(x = study_B, y = positive_rate_B, color = study_A)) +
  geom_jitter(position = position_jitter(width = 0.3)) +
  stat_summary(fun = mean, fun.min = mean, fun.max = mean, 
               geom="crossbar", width=0.5, linewidth = 0.3, color="black") +
  labs(x = "Replicating study", 
       y = "Positive rate (# shared / # significant)",
       color = "Discovery study") +
  scale_color_manual(values=c("#CC79A7","#D55E00","#E69F00","#F5C710",
                              "#56B4E9","#0072B2","#009E73")) +
  ylim(0, NA) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

pl2 <- ggplot(results_global, aes(x = positive_rate_B, y = replication_rate)) +
  geom_point(aes(color = study_B)) +
  geom_smooth(method = "lm", se=FALSE, color = "black") +
  stat_cor(aes(label = after_stat(r.label))) +
  labs(x = "Positive Rate (Study B)",
       y = "Replication Rate (Study A by B)",
       color = "Replicating study") +
  scale_color_manual(values=c("#CC79A7","#D55E00","#E69F00","#F5C710",
                              "#56B4E9","#0072B2","#009E73")) +
  theme_bw()

# Random versus observed replication
plot_df <- results_global %>%
  mutate(delta_replication = replication_rate - random_replication_rate,
    significant = empirical_p < 0.05)

deltaplot <- ggplot(plot_df, aes(delta_replication, study_B, colour = study_A, shape = significant)) +
	geom_vline(xintercept = 0, linetype = 2, colour = "grey70") +
  geom_point(position = position_dodge(width = 0.5), size = 3.5) +
  scale_color_manual(name = "Discovery study",
					labels = c("Guo", "Matoba", "McAfee", "Mulvey&Dougherty", 
							"Mulvey", "Nuytemans", "Rummel"),
					values=c("#CC79A7","#D55E00","#E69F00","#F5C710",
                              "#56B4E9","#0072B2","#009E73")) +
  labs(x = "Delta replication (observed - expected)", y = "Replicating study") +
  theme_bw() +
  theme(legend.position = "right")



### STANDARDIZED PVALUE ANALYSIS ###
df_combined$fdr_p_value <- as.numeric(df_combined$fdr_p_value)
df_combined$new_p_value <- ifelse(is.na(df_combined$fdr_p_value), df_combined$p_value, df_combined$fdr_p_value)

df <- df_combined %>%
  mutate(significant_0_05 = ifelse(fdr_p_value < 0.05, 1, 0))

collapse_study2 <- function(df) {
  df %>%
    group_by(study, variant_id, tool, admission_group) %>%
    summarise(significance = max(significant_0_05),
              logFC = mean(logFC), 
              .groups = "drop")
}

df <- collapse_study2(df)

results_fdr <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- pairs[i, ]
  
  d <- make_pairwise_global(df, p$study_A, p$study_B)
  
  rep_stats <- calc_replication(d)
  perm_stats <- calc_empirical_p(d)
  top_stats <- calc_top_effect_metrics(d,top_fraction = 0.10)
  
  tibble(
    study_A = p$study_A,
    study_B = p$study_B
  ) %>%
    bind_cols(rep_stats) %>%
	bind_cols(perm_stats) %>%
	bind_cols(top_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d),
      type = "id"
    )
})

results_fdr <- results_fdr[results_fdr$n_sig_A >= 5, ]

# PLOT
diag_rows <- tibble(study_A = studies,
                    study_B = studies,
                    n_tested = NA,
                    n_sig_A = NA,
                    n_sig_B = NA,
                    n_sig_A_and_B = NA,
                    positive_rate_A = NA,
                    positive_rate_B = NA,
                    replication_rate = 1,
                    empirical_p = NA,
                    n_top = NA,
                    top_direction_concordance = NA,
                    top_effect_correlation = NA,
                    random_replication_rate = 1,
                    jaccard = 1,
                    direction_concordance = NA,
                    effect_correlation = NA,
                    type = "id")
					
res_fdr_plot <- rbind(results_fdr, diag_rows)
res_fdr_filt <- res_fdr_plot %>%
  complete(study_A = studies, study_B = studies)
  
fdr_heatmap <- ggplot(res_fdr_filt, aes(y=study_A, x=study_B, fill = replication_rate)) +
  geom_tile(color = "black") + 
  geom_text(aes(label = round(replication_rate, 2)), color = "black", size = 4) +
  coord_fixed() +
  scale_fill_distiller(palette = "GnBu", na.value = "white", direction = 1, limits = c(0,1)) +
  labs(x = "Replicating study", y = "Discovery study") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))


					   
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

# Add to results
results_with_meta <- results_global %>%
  left_join(study_meta, by = c("study_A" = "study")) %>%
  rename(admission_A = admission_group,
		 promoter_A = promoter,
		 fragment_length_A = fragment_length,
		 barcode_A = average_barcode,
		 tool_A = tool) %>%
  left_join(study_meta, by = c("study_B" = "study")) %>%
  rename(admission_B = admission_group,
		 promoter_B = promoter,
		 fragment_length_B = fragment_length,
		 barcode_B = average_barcode,
		 tool_B = tool)

results_with_meta <- results_with_meta %>%
  mutate(same_admission = case_when(
	  		is.na(admission_A) | is.na(admission_B) ~ "unknown",
	  		admission_A == admission_B ~ "same",
      		TRUE ~ "different"),
		 same_tool = case_when(
      		is.na(tool_A) | is.na(tool_B) ~ "unknown",
      		tool_A == tool_B ~ "same",
     		TRUE ~ "different"))

# comparison variables
results_with_meta <- results_with_meta %>%
  mutate(same_admission = admission_A == admission_B,
		 same_tool = tool_A == tool_B,
		 fragment_length_diff = abs(fragment_length_A - fragment_length_B),
		 barcode_diff = abs(as.numeric(barcode_A) - as.numeric(barcode_B)))

# simple checks
results_with_meta %>%
  group_by(same_admission) %>%
  summarise(mean_replication = mean(replication_rate, na.rm = TRUE))

results_with_meta %>%
       group_by(same_tool) %>%
       summarise(mean_replication = mean(replication_rate, na.rm = TRUE))

					   
### MODELLING ###
# LMM model
model <- lm(replication_rate ~ 
              #same_admission +
              #same_tool +
              fragment_length_diff +
              barcode_diff,
            data = results_with_meta)

summary(model)


