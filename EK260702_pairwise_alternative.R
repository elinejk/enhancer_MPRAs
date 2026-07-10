library(readxl)
library(tidyverse)
library(purrr)
library(stringr)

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



### STATS FUNCTIONS ###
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

# Function to calculate the Jaccard index 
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
# Function to collapse at the study level
collapse_study <- function(df) {
  df %>%
    group_by(study, variant_id, snp_info_testedbased, tool, admission_group) %>%
    summarise(significance = max(significance),
              logFC = mean(logFC), 
              .groups = "drop")
}

# Function for pairwise
make_pairwise_global <- function(df, studyA, studyB) {
  dfA <- df %>% filter(study == studyA)
  dfB <- df %>% filter(study == studyB)
  
  inner_join(dfA, dfB,
             by = "variant_id",
             suffix = c("_A", "_B"))
}

# Same as above, but split studies based on conditions and cell types
make_pairwise_split <- function(df, studyA, studyB) {
  dfA <- df %>% filter(study_cell == studyA)
  dfB <- df %>% filter(study_cell == studyB)
  
  inner_join(dfA, dfB,
             by = "variant_id",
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


### METADATA FUNCTION ###
add_metadata <- function(results) {

  study_meta <- df_combined %>%
    group_by(study) %>%
    summarise(
      admission_group = first(admission_group),
      promoter = first(promoter),
      orf = first(orf),
      fragment_length = first(fragment_length),
      average_barcode = first(avg_bc),
      tool = first(tool),
      .groups = "drop"
    )
  
  results_with_meta <- results %>%
    left_join(study_meta, by = c("study_A" = "study")) %>%
    rename(
      admission_A = admission_group,
      promoter_A = promoter,
      fragment_length_A = fragment_length,
      barcode_A = average_barcode,
      tool_A = tool
    ) %>%
    left_join(study_meta, by = c("study_B" = "study")) %>%
    rename(
      admission_B = admission_group,
      promoter_B = promoter,
      fragment_length_B = fragment_length,
      barcode_B = average_barcode,
      tool_B = tool
    )
  
  results_with_meta <- results_with_meta %>%
    mutate(
      same_admission = case_when(
        is.na(admission_A) | is.na(admission_B) ~ "unknown",
        admission_A == admission_B ~ "same",
        TRUE ~ "different"
      ),
      same_tool = case_when(
        is.na(tool_A) | is.na(tool_B) ~ "unknown",
        tool_A == tool_B ~ "same",
        TRUE ~ "different"
      )
    )
  
  results_with_meta <- results_with_meta %>%
    mutate(
      same_admission = admission_A == admission_B,
      same_tool = tool_A == tool_B,
      fragment_length_diff = abs(fragment_length_A - fragment_length_B),
      barcode_diff = abs(as.numeric(barcode_A) - as.numeric(barcode_B))
    )
  
  return(results_with_meta)
  
}


### APPLY FUNCTIONS ###
# Global
studies <- unique(df_combined$study)
pairs <- expand.grid(study_A = studies, study_B = studies) %>%
  filter(study_A != study_B)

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
      enrichment = replication_rate / random_replication_rate,
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d)
    )
})

results_global <- results_global %>%
  filter(n_sig_A >= 5) 
results_global <- add_metadata(results_global)

results_global %>%
  group_by(study_B) %>%
  summarise(average_positive_rate_B = mean(positive_rate_B))


# Split
sstudies <- unique(df_combined$study_cell)
spairs <- expand.grid(study_A = sstudies, study_B = sstudies) %>%
  filter(study_A != study_B)

results_split <- map_dfr(1:nrow(spairs), function(i) {
  
  p <- spairs[i, ]
  
  d <- make_pairwise_split(df_combined, p$study_A, p$study_B)
  
  rep_stats <- calc_replication(d)
  perm_stats <- calc_empirical_p(d)
  top_stats <- calc_top_effect_metrics(d,top_fraction = 0.10)
  
  tibble(
    study_cell_A = p$study_A,
    study_cell_B = p$study_B,
    study_A = sub("\\_.*", "", study_cell_A),
    study_B = sub("\\_.*", "", study_cell_B)
  ) %>%
    bind_cols(rep_stats) %>%
    bind_cols(perm_stats) %>%
    bind_cols(top_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      enrichment = replication_rate / random_replication_rate,
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d)
    )
})

results_split <- results_split %>% 
  filter(n_sig_A >= 5) 
results_split <- add_metadata(results_split)
results_nostudy <- results_split %>% filter(study_A != study_B)
results_study <- results_split %>% filter(study_A == study_B)


# Tool
results_tool <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- pairs[i, ]
  
  d <- make_pairwise_tool(df_global, p$study_A, p$study_B)
  
  if (nrow(d) == 0)
    return(NULL)
  
  rep_stats <- calc_replication(d)
  perm_stats <- calc_empirical_p(d)
  top_stats <- calc_top_effect_metrics(d, top_fraction = 0.10)
  
  tibble(
    study_A = p$study_A,
    study_B = p$study_B
  ) %>%
    bind_cols(rep_stats) %>%
    bind_cols(perm_stats) %>%
    bind_cols(top_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      enrichment = replication_rate / random_replication_rate,
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d),
      type = "id + tool"
    )
})

results_tool <- results_tool %>% 
  filter(n_sig_A >= 5) 
results_tool <- add_metadata(results_tool)

# Admission
results_admission <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- pairs[i, ]
  
  d <- make_pairwise_ad(df_global, p$study_A, p$study_B)
  
  if (nrow(d) == 0)
    return(NULL)
  
  rep_stats <- calc_replication(d)
  perm_stats <- calc_empirical_p(d)
  top_stats <- calc_top_effect_metrics(d, top_fraction = 0.10)
  
  tibble(
    study_A = p$study_A,
    study_B = p$study_B
  ) %>%
    bind_cols(rep_stats) %>%
    bind_cols(perm_stats) %>%
    bind_cols(top_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      enrichment = replication_rate / random_replication_rate,
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d),
      type = "id + admission"
    )
})

results_admission <- results_admission %>% 
  filter(n_sig_A >= 5) 
results_admission <- add_metadata(results_admission)



### STANDARDIZED PVALUE ###
df_fdr <- df_combined
df_fdr$fdr_p_value <- as.numeric(df_fdr$fdr_p_value)
df_fdr$new_p_value <- ifelse(is.na(df_fdr$fdr_p_value), df_fdr$p_value, df_fdr$fdr_p_value)
df_fdr <- df_fdr %>% filter(!is.na(df_fdr$new_p_value))

df_fdr <- df_fdr %>%
  mutate(significance = ifelse(new_p_value < 0.05, 1, 0))


results_fdr <- map_dfr(1:nrow(pairs), function(i) {
  
  p <- spairs[i, ]
  
  d <- make_pairwise_split(df_fdr, p$study_A, p$study_B)
  
  rep_stats <- calc_replication(d)
  perm_stats <- calc_empirical_p(d)
  top_stats <- calc_top_effect_metrics(d,top_fraction = 0.10)
  
  tibble(
    study_cell_A = p$study_A,
    study_cell_B = p$study_B,
    study_A = sub("\\_.*", "", study_cell_A),
    study_B = sub("\\_.*", "", study_cell_B)
  ) %>%
    bind_cols(rep_stats) %>%
    bind_cols(perm_stats) %>%
    bind_cols(top_stats) %>%
    mutate(
      jaccard = calc_jaccard(d),
      enrichment = replication_rate / random_replication_rate,
      direction_concordance = calc_direction(d),
      effect_correlation = calc_correlation(d)
    )
})

results_fdr <- results_fdr %>% 
  filter(n_sig_A >= 5) 
results_fdr <- add_metadata(results_fdr)
results_fdr_nostudy <- results_fdr %>% filter(study_A != study_B)
results_fdr_study <- results_fdr %>% filter(study_A == study_B)


### GET STATS FOR EACH COMPARISON ###
# positive rate correlations
cor(results_global$positive_rate_B, results_global$replication_rate)
cor(results_split$positive_rate_B, results_split$replication_rate)
cor(results_nostudy$positive_rate_B, results_nostudy$replication_rate)
cor(results_study$positive_rate_B, results_study$replication_rate)
cor(results_tool$positive_rate_B, results_tool$replication_rate)
cor(results_admission$positive_rate_B, results_admission$replication_rate)
cor(results_fdr$positive_rate_B, results_fdr$replication_rate)
cor(results_fdr_nostudy$positive_rate_B, results_fdr_nostudy$replication_rate)
cor(results_fdr_study$positive_rate_B, results_fdr_study$replication_rate)



# metadata stats
results_nostudy %>%
  group_by(same_admission) %>%
  summarise(mean_replication = mean(replication_rate, na.rm = TRUE),
            max_enrichment = max(enrichment))

results_nostudy %>%
  group_by(same_tool) %>%
  summarise(mean_replication = mean(replication_rate, na.rm = TRUE),
            max_enrichment = max(enrichment))


### MODELLING ###
# LMM model
model <- lm(replication_rate ~ 
              same_admission +
              same_tool +
              fragment_length_diff +
              barcode_diff,
            data = results_nostudy)

summary(model)


# binary linearized model, because the same replication rate can be based on different variant counts
gmodel <- glm(cbind(n_sig_A_and_B, n_sig_A - n_sig_A_and_B) ~
                #same_admission +
                #same_tool +
                fragment_length_diff +
                barcode_diff,
              family = binomial,
              data = results_nostudy)

summary(gmodel)

