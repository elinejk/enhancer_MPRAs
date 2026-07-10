library(readxl)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(RColorBrewer)
library(data.table)
library(pheatmap)

### SET UP DATA ###
file_path <- "V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/RESULTS/REDO/EK260703_eMPRA_split_on_cell-condition_different-studies_comparison.xlsx"

df <- read_excel(file_path)


### GLOBAL ANALYSES HEATMAPS ###
studies <- c("cooper","farrow","guo","koesterich","matoba","mcafee","mulvey_dougherty","mulvey","nuytemans","rummel")  

diag_rows <- tibble(study_A = studies,
                    study_B = studies,
                    n_tested = NA,
                    n_sig_A = NA,
                    n_sig_B = NA,
                    n_sig_A_and_B = NA,
                    positive_rate_A = NA,
                    positive_rate_B = NA,
                    replication_rate = 1,
                    random_replication_rate = 1,
                    empirical_p = NA,
                    enrichment = 1,
                    jaccard = 1,
                    direction_concordance = NA,
                    effect_correlation = NA,
                    n_top = NA,
                    top_direction_concordance = NA,
                    top_effect_correlation = NA,
                    admission_A = NA,
                    promoter_A = NA,
                    orf_A = NA,
                    fragment_length_A = NA,
                    barcode_A	= NA,
                    tool_A = NA,
                    admission_B = NA,
                    promoter_B = NA,
                    orf_B = NA,
                    fragment_length_B	= NA, 
                    barcode_B = NA,
                    tool_B = NA,
                    same_admission = NA,
                    same_tool = NA,
                    fragment_length_diff = NA,
                    barcode_diff = NA)

df_global <- rbind(df, diag_rows)
df_global_filt <- df_global_plot %>%
  complete(study_A = studies, study_B = studies)

# plots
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


pos_plot <- ggplot(df, aes(x = study_B, y = positive_rate_B, color = study_A)) +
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





### CONDITION SEPARATED BIG HEATMAPS ###
df_cell <- df[df$same_cell == FALSE,]
#df_cell <- df # in case of inner study comparisons


setDT(df_cell)

## REPLICATION ##
# Make Matrix
ids <- union(df_cell$study_cell_A, df_cell$study_cell_B)
other_cols <- setdiff(names(df_cell), c("study_cell_A", "study_cell_B"))
self_df <- data.frame(study_cell_A = ids, study_cell_B = ids)
for (col in other_cols) {
  self_df[[col]] <- 1
}

df_filt <- rbind(df_cell, self_df, fill = TRUE)

mat <- dcast(df_filt, study_cell_A ~ study_cell_B,
             value.var = "replication_rate")

studies <- sub("_[^_]+$", "", mat$study_cell_A)

rn <- mat$study_cell_A
mat <- as.matrix(mat[, -1])
rownames(mat) <- rn


# plot
pdf("V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/RESULTS/REDO/02_figures/EK260706_diff-cell-replication-heatmap.pdf", width = 11, height = 9)

pheatmap(mat,
         cluster_rows = FALSE, cluster_cols = FALSE, scale = "none",
         color = colorRampPalette(brewer.pal(8, "GnBu"))(25),
         na_col = "white",
         cellwidth = 10, cellheight = 10,
         border_color = "white",
         legend = TRUE,
         annotation_row = data.frame(Study = factor(studies),row.names = rownames(mat)),
         show_rownames = TRUE)

dev.off()

## JACCARD INDEX ##
# Make Matrix
ids <- union(df_cell$study_cell_A, df_cell$study_cell_B)
other_cols <- setdiff(names(df_cell), c("study_cell_A", "study_cell_B"))
self_df <- data.frame(study_cell_A = ids, study_cell_B = ids)
for (col in other_cols) {
  self_df[[col]] <- 1
}

df_filt <- rbind(df_cell, self_df, fill = TRUE)

mat <- dcast(df_filt, study_cell_A ~ study_cell_B,
             value.var = "jaccard")

studies <- sub("_[^_]+$", "", mat$study_cell_A)

rn <- mat$study_cell_A
mat <- as.matrix(mat[, -1])
rownames(mat) <- rn


# plot
pdf("V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/RESULTS/REDO/02_figures/EK260706_diff-cell-jaccard-heatmap.pdf", width = 11, height = 9)

pheatmap(mat,
         cluster_rows = FALSE, cluster_cols = FALSE, scale = "none",
         color = colorRampPalette(brewer.pal(8, "RdPu"))(25),
         na_col = "white",
         cellwidth = 10, cellheight = 10,
         border_color = "white",
         legend = TRUE,
         annotation_row = data.frame(Study = factor(studies),row.names = rownames(mat)),
         show_rownames = TRUE)

dev.off()



## CONCORDANCE ##
# matrix
df_filt <- df_cell %>% filter(!is.na(direction_concordance))

ids <- union(df_filt$study_cell_A, df_filt$study_cell_B)
other_cols <- setdiff(names(df_filt), c("study_cell_A", "study_cell_B"))
self_df <- data.frame(study_cell_A = ids, study_cell_B = ids)
for (col in other_cols) {
  self_df[[col]] <- 1
}

df_filt <- rbind(df_filt, self_df, fill = TRUE)

mat <- dcast(df_filt, study_cell_A ~ study_cell_B,
             value.var = "direction_concordance")

studies <- sub("_[^_]+$", "", mat$study_cell_A)

rn <- mat$study_cell_A
mat <- as.matrix(mat[, -1])
rownames(mat) <- rn


#plot
pdf("V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/RESULTS/REDO/02_figures/EK260706_diff-cell-effectconcordance-heatmap.pdf", width = 11, height = 9)

pheatmap(mat,
         cluster_rows = FALSE, cluster_cols = FALSE, scale = "none",
         color = colorRampPalette(brewer.pal(8, "OrRd"))(25),
         na_col = "white",
         cellwidth = 10, cellheight = 10,
         border_color = "white",
         legend = TRUE,
         annotation_row = data.frame(Study = factor(studies),row.names = rownames(mat)),
         show_rownames = TRUE)

dev.off()


## CORRELATION ##
#matrix
df_filt <- df_cell %>% filter(!is.na(effect_correlation))

ids <- union(df_filt$study_cell_A, df_filt$study_cell_B)
other_cols <- setdiff(names(df_filt), c("study_cell_A", "study_cell_B"))
self_df <- data.frame(study_cell_A = ids, study_cell_B = ids)
for (col in other_cols) {
  self_df[[col]] <- 1
}

df_filt <- rbind(df_filt, self_df, fill = TRUE)

mat <- dcast(df_filt, study_cell_A ~ study_cell_B,
             value.var = "effect_correlation")

studies <- sub("_[^_]+$", "", mat$study_cell_A)

rn <- mat$study_cell_A
mat <- as.matrix(mat[, -1])
rownames(mat) <- rn


# plot
pdf("V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/RESULTS/REDO/02_figures/EK260706_diff-cell-effectcorrelation-heatmap.pdf", width = 11, height = 9)

pheatmap(mat,
         cluster_rows = FALSE, cluster_cols = FALSE, scale = "none",
         color = colorRampPalette(brewer.pal(8, "YlOrRd"))(25),
         na_col = "white",
         cellwidth = 10, cellheight = 10,
         border_color = "white",
         legend = TRUE,
         annotation_row = data.frame(Study = factor(studies),row.names = rownames(mat)),
         show_rownames = TRUE)

dev.off()




### CORRELATION DOTPLOTS ###
# positive rate
cols <- c("cooper" = "#6A3D9A", "guo" = "#CC79A7", "matoba" = "#D55E00",
          "mcafee" = "#E69F00","mulvey&dougherty" = "#F5C710", 
          "mulvey" = "#56B4E9",
          "nuytemans" = "#0072B2","rummel" = "#009E73", "pennergoeke" = "grey")

pl2 <- ggplot(df_cell, aes(x = positive_rate_B, y = replication_rate)) +
  geom_point(aes(color = study_B)) +
  geom_smooth(method = "lm", se=FALSE, color = "black") +
  stat_cor(aes(label = after_stat(r.label))) +
  labs(x = "Positive Rate (Study B)",
       y = "Replication Rate (Study A by B)",
       color = "Replicating study") +
  scale_color_manual(values=cols) +
  theme_bw()

ggsave("V:/ddata/CELB/poot/Eline Koornstra/MPRA_project/RESULTS/REDO/02_figures/EK260706_diff-cell-posrate_replication.pdf", pl2, width = 6, height = 5)


