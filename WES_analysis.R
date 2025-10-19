# ==============================================================================
# Richter WES Visualization
#
# Author:  Benjamin, Raphael
#
# Description: WES Visualization
#
# Input: variantcalls WES and targeted
#
# Output: Figures
#
# ==============================================================================
########   Dependencies   #####
library(dplyr)
library(reshape)
library(tidyr)
library(readxl)
library(reshape2)
library(stringr)
library(data.table)
library(ggplot2)
library(forcats)
library(scales)  
library(tibble)
library(ragg)
'%!in%' <- function(x,y)!('%in%'(x,y))

#setwd()

#get data
data <- readRDS("Data/filtered_data.rds")


CH12_data <- read_xlsx("Data/CH_mut_RT_Pat_CLL12.xlsx")
CH14_data <- read_xlsx("Data/CH_mut_RT_Pat_CLL14.xlsx")

CH12_data$patient <- sub("^0+", "", CH12_data$Sample)
CH12_data$patient <- paste0("CLL_", CH12_data$patient)
CH12_data$Patmut  <- paste(CH12_data$patient, CH12_data$position, sep = "_")
CH12_data_filtered <- CH12_data%>%filter(Gene %in% c("KRAS", "SF3B1", "GNAS", "BRCC3", "DNMT3A")) #CH variants only

CH14_data$patient <- paste0("CLL_", CH14_data$Patient.ID)
CH14_data$Patmut  <- paste(CH14_data$patient, CH14_data$position, sep = "_")
CH14_data_filtered <- CH14_data%>%filter(chclass %in% c("m-CH", "unclear"))

CH_patmut <- c(CH12_data_filtered$Patmut, CH14_data_filtered$Patmut) #CH variants only

CH_AAchange <- distinct(rbind(CH14_data_filtered[,c("position", "AAChange", "Protein")],
                     CH12_data_filtered[,c("position", "AAChange", "Protein")]))
for (i in 1:nrow(CH_AAchange)){
    if (is.na(CH_AAchange$Protein[i])){
        CH_AAchange$Protein[i] <- str_extract(str_extract(CH_AAchange$AAChange[i], "^[^,]+"), "p\\.\\w+")
    }
}

CH_AAchange$Protein[is.na(CH_AAchange$Protein)] <- "splice-site"

# Oncoplot CLL 1107----
data_pat <- data %>% filter(Patient == "CLL_1107")

sample_order <- c("CLL_1107_1", "CLL_1107_2", "CLL_1107_CLL", "CLL_1107_RT")
sample_labels <- c(
  CLL_1107_1 = "C7D1", CLL_1107_2 = "2-FU", CLL_1107_CLL = "CLL", CLL_1107_RT = "RT"
)

data_pat <- data_pat %>%
  mutate(Sample = factor(Sample, levels = sample_order))

variant_key <- data_pat %>%
  mutate(isCH = coalesce(isCH, FALSE)) %>%
  distinct(position, Gene, isCH) %>%
  arrange(isCH, desc(Gene), position)

data_pat0 <- data_pat %>%
  complete(
    position = variant_key$position,
    Sample   = levels(data_pat$Sample),
    fill     = list(TVAF = 0)
  ) %>%
  left_join(variant_key, by = "position") %>%
  mutate(position = factor(position, levels = variant_key$position))

variant_key2 <- distinct(merge(variant_key, data_pat[,c(2,13)], all.x = TRUE))
variant_key2 <- variant_key2 %>%
    mutate(aa_change = str_extract(str_extract(AAChange, "^[^,]+"), "p\\.\\w+"))


for (id in unique(variant_key2$position[is.na(variant_key2$aa_change)])){
    tmp <- CH_AAchange[CH_AAchange$position %in% id,]
    if (nrow(tmp) == 1){
        variant_key2$aa_change[which(variant_key2$position == id)] <- tmp$Protein
    }
}

# variant_key2$aa_change <- gsub("\\*", "\\\\*", variant_key2$aa_change)
# 
# variant_key2$aa_change <- paste0("*", variant_key2$Gene, "* ",
#                                  variant_key2$aa_change)        
variant_key2$aa_change <- paste0(variant_key2$Gene, " ", variant_key2$aa_change)

variant_key["aa_change"] <- ""
for (i in 1:nrow(variant_key)){
    variant_key$aa_change[i] <- variant_key2$aa_change[variant_key2$position %in% variant_key$position[i]][1]
}

lab_map <- variant_key %>%
    transmute(position, aa_change) %>%
    deframe()

boundary_idx <- variant_key %>% filter(!isCH) %>% nrow()

p <- ggplot() +
    geom_tile(
        data = data_pat0 %>% filter(TVAF == 0),
        aes(x = Sample, y = position),
        fill = "grey92",
        color = "white", linewidth = 0.2, width = 0.95, height = 0.95
    ) +
    geom_tile(
        data = data_pat0 %>% filter(TVAF > 0),
        aes(x = Sample, y = position, fill = TVAF),
        color = "white", linewidth = 0.2, width = 0.95, height = 0.95
    ) +
    scale_fill_gradientn(
        name   = "VAF",
        colours = c("white", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
        trans   = pseudo_log_trans(sigma = 0.01),
        limits  = c(0, 1),
        breaks  = c(0.25, 0.50, 0.75),
        labels  = label_percent(accuracy = 1),
        oob     = scales::squish
    ) +
    scale_y_discrete(
        limits = variant_key$position,
        labels = lab_map,
        drop = FALSE
    ) +
    scale_x_discrete(labels = sample_labels) +
    labs(x = "Sample", y = "Gene") +
    theme_minimal(base_size = 12) +
    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
        axis.text.y = element_text(size=11),
        axis.title = element_blank(),
        legend.text = element_text(size = 8)
    ) +
    { if(boundary_idx > 0 && boundary_idx < nrow(variant_key))
        geom_hline(yintercept = boundary_idx + 0.5, size = 0.6, color = "black")
        else
            NULL }

pdf("Output/Figures/Oncoplots/oncoplot_CLL_1107.pdf", width = 5, height = 7)
    print(p)
dev.off()

   ggsave(
  filename = "Output/Figures/Oncoplots/oncoplot_CLL_1107.png",
  plot = p,
  width = 5,
  height = 7,
  dpi = 300,
  bg = "white"
)

#Fishplot CLL 1107 ----
library(fishplot)

pat <- "CLL_1107"
samples_order  <- c("CLL_1107_CLL","CLL_1107_1","CLL_1107_2","CLL_1107_RT")
samples_labels <- c("C1D1","C7D1","2-FU","RT")
mut_positions  <- c(
  "chr2_25241570_25241570_G_A",
  "chr2_25239130_25239130_C_T",
  "chr7_140753334_140753334_T_C"
)

# CCF ≈ 2*VAF
df <- data %>%
  filter(Patient == pat, Sample %in% samples_order, position %in% mut_positions) %>%
  group_by(position, Sample) %>%
  summarise(TVAF = max(TVAF, na.rm = TRUE), .groups = "drop") %>%
  complete(position = mut_positions, Sample = samples_order, fill = list(TVAF = 0)) %>%
  mutate( #get VAF from targeted seq when not found in WES
    TVAF = ifelse(
      position == "chr2_25241570_25241570_G_A" & Sample == "CLL_1107_2",
      CH14_data %>%
        filter(Sample == "CLL_1107_2",
               position == "chr2_25241570_25241570_G_A") %>%
        pull(TVAF),
      TVAF
    ),
    CCF = 2*TVAF
  ) %>%
  arrange(match(position, mut_positions), match(Sample, samples_order))


frac.table <- df %>%
  select(position, Sample, CCF) %>%
  tidyr::pivot_wider(names_from = Sample, values_from = CCF) %>%
  arrange(match(position, mut_positions)) %>%
  select(-position) %>%
  as.matrix()

frac.table <- frac.table * 100

parents <- rep(0, nrow(frac.table))
clone.labels <- mut_positions
timepoints <- c(0,6,30,62)

fish <- createFishObject(
  frac.table   = frac.table,
  parents      = parents,
  timepoints   = timepoints,
  clone.labels = clone.labels,
  fix.missing.clones = TRUE
)

fish <- setCol(fish, c("#fdb863", "#FF800e", "#08306b"))

fish <- layoutClones(fish)


fishPlot(
  fish,
  shape      = "spline",
  vlines     = timepoints,
  vlab       = samples_labels,
  #pad.left = 0.01,
  cex.vlab   = 0.9,
  cex.title  = 0.9,
  border     = 0.6,
  col.border = "#333333",
  bg.type    = "solid",
  bg.col     = "white"
)

timepoints <- c(0, 6, 30, 62)  # months

axis(
  side = 1,                         
  at   = timepoints,                
  labels = timepoints,               
  line = 1,                          
  cex.axis = 0.8
)

mtext("Months", side = 1, line = 3)  


gene.labels <- c("TI-CH","RT-promoting CH",  "CLL")  
legend(
  "topright",                 
  legend = gene.labels,
  fill   = fish@col,          
  border = "#333333",
  cex    = 0.8,
  bty    = "n"               
)
dev.off()

pdf("Output/Figures/CLL_1107_fishplot.pdf", width = 12, height = 6)
fishPlot(
  fish,
  shape      = "spline",
  vlines     = timepoints,
  vlab       = samples_labels,
  #pad.left = 0.01,
  cex.vlab   = 0.9,
  cex.title  = 0.9,
  border     = 0.6,
  col.border = "#333333",
  bg.type    = "solid",
  bg.col     = "white"
)

timepoints <- c(0, 6, 30, 62)  # months

axis(
  side = 1,                         
  at   = timepoints,                
  labels = timepoints,               
  line = 1,                          
  cex.axis = 0.8
)

mtext("Months", side = 1, line = 3)  


gene.labels <- c("TI-CH","RT-promoting CH",  "CLL")  
legend(
  "topright",                 
  legend = gene.labels,
  fill   = fish@col,          
  border = "#333333",
  cex    = 0.8,
  bty    = "n"               
)
dev.off()


# Oncoplot CLL 1271 ----
data_pat <- data %>%
  filter(Patient == "CLL_1271") %>%
  filter(Sample %in% c("CLL_1271_1", "CLL_1271_3", "CLL_1271_CLL", "CLL_1271_RT")) 

sample_order <- c("CLL_1271_1", "CLL_1271_3", "CLL_1271_CLL", "CLL_1271_RT")
sample_labels <- c(
  CLL_1271_1 = "C7D1", CLL_1271_3 = "4-FU", CLL_1271_CLL = "CLL", CLL_1271_RT = "RT"
)

data_pat <- data_pat %>% mutate(Sample = factor(Sample, levels = sample_order))

variant_key <- data_pat %>%
  mutate(isCH = coalesce(isCH, FALSE)) %>%
  distinct(position, Gene, isCH) %>%
  arrange(isCH, desc(Gene), position)

data_pat0 <- data_pat %>%
  complete(
    position = variant_key$position,
    Sample   = levels(data_pat$Sample),
    fill     = list(TVAF = 0)
  ) %>%
  left_join(variant_key, by = "position") %>%
  mutate(position = factor(position, levels = variant_key$position))


variant_key2 <- distinct(merge(variant_key, data_pat[,c(2,13)], all.x = TRUE))
variant_key2 <- variant_key2 %>%
    mutate(aa_change = str_extract(str_extract(AAChange, "^[^,]+"), "p\\.\\w+"))


for (id in unique(variant_key2$position[is.na(variant_key2$aa_change)])){
    tmp <- CH_AAchange[CH_AAchange$position %in% id,]
    if (nrow(tmp) == 1){
        variant_key2$aa_change[which(variant_key2$position == id)] <- tmp$Protein
    }
}

# variant_key2$aa_change <- gsub("\\*", "\\\\*", variant_key2$aa_change)
# 
# variant_key2$aa_change <- paste0("*", variant_key2$Gene, "* ",
#                                  variant_key2$aa_change)        
variant_key2$aa_change <- paste0(variant_key2$Gene, " ", variant_key2$aa_change)

variant_key["aa_change"] <- ""
for (i in 1:nrow(variant_key)){
    variant_key$aa_change[i] <- variant_key2$aa_change[variant_key2$position %in% variant_key$position[i]][1]
}

lab_map <- variant_key %>%
    transmute(position, aa_change) %>%
    deframe()

boundary_idx <- variant_key %>% filter(!isCH) %>% nrow()

p <- ggplot() +
  geom_tile(
    data = data_pat0 %>% filter(TVAF == 0),
    aes(x = Sample, y = position),
    fill = "grey92", color = "white", linewidth = 0.2, width = 0.95, height = 0.95
  ) +
  geom_tile(
    data = data_pat0 %>% filter(TVAF > 0),
    aes(x = Sample, y = position, fill = TVAF),
    color = "white", linewidth = 0.2, width = 0.95, height = 0.95
  ) +
  scale_fill_gradientn(
    name   = "VAF",
    colours = c("white", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
    trans   = pseudo_log_trans(sigma = 0.01),
    limits  = c(0, 1),
    breaks  = c(0.25, 0.50, 0.75),
    labels  = label_percent(accuracy = 1),
    oob     = scales::squish
  ) +
  scale_y_discrete(limits = variant_key$position, labels = lab_map, drop = FALSE) +
  scale_x_discrete(labels = sample_labels) +
  labs(x = "Sample", y = "Gene") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
    axis.text.y = element_text(size = 11),
    axis.title = element_blank(),
    legend.text = element_text(size = 8)
  ) +
  { if(boundary_idx > 0 && boundary_idx < nrow(variant_key))
    geom_hline(yintercept = boundary_idx + 0.5, size = 0.6, color = "black")
    else NULL }

pdf("Output/Figures/Oncoplots/oncoplot_CLL_1271.pdf", width = 6, height = 13)
print(p)
dev.off()

 ggsave(
  filename = "Output/Figures/Oncoplots/oncoplot_CLL_1271.png",
  plot = p, width = 6, height = 13, dpi = 300, bg = "white"
)

# Oncoplot CLL 90235 ----
data_pat <- data %>%
  filter(Patient == "CLL_90235") 

sample_order <- c("CLL_90235_0", "CLL_90235_CLL", "CLL_90235_RT")
sample_labels <- c(
  CLL_90235_0 = "C1D1 CD19-", CLL_90235_CLL = "CLL", CLL_90235_RT = "RT"
)

data_pat <- data_pat %>% mutate(Sample = factor(Sample, levels = sample_order))

variant_key <- data_pat %>%
  mutate(isCH = coalesce(isCH, FALSE)) %>%
  group_by(position) %>%
  summarise(
    Gene = dplyr::first(sort(unique(Gene), decreasing = TRUE)),
    isCH = any(isCH),
    .groups = "drop"
  ) %>%
  arrange(isCH, desc(Gene), position)

data_pat0 <- data_pat %>%
  complete(
    position = variant_key$position,
    Sample   = levels(data_pat$Sample),
    fill     = list(TVAF = 0)
  ) %>%
  left_join(variant_key, by = "position") %>%
  mutate(position = factor(position, levels = variant_key$position))


variant_key2 <- distinct(merge(variant_key, data_pat[,c(2,13)], all.x = TRUE))
variant_key2 <- variant_key2 %>%
    mutate(aa_change = str_extract(str_extract(AAChange, "^[^,]+"), "p\\.\\w+"))


for (id in unique(variant_key2$position[is.na(variant_key2$aa_change)])){
    tmp <- CH_AAchange[CH_AAchange$position %in% id,]
    if (nrow(tmp) == 1){
        variant_key2$aa_change[which(variant_key2$position == id)] <- tmp$Protein
    }
}

# variant_key2$aa_change <- gsub("\\*", "\\\\*", variant_key2$aa_change)
# 
# variant_key2$aa_change <- paste0("*", variant_key2$Gene, "* ",
#                                  variant_key2$aa_change)        
variant_key2$aa_change <- paste0(variant_key2$Gene, " ", variant_key2$aa_change)

variant_key["aa_change"] <- ""
for (i in 1:nrow(variant_key)){
    variant_key$aa_change[i] <- variant_key2$aa_change[variant_key2$position %in% variant_key$position[i]][1]
}

lab_map <- variant_key %>%
    transmute(position, aa_change) %>%
    deframe()

boundary_idx <- variant_key %>% filter(!isCH) %>% nrow()

p <- ggplot() +
  geom_tile(
    data = data_pat0 %>% filter(TVAF == 0),
    aes(x = Sample, y = position),
    fill = "grey92", color = "white", linewidth = 0.2, width = 0.95, height = 0.95
  ) +
  geom_tile(
    data = data_pat0 %>% filter(TVAF > 0),
    aes(x = Sample, y = position, fill = TVAF),
    color = "white", linewidth = 0.2, width = 0.95, height = 0.95
  ) +
  scale_fill_gradientn(
    name   = "VAF",
    colours = c("white", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
    trans   = pseudo_log_trans(sigma = 0.01),
    limits  = c(0, 1),
    breaks  = c(0.25, 0.50, 0.75),
    labels  = label_percent(accuracy = 1),
    oob     = scales::squish
  ) +
  scale_y_discrete(limits = variant_key$position, labels = lab_map, drop = FALSE) +
  scale_x_discrete(labels = sample_labels) +
  labs(x = "Sample", y = "Gene") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
    axis.text.y = element_text(size = 11),
    axis.title = element_blank(),
    legend.text = element_text(size = 8)
  ) +
  { if(boundary_idx > 0 && boundary_idx < nrow(variant_key))
    geom_hline(yintercept = boundary_idx + 0.5, size = 0.6, color = "black")
    else NULL }

pdf("Output/Figures/Oncoplots/oncoplot_CLL_90235.pdf", width = 6, height = 6)
print(p)
dev.off()

ggsave(
  filename = "Output/Figures/Oncoplots/oncoplot_CLL_90235.png",
  plot = p, width = 6, height = 6, dpi = 300, bg = "white"
)

#Fishplot CLL 90235 ----

pat <- "CLL_90235"
samples_order  <- c("CLL_90235_CLL","CLL_90235_0","CLL_90235_RT")
samples_labels <- c("C1D1","C1D1 CD19-","RT")
mut_positions  <- c(
  "chr2_25240439_25240439_G_A",
  "chr15_41749220_41749221_TG_T"
)

# CCF ≈ 2*VAF
df <- data %>%
  filter(Patient == pat, Sample %in% samples_order, position %in% mut_positions) %>%
  group_by(position, Sample) %>%
  summarise(TVAF = max(TVAF, na.rm = TRUE), .groups = "drop") %>%
  complete(position = mut_positions, Sample = samples_order, fill = list(TVAF = 0)) %>%
  mutate( #get VAF from targeted seq when not found in WES
    TVAF = ifelse(
      position == "chr2_25241570_25241570_G_A" & Sample == "CLL_1107_2",
      CH14_data %>%
        filter(Sample == "CLL_1107_2",
               position == "chr2_25241570_25241570_G_A") %>%
        pull(TVAF),
      TVAF
    ),
    CCF = 2*TVAF
  ) %>%
  arrange(match(position, mut_positions), match(Sample, samples_order))

#fuse _CLL and _0 (same time point)
wide <- df %>%
  select(position, Sample, TVAF) %>%
  pivot_wider(names_from = Sample, values_from = TVAF)

wide <- wide %>%
  mutate(
    TVAF_merged_0 = dplyr::case_when(
      position == "chr2_25240439_25240439_G_A"   ~ `CLL_90235_0`,
      position == "chr15_41749220_41749221_TG_T" ~ `CLL_90235_CLL`,
      TRUE ~ coalesce(`CLL_90235_0`, `CLL_90235_CLL`, 0)
    ),
    TVAF_RT = coalesce(`CLL_90235_RT`, 0)
  )

df_merged <- bind_rows(
  wide %>% transmute(position, Sample = "CLL_90235_0", TVAF = TVAF_merged_0),
  wide %>% transmute(position, Sample = "CLL_90235_RT", TVAF = TVAF_RT)
) %>%
  mutate(CCF = 2 * TVAF)

samples_order_merged  <- c("CLL_90235_0", "CLL_90235_RT")
samples_labels_merged <- c("C1D1", "RT")  

frac.table <- df_merged %>%
  select(position, Sample, CCF) %>%
  tidyr::pivot_wider(names_from = Sample, values_from = CCF) %>%
  arrange(match(position, mut_positions)) %>%
  select(all_of(samples_order_merged)) %>%
  as.matrix()

frac.table <- frac.table * 100

parents <- rep(0, nrow(frac.table))
clone.labels <- mut_positions
timepoints <- c(0,64)

fish <- createFishObject(
  frac.table   = frac.table,
  parents      = parents,
  timepoints   = timepoints,
  clone.labels = clone.labels,
  fix.missing.clones = TRUE
)

fish <- setCol(fish, c("#fdb863", "#08306b"))

fish <- layoutClones(fish)


fishPlot(
  fish,
  shape      = "spline",
  vlines     = timepoints,
  vlab       = samples_labels_merged,
  #pad.left = 0.01,
  cex.vlab   = 0.9,
  cex.title  = 0.9,
  border     = 0.6,
  col.border = "#333333",
  bg.type    = "solid",
  bg.col     = "white"
)

timepoints <- c(0, 64)  # months

axis(
  side = 1,                         
  at   = timepoints,                
  labels = timepoints,               
  line = 1,                          
  cex.axis = 0.8
)

mtext("Months", side = 1, line = 3)  


gene.labels <- c("TI-CH", "CLL")  
legend(
  "topright",                 
  legend = gene.labels,
  fill   = fish@col,          
  border = "#333333",
  cex    = 0.8,
  bty    = "n"               
)
dev.off()

pdf("Output/Figures/CLL_90235_fishplot.pdf", width = 10, height = 5)

fishPlot(
  fish,
  shape      = "spline",
  vlines     = timepoints,
  vlab       = samples_labels_merged,
  #pad.left = 0.01,
  cex.vlab   = 0.9,
  cex.title  = 0.9,
  border     = 0.6,
  col.border = "#333333",
  bg.type    = "solid",
  bg.col     = "white"
)

timepoints <- c(0, 64)  # months

axis(
  side = 1,                         
  at   = timepoints,                
  labels = timepoints,               
  line = 1,                          
  cex.axis = 0.8
)

mtext("Months", side = 1, line = 3)  


gene.labels <- c("TI-CH", "CLL")  
legend(
  "topright",                 
  legend = gene.labels,
  fill   = fish@col,          
  border = "#333333",
  cex    = 0.8,
  bty    = "n"               
)
dev.off()


# Oncoplot CLL 100585 ----
data_pat <- data %>% filter(Patient == "CLL_100585")

sample_order <- c("CLL_100585_0", "CLL_100585_CLL", "CLL_100585_RT")
sample_labels <- c(
  CLL_100585_0 = "C1D1 CD19-", CLL_100585_CLL = "CLL", CLL_100585_RT = "RT"
)

data_pat <- data_pat %>% mutate(Sample = factor(Sample, levels = sample_order))

variant_key <- data_pat %>%
  mutate(isCH = coalesce(isCH, FALSE)) %>%
  group_by(position) %>%
  summarise(
    Gene = dplyr::first(sort(unique(Gene), decreasing = TRUE)),
    isCH = any(isCH),
    .groups = "drop"
  ) %>%
  arrange(isCH, desc(Gene), position)

data_pat0 <- data_pat %>%
  complete(
    position = variant_key$position,
    Sample   = levels(data_pat$Sample),
    fill     = list(TVAF = 0)
  ) %>%
  left_join(variant_key, by = "position") %>%
  mutate(position = factor(position, levels = variant_key$position))

lab_map <- variant_key %>% transmute(position, Gene) %>% deframe()
boundary_idx <- variant_key %>% filter(!isCH) %>% nrow()
# 
# p <- ggplot() +
#   geom_tile(
#     data = data_pat0 %>% filter(TVAF == 0),
#     aes(x = Sample, y = position),
#     fill = "grey92", color = "white", linewidth = 0.2, width = 0.95, height = 0.95
#   ) +
#   geom_tile(
#     data = data_pat0 %>% filter(TVAF > 0),
#     aes(x = Sample, y = position, fill = TVAF),
#     color = "white", linewidth = 0.2, width = 0.95, height = 0.95
#   ) +
#   scale_fill_gradientn(
#     name   = "VAF",
#     colours = c("white", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
#     trans   = pseudo_log_trans(sigma = 0.01),
#     limits  = c(0, 1),
#     breaks  = c(0.25, 0.50, 0.75),
#     labels  = label_percent(accuracy = 1),
#     oob     = scales::squish
#   ) +
#   scale_y_discrete(limits = variant_key$position, labels = lab_map, drop = FALSE) +
#   scale_x_discrete(labels = sample_labels) +
#   labs(x = "Sample", y = "Gene") +
#   theme_minimal(base_size = 12) +
#   theme(
#     panel.grid = element_blank(),
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     axis.text.y = element_text(face = "italic"),
#     axis.title = element_blank(),
#     legend.text = element_text(size = 8)
#   ) +
#   { if(boundary_idx > 0 && boundary_idx < nrow(variant_key))
#     geom_hline(yintercept = boundary_idx + 0.5, size = 0.6, color = "black")
#     else NULL }
# 
# print(p)
# 
# ggsave(
#   filename = "Output/Figures/Oncoplots/oncoplot_CLL_100585.png",
#   plot = p, width = 6, height = 9, dpi = 300, bg = "white"
# )

#version with reclassified variants:
data_pat <- data_pat %>%
  mutate(isCH = if_else(position %in% c("chrX_155090782_155090782_A_G",
                                        "chr2_197402110_197402110_T_C"),
                        FALSE, isCH))

variant_key <- data_pat %>%
  mutate(isCH = coalesce(isCH, FALSE)) %>%
  group_by(position) %>%
  summarise(
    Gene = dplyr::first(sort(unique(Gene), decreasing = TRUE)),
    isCH = any(isCH),
    .groups = "drop"
  ) %>%
  arrange(isCH, desc(Gene), position)

data_pat0 <- data_pat %>%
  complete(
    position = variant_key$position,
    Sample   = levels(data_pat$Sample),
    fill     = list(TVAF = 0)
  ) %>%
  left_join(variant_key, by = "position") %>%
  mutate(position = factor(position, levels = variant_key$position))

variant_key2 <- distinct(merge(variant_key, data_pat[,c(2,13)], all.x = TRUE))
variant_key2 <- variant_key2 %>%
    mutate(aa_change = str_extract(str_extract(AAChange, "^[^,]+"), "p\\.\\w+"))


for (id in unique(variant_key2$position[is.na(variant_key2$aa_change)])){
    tmp <- CH_AAchange[CH_AAchange$position %in% id,]
    if (nrow(tmp) == 1){
        variant_key2$aa_change[which(variant_key2$position == id)] <- tmp$Protein
    }
}

# variant_key2$aa_change <- gsub("\\*", "\\\\*", variant_key2$aa_change)
# 
# variant_key2$aa_change <- paste0("*", variant_key2$Gene, "* ",
#                                  variant_key2$aa_change)        
variant_key2$aa_change <- paste0(variant_key2$Gene, " ", variant_key2$aa_change)

variant_key["aa_change"] <- ""
for (i in 1:nrow(variant_key)){
    variant_key$aa_change[i] <- variant_key2$aa_change[variant_key2$position %in% variant_key$position[i]][1]
}

lab_map <- variant_key %>%
    transmute(position, aa_change) %>%
    deframe()

boundary_idx <- variant_key %>% filter(!isCH) %>% nrow()

p <- ggplot() +
  geom_tile(
    data = data_pat0 %>% filter(TVAF == 0),
    aes(x = Sample, y = position),
    fill = "grey92", color = "white", linewidth = 0.2, width = 0.95, height = 0.95
  ) +
  geom_tile(
    data = data_pat0 %>% filter(TVAF > 0),
    aes(x = Sample, y = position, fill = TVAF),
    color = "white", linewidth = 0.2, width = 0.95, height = 0.95
  ) +
  scale_fill_gradientn(
    name   = "VAF",
    colours = c("white", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
    trans   = pseudo_log_trans(sigma = 0.01),
    limits  = c(0, 1),
    breaks  = c(0.25, 0.50, 0.75),
    labels  = label_percent(accuracy = 1),
    oob     = scales::squish
  ) +
  scale_y_discrete(limits = variant_key$position, labels = lab_map, drop = FALSE) +
  scale_x_discrete(labels = sample_labels) +
  labs(x = "Sample", y = "Gene") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
    axis.text.y = element_text(size = 11),
    axis.title = element_blank(),
    legend.text = element_text(size = 8)
  ) +
  { if(boundary_idx > 0 && boundary_idx < nrow(variant_key))
    geom_hline(yintercept = boundary_idx + 0.5, size = 0.6, color = "black")
    else NULL }
pdf("Output/Figures/Oncoplots/oncoplot_CLL_100585_mod.pdf", width = 6,
    height = 9)
print(p)
dev.off()

ggsave(
  filename = "Output/Figures/Oncoplots/oncoplot_CLL_100585_mod.png",
  plot = p, width = 6, height = 9, dpi = 300, bg = "white"
)



