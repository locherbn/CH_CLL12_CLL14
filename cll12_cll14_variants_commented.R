# ==============================================================================
# Baseline CH variants in CLL12 (C1D1) and CLL14 (C7D1) script
#
# Author: Benjamin Locher
#
# Description: CH variants CLL12, CLL14
#
# R version 4.2.2
#
# Input: Sequencing and Patient Data CLL12 and CLL14
#
# Output: Tables, Figures
# ==============================================================================
# Dependencies   #####
library(dplyr)
library(writexl)
library(readxl)
library(ggalluvial)
library(ggplot2)
library(tableone)
library(survival)
library(survminer)
library(finalfit)
library(ggsignif)
library(tab)
library(tidyr)
library(insight)
library(forestplot)
library(RColorBrewer)
library(table1)
library(kableExtra)
library(ggthemes)
library(openxlsx)

#setwd ...

# Loading and Merging CLL12 and CLL14 Data ----
#Patient Data
pat12_CH <- readRDS("data/pat12.rds")
pat12_CH <- pat12_CH%>%filter(Patient.ID != "115615") #exclude pat with contaminated sample
pat12_CH$Patient.ID <- gsub("^0+", "", pat12_CH$Patient.ID) # Remove leading zeros

pat14_CH <- readRDS("data/pat14.rds")%>%filter(!is.na(mCH)) #without excluded patients

#dose intensity data:
di_CLL14 <- read_xlsx("data/CLL14_Update_doseintensity.xlsx")
names(di_CLL14)[names(di_CLL14) == "PatientID"] <- "Patient.ID"
pat14_CH <- left_join(pat14_CH, di_CLL14%>%select(Patient.ID, dose_int_V, dose_int_Clb))

#Somatic variants
load('data/seqdata_filtered12.RData') 
df.somatic.hotspots12 <- df.somatic.hotspots #complete somatic variant list (incl. hotspots)
df.somatic.hotspots12 <- df.somatic.hotspots12%>%filter(Sample != "115615") #exclude pat with contaminated sample
df.somatic.hotspots12 <- df.somatic.hotspots12%>%filter(!mutID %in% c("100585_chr2_197402110_197402110_T_C","100585_chrX_155090782_155090782_A_G")) #exclude CLL variants in pat with contamination (but keep m-CH Mutation)
df.somatic.hotspots12$Patient.ID <- gsub("^0+", "", df.somatic.hotspots12$Patient.ID) # Remove leading zeros

load('data/seqdata_filtered14.RData')
df.somatic.hotspots14 <- df.somatic.hotspots%>%filter(Visite == "C7D1")%>%
  filter(Patient.ID %in% pat14_CH$Patient.ID) #complete somatic variant list (incl. hotspots) without excluded patients, only C7D1 variants

rm(df.germline,df.snp,df.somatic,df.somatic.hotspots, df.somatic.plus, df.syn, df.val) #additional variants, not used here 

#Functions and themes
source("src/global_functions_themes.R") 

#add chclass (t-CH, m-CH) to CLL12 somatic variant list
tchgenes <- c("BAX", "BCL2L1", "BAK1", "BCL2")
df.somatic.hotspots12$mchgenes <- df.somatic.hotspots12$Gene %in% mchgenes$Gene 
df.somatic.hotspots12$tchgenes <- df.somatic.hotspots12$Gene %in% tchgenes

df.somatic.hotspots12$chclass <- ifelse(df.somatic.hotspots12$mchgenes, "m-CH", ifelse(df.somatic.hotspots12$tchgenes, "t-CH", "CLL"))

#merge CLL12 and CLL14 variants
df.somatic.hotspots12$Study <-"CLL12"
df.somatic.hotspots14$Study <-"CLL14"
df.somatic.hotspots12$Nopat <- nrow(pat12_CH) #number of pat in CLL12
df.somatic.hotspots14$Nopat <- nrow(pat14_CH) #number of pat in CLL14
df.somatic.hotspots14$Patient.ID <- as.character(df.somatic.hotspots14$Patient.ID)

df.somatic.hotspots <- bind_rows(df.somatic.hotspots12,df.somatic.hotspots14)

#FIGURE: Gene mutation prevalence plot (mCH and t-CH) in each study ----
df.somatic.hotspots %>% 
  filter(chclass == "t-CH" | chclass == "m-CH") %>%
  dplyr::select(Sample, Gene, Study, Nopat) %>% 
  data.frame %>% 
  unique  %>% #for gene mutation prevalence, ignore multiple mutations in same gene in same patient
  group_by(Study)%>%
  dplyr::select(Gene, Nopat) %>% 
  table %>% 
  data.frame %>% 
  filter(Study == "CLL12" & Nopat == 276 | Study == "CLL14" & Nopat == 344)%>% #filter for meaningful combinations
  mutate(Nopat = as.numeric(as.character(Nopat)),
         Freq = as.numeric(as.character(Freq)),
         prev = Freq / Nopat)%>% #frequency by number of patients in each study
  arrange(prev)-> prev.table

prev.table$Study <- factor(prev.table$Study, levels = c("CLL14", "CLL12")) #level

#gene order for plot according to mean prevalence of CLL12 and 14
ordered_genes <- prev.table %>%
  group_by(Gene) %>%
  summarize(mean_prev = mean(prev, na.rm = TRUE)) %>%
  arrange(desc(mean_prev)) %>%
  pull(Gene)

ggplot(data = prev.table, aes(x = factor(Gene, levels = ordered_genes), y = prev, fill = Study)) +
  geom_bar(stat="identity", width=0.7, position = position_dodge2(width = 9, 
                                                                  preserve = "single")) +
  xlab("Gene") +
  ylab("Percentage of Patients with Mutation") +
  labs(fill = "Study") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0, 0), limits = c(0,0.41)) +  # Optional: to show percentage format
  my_theme()+
  scale_fill_manual(values = c("#00315A", "#FF800e"))+
  labs(fill = " ")+
  theme(strip.text = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.80, 0.65),
        legend.spacing.y = unit(0.2, "cm"),
        legend.key.size= unit(0.6, "cm"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 13),
        axis.title.y = element_text(size = 13, face = "bold"),
        axis.title.x = element_blank(),
        axis.text.y=element_text(size = 11),
        axis.text.x=element_text(angle=45,hjust=1,
                                 face="italic",size=10)) -> grp.prev
grp.prev

png("output/figures/2B_gene_mut_prev.png",width=9, height=4,units="in",
    res=500)
grp.prev
dev.off()

#SUPP TABLE: CH Gene Mutation Prevalence and CHIP Gene Mutation Prevalence, CLL12, CLL14 and pooled ----
df_base <- df.somatic.hotspots %>%
  filter(chclass %in% c("t-CH", "m-CH")) %>%
  distinct(Sample, Gene, Study, TVAF, Nopat, mutID)

mut_all <- df_base %>%
  group_by(Study, Gene, Nopat) %>%
  summarise(
    N_CH_pat = n_distinct(Sample),
    N_CH_mutations = n(),
    .groups = "drop"
  ) %>%
  mutate(CH_Prevalence = N_CH_pat / Nopat)

mut_chip <- df_base %>%
  filter(TVAF >= 0.02) %>%
  group_by(Study, Gene, Nopat) %>%
  summarise(
    N_CHIP_pat = n_distinct(Sample),
    N_CHIP_mutations = n(),
    .groups = "drop"
  ) %>%
  mutate(CHIP_Prevalence = N_CHIP_pat / Nopat)

mutation_summary <- full_join(mut_all, mut_chip, by = c("Study", "Gene", "Nopat")) %>%
  replace_na(list(
    N_CH_pat = 0, CH_Prevalence = 0,
    N_CH_mutations = 0,
    N_CHIP_pat = 0, CHIP_Prevalence = 0,
    N_CHIP_mutations = 0
  )) %>%
  select(-Nopat) %>%
  arrange(Study, desc(CH_Prevalence))

mutation_summary_cll12 <- mutation_summary %>%
  filter(Study == "CLL12")

mutation_summary_cll14 <- mutation_summary %>%
  filter(Study == "CLL14")

mutation_summary_pooled <- mutation_summary %>%
  group_by(Gene) %>%
  summarise(
    N_CH_pat = sum(N_CH_pat, na.rm = TRUE),
    N_CH_mutations = sum(N_CH_mutations, na.rm = TRUE),
    N_CHIP_pat = sum(N_CHIP_pat, na.rm = TRUE),
    N_CHIP_mutations = sum(N_CHIP_mutations, na.rm = TRUE),
    CH_Prevalence = N_CH_pat / 620,
    CHIP_Prevalence = N_CHIP_pat / 620,
    .groups = "drop"
  )%>%
  arrange(desc(CH_Prevalence))

wb <- createWorkbook()
addWorksheet(wb, "CLL12")
addWorksheet(wb, "CLL14")
addWorksheet(wb, "Pooled")

writeData(wb, "CLL12", mutation_summary_cll12)
writeData(wb, "CLL14", mutation_summary_cll14)
writeData(wb, "Pooled", mutation_summary_pooled)

saveWorkbook(wb, file = "Output/R_tables/STabX_Mutprev_CH_CHIP.xlsx", overwrite = TRUE)

rm(df_base, mut_all, mut_chip, mutation_summary, mutation_summary_cll12, mutation_summary_cll14, mutation_summary_pooled, wb)

#SUPP TABLE: Table with Fisher Tests to check differences between CLL12 and CLL14 in gene mutations prevalence ----
results_list <- list() #initialize
unique_genes <- rev(unique(prev.table$Gene))

#loop to list gene mutation frequencies and prevalences, Fisher's exact test results for each gene
for (gene in unique_genes) {
  data_gene <- filter(prev.table, Gene == gene) 
  data_gene <- data_gene %>% arrange(Study)
  
  if (nrow(data_gene) == 2) { #if gene occurs in both studies
    study_levels <- c("CLL14", "CLL12")
    mat <- matrix(c(data_gene$Freq[match(study_levels, data_gene$Study)], #matrix for number of mutated and unmutated pat in each study
                    data_gene$Nopat[match(study_levels, data_gene$Study)] - data_gene$Freq[match(study_levels, data_gene$Study)]),
                  nrow = 2, byrow = TRUE,
                  dimnames = list(study_levels, c("mutated", "not mutated")))
    
    test <- fisher.test(mat) #Fisher's exact test 
    freqs <- setNames(data_gene$Freq[match(study_levels, data_gene$Study)], study_levels)
    percents <- setNames(round(100 * data_gene$Freq[match(study_levels, data_gene$Study)] / data_gene$Nopat[match(study_levels, data_gene$Study)], 2), study_levels)
    results_list[[gene]] <- list(Gene = gene, p.value = test$p.value, Frequencies = freqs, Percentages = percents)
  } else {
    results_list[[gene]] <- list(Gene = gene, p.value = NA, Frequencies = NA, Percentages = NA) #if gene doesn't occur in both studies
  }
}

results_df <- do.call(rbind, lapply(results_list, function(x) { #create data frame from list
  data.frame(Gene = x$Gene, p.value = x$p.value, 
             CLL14_Freq = x$Frequencies['CLL14'], CLL12_Freq = x$Frequencies['CLL12'],
             CLL14_Percent = x$Percentages['CLL14'], CLL12_Percent = x$Percentages['CLL12'])
}))
rownames(results_df) <- NULL
results_df <- results_df %>% slice(match(ordered_genes, results_df$Gene)) #reorder genes
column_order <- setdiff(names(results_df), c("p.value")) #reorder columns
column_order <- c(column_order, "p.value")
results_df <- results_df[, column_order]
rm(mat, grp.prev, column_order, data_gene, prev.table, test, freqs, gene, ordered_genes, percents, study_levels, percent)

#For comparison, consider only Genes with Freq >10 overall, corrected for multiple testing with Benjamini Hochberg method
results_df_top12 <- results_df %>% 
  slice(1:12)
results_df_top12$p.value.adjusted <- p.adjust(results_df_top12$p.value, method = "BH")
write_xlsx(results_df_top12, "Output/R_tables/STab3_Mutprev_Fisher_top12_BH.xlsx")

#FIGURE: Number of Mutations per Patient CLL14 C7D1 ----
mut_count14 <- df.somatic.hotspots14 %>%
  filter(chclass == "t-CH" | chclass == "m-CH")%>%
  group_by(Patient.ID) %>%
  summarize(mutations = n()) #number of mutations per patient

mutation_barplot14 <- mut_count14 %>%
  group_by(mutations) %>%
  summarize(num_patients = n()) #number of mutations distribution

mutation_barplot14_0 <- rbind(mutation_barplot14, #add number of pat with 0 mutations
                           c(0, nrow(pat14_CH)-sum(mutation_barplot14$num_patients)))
p.nom14<- #plot
  ggplot(mutation_barplot14_0, aes(x = mutations, y = num_patients)) +
  geom_bar(stat = "identity", fill = "#00315A", color = "black") +
  labs(x = "Number of CH Mutations", y = "Number of Patients")+
  scale_y_continuous(expand = c(0,0),
                     limits = c(0,150),
                     breaks = c(0,25, 50, 75, 100, 125))+
  scale_x_continuous(breaks = c(0:8),
                     limits = c(-0.45,8.45))+
  geom_text(aes(label = num_patients), vjust = -1, size = 4) +
  theme_classic()+
  theme(plot.margin = margin(t = 20, l=15, b = 15, r = 15),
        axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 11, color = "black"),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"))
p.nom14

png("output/figures/2C_nomut14.png",width=6.5, height=5,units="in",
    res=500)
p.nom14
dev.off()

#FIGURE: Number of Mutations per Patient CLL12 ----
mut_count12 <- df.somatic.hotspots12 %>%
  filter(chclass == "t-CH" | chclass == "m-CH")%>%
  group_by(Patient.ID) %>%
  summarize(mutations = n()) #number of mutations per patient

mutation_barplot12 <- mut_count12 %>%
  group_by(mutations) %>%
  summarize(num_patients = n()) #number of mutations distribution

mutation_barplot12_0 <- rbind(mutation_barplot12, #add number of pat with 0 mutations
                           c(0, nrow(pat12_CH)-sum(mutation_barplot12$num_patients)))
p.nom12<- 
  ggplot(mutation_barplot12_0, aes(x = mutations, y = num_patients)) +
  geom_bar(stat = "identity", fill = "#FF800e", color = "black") +
  labs(x = "Number of CH Mutations", y = "Number of Patients")+
  scale_y_continuous(expand = c(0,0),
                     limits = c(0,150),
                     breaks = c(0,25, 50, 75, 100, 125))+
  scale_x_continuous(breaks = c(0:8),
                     limits = c(-0.45,8.45))+
  geom_text(aes(label = num_patients), vjust = -1, size = 4) + # add labels for mutation counts
  theme_classic()+
  theme(plot.margin = margin(t = 20, l=15, b = 15, r = 15),
        axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 11, color = "black"),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"))
p.nom12

png("output/Figures/2C_nomut12.png",width=6.5, height=5,units="in",
    res=500)
p.nom12
dev.off()

rm(mutation_barplot12, mutation_barplot12_0, mutation_barplot14, mutation_barplot14_0, mut_count12, mut_count14)

#FIGURE: CH prevalence (incl. t-CH)----
#get CLL14 treatment arm information and add to pat14_CH
trt <- read.csv("Data/PatientID_CLL14_C7D1_tx.csv", sep = ";")
pat14_CH <- left_join(pat14_CH, trt, by = "Patient.ID")

#get CLL12 treatment arm information, preprocess and add to pat12_CH and df.somatic.hotspots
trt <- read_xlsx('Data/CLL12_Endexport 2022_CHIP_20240910.xlsx')
trt <- trt %>% 
  rename(Arm = `Treatment arm according to randomization/registration`,
                      Patient.ID = `Patient identification GCLLSG`)%>% 
  mutate(Patient.ID = as.character(Patient.ID))
pat12_CH <- left_join(pat12_CH, trt[,c(2,4)], by = "Patient.ID")
df.somatic.hotspots <- df.somatic.hotspots %>%
  left_join(trt[, c("Patient.ID", "Arm")], by = "Patient.ID") %>%
  mutate(Arm = coalesce(Arm.y, Arm.x)) %>%
  select(-Arm.y)

#number of patients (nop) in each arm
nopVEN <- pat14_CH%>%
  filter (Arm == "VEN")%>%
  select(.,Patient.ID)%>%
  unique()%>%nrow 

nopCLB <- pat14_CH%>%
  filter (Arm == "CLB")%>%
  select(.,Patient.ID)%>%
  unique()%>%nrow 

nopIBR <- pat12_CH%>%
  filter(Arm == "Ibrutinib")%>%
  select(.,Patient.ID)%>%
  unique()%>%nrow 

nopPLAC <- pat12_CH%>%
  filter(Arm == "Placebo")%>%
  select(.,Patient.ID)%>%
  unique()%>%nrow 

#data frame of number of mutated and unmutated patients in each arm 
df.somatic.hotspots %>% 
  filter(chclass == "t-CH" | chclass == "m-CH")%>%
  dplyr::select(Sample, Arm) %>% 
  data.frame %>% 
  unique  %>% 
  dplyr::select(Arm) %>% 
  table %>% 
  data.frame -> freq
freq$total <- c(nopCLB,nopIBR, nopPLAC, nopVEN)
freq %>% 
  mutate(neg = total-Freq)%>%
  gather(key = "cat", #transform to long format
         value = "no", - Arm,-total) -> freq
freq$cat <- factor(freq$cat, levels = c("neg", "Freq"), labels = c("CH-", "CH+")) #rename
freq$color.group <- factor(ifelse(freq$cat == "CH+", "group1", "group2"))
freq$Arm <- as.character(freq$Arm) 
freq$Arm[freq$Arm == "CLB"] <- "Chlorambucil + O"
freq$Arm[freq$Arm == "VEN"] <- "Venetoclax + O"
freq$Arm <- factor(freq$Arm, levels = c("Placebo", "Ibrutinib", "Chlorambucil + O", "Venetoclax + O"))
freq$Trial <- ifelse(freq$Arm %in% c("Placebo", "Ibrutinib"), "CLL12", "CLL14")

#Create CH prevalence plot
ggplot(freq, aes(x = recode(Arm, 
                            "Chlorambucil + O" = "Clb-Obi", 
                            "Venetoclax + O" = "Ven-Obi"), 
                 y = no, fill = cat)) +
  geom_bar(stat = "identity", position = "fill", color = "black") +
  scale_fill_manual(values = c("#D3D3D3", "#00315A")) +
  geom_text(aes(label = no, group = as.factor(cat), color = color.group), 
            position = "fill", vjust = 4) +
  scale_color_manual(values = c("white", "black")) +
  guides(color = "none") +
  labs(x = "Treatment Arm", y = "Prevalence", fill = "") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  theme_classic() +
  theme(
    legend.text = element_text(size = 14),
    plot.margin = margin(t = 20, l = 15, b = 15),
    legend.title = element_text(size = 13),
    axis.title = element_text(size = 15, color = "black", face = "bold"),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    strip.background = element_blank(),
    strip.text = element_text(size = 14, face = "bold", vjust = 2.2)
  ) +
  facet_grid(~Trial, scales = "free_x", space = "free_x") -> prevCH

prevCH

png("output/figures/2A_CH_prevalence.png",width=7.5, height=5,units="in",
    res=500)
prevCH
dev.off()

rm(freq)

#Dose intensity in CLL14 ----

median(pat14_CH$dose_int_V, na.rm = TRUE)
median(pat14_CH$dose_int_Clb, na.rm = TRUE)

pat14_Ven <- pat14_CH%>%filter(Arm == "VEN")
pat14_Clb <- pat14_CH%>%filter(Arm == "CLB")

## VEN ----
pat14_Ven$DI_group <- NA
pat14_Ven$DI_group <- ifelse(pat14_Ven$dose_int_V < 70, "low",pat14_Ven$DI_group)
pat14_Ven$DI_group <- ifelse(pat14_Ven$dose_int_V >= 70, "high",pat14_Ven$DI_group)

ggplot(pat14_Ven, aes(x = DI_group, fill = mCH)) +
  geom_bar() +                       # default = stacked counts
  labs(title = "mCH by dose-intensity group",
       x = "DI group",
       y = "Number of patients",
       fill = "mCH status") +
  scale_fill_manual(values = c("TRUE" = "#0072B2",
                               "FALSE" = "#D55E00")) +
  theme_classic()

tbl <- table(pat14_Ven$DI_group, pat14_Ven$mCH, useNA = "no")
fisher.test(tbl)

#percentage
library(scales)
ggplot(pat14_Ven, aes(x = DI_group, fill = mCH)) +
  geom_bar(position = "fill", width = 0.7) +        # 100-%-Balken
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c("TRUE"  = "#0072B2",
                               "FALSE" = "#D55E00"),
                    name = "mCH status") +
  labs(title = "Prevalence of mCH within dose-intensity groups",
       x = "DI group",
       y = "Percentage of patients") +
  theme_classic()


## CLB ----
pat14_Clb$DI_group <- NA
pat14_Clb$DI_group <- ifelse(pat14_Clb$dose_int_Clb < 70, "low",pat14_Clb$DI_group)
pat14_Clb$DI_group <- ifelse(pat14_Clb$dose_int_Clb >= 70, "high",pat14_Clb$DI_group)

ggplot(pat14_Clb, aes(x = DI_group, fill = mCH)) +
  geom_bar() +                       # default = stacked counts
  labs(title = "mCH by dose-intensity group",
       x = "DI group",
       y = "Number of patients",
       fill = "mCH status") +
  scale_fill_manual(values = c("TRUE" = "#0072B2",
                               "FALSE" = "#D55E00")) +
  theme_classic()

tbl <- table(pat14_Clb$DI_group, pat14_Clb$mCH, useNA = "no")
fisher.test(tbl)

#percentage
library(scales)
ggplot(pat14_Clb, aes(x = DI_group, fill = mCH)) +
  geom_bar(position = "fill", width = 0.7) +        # 100-%-Balken
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c("TRUE"  = "#0072B2",
                               "FALSE" = "#D55E00"),
                    name = "mCH status") +
  labs(title = "Prevalence of mCH within dose-intensity groups",
       x = "DI group",
       y = "Percentage of patients") +
  theme_classic()



#FIGURE: CLL14 CH detection at Screening/C1D1 plot ----
df.somatic.ch.0_1 <- read_xlsx("Data/ch_detection2.xlsx") #Data frame of CH variants at C7D1 with Screening/C1D1 samples available

#create data frame for detection level of C7D1 variants at Screening/C1D1
df.plot <- data.frame(
  detlevel = c("filtered", "called", "consensus reads", "not detected"), #Detection level of C7D1 at Screening/C1D1
  count = c(
    sum(df.somatic.ch.0_1$det == "filtered"),
    sum(df.somatic.ch.0_1$det == "called"),
    sum(df.somatic.ch.0_1$det == "consensus reads"),
    sum(df.somatic.ch.0_1$det == "not detected")
  )
) 

df.plot$detlevel <- factor(df.plot$detlevel, #levels
                           levels = c("filtered", "called", 
                                      "consensus reads", "not detected"))

ggplot(data = df.plot, aes(x = "", y = count, fill = detlevel)) + #create plot
  geom_col(color = "black") +
  geom_text(aes(label = count), position = position_stack(vjust = 0.5), 
            color = c("White", "black", "black", "black")) +
  scale_fill_manual(values = c("filtered" = "#00315A", "called" = "#ff800e", 
                               "consensus reads" = "#c85200", 
                               "not detected" = "#898989"),
                    labels = c("Passed Filter", "Called as Variant", "In Raw Reads", "Below Detection Limit")) +
  scale_y_continuous(expand = c(0,0),
                     limits = c(0,200))+
  labs( 
    x = "", y = "Count", fill = "Detection Level \nat C1D1") +
  theme_classic()+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.text = element_text(size = 11),
        legend.title = element_text(size = 13),
        plot.margin = margin(t = 20, l=15, b = 15, r = 15),
        #plot.title = element_text(size = 12, face = "bold"),
        axis.text.y=element_text(size = 11, color = "black"),
        axis.ticks.x = element_blank(),
        axis.line = element_line(color = "black"),
        axis.ticks.y = element_line(color = "black")) -> CHdet
CHdet

png("output/figures/2D_CHdet.png",width=4, height=6,units="in",
    res=500)
CHdet
dev.off()
