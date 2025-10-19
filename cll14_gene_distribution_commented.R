# ______________________________________________________________________________
# Gene distribution in CLL14
#
# Author: Friederike Christen (modified Benjamin Locher)
#
# Description: Enrichtment of Genes in Treatment arms of CLL14
#
# Input: Sequencing Data
#
# Output: plots of clonal fitness, emerging/disappearing clones
# 
# ______________________________________________________________________________
########   Dependencies   #####
library(readxl)
library(writexl)
library(dplyr)
library(tidyr)
library(stringr)
library(reshape2)
library(ggplot2)
library(ggthemes)
library(ggsci)
library(reshape)
library(ggpubr)

#Load and preprocess sequencing and patient data ----

load('Data/patients14.RData') #sequencing data incl. patient table

source("SRC/global_functions_themes.R") #functions and themes

patC7 <- readRDS("data/pat14.rds") #patient with C7D1 CH data incorporated

patC7 <- patC7%>% #remove excluded patients
  filter(mCH != "NA")

patC7 <- merge(patC7, trt, by="Patient.ID")

#Table with mutation counts according to treatment arm (C7D1) ----
CHtable <- patC7%>%
  select(-contains("_CHIP"))%>% #look at CH, not CHIP
  filter(tCH == TRUE | mCH == TRUE)%>% #CH = tCH or mCH
  select(Patient.ID,mCH,tCH,mCHIP,SRSF2_CH:SETBP1_CH, Arm)%>%
  pivot_longer(SRSF2_CH:SETBP1_CH)%>% #long format
  mutate(value = ifelse(value == "TRUE", 1, 0))

countCH <- data.frame(table(CHtable$Arm, CHtable$name, CHtable$value))
colnames(countCH) <- c("Arm", "Gene", "Mut", "n")
countCH <- countCH%>%
  pivot_wider(names_from = c(Arm,Mut),
              values_from = n)
countCH$OR <- 0
countCH <- subset(countCH, VEN_1 + CLB_1 >4) #exclude genes with ≤4 mut

#SUPP TABLE 5:Fisher's exact test for distribution between Clb-Obi and Ven-Obi C7D1 ----
for(gene in countCH$Gene){
  countCH%>%
    filter(Gene == gene) -> tbl
  observed <- matrix(c(tbl$VEN_1, tbl$CLB_1, tbl$VEN_0, tbl$CLB_0), nrow = 2)
  fisher <- fisher.test(observed)
  countCH[countCH$Gene == gene, 'pvalue'] <- fisher$p.value
  countCH[countCH$Gene == gene, 'OR'] <- fisher$estimate
}
countCH$p.adjust <- p.adjust(countCH$pvalue, method = "BH")
write_xlsx(countCH, "Output/R_tables/STab5_fisher_arm_C7D1.xlsx")

#Table with mutation counts according to treatment arm 24MFU ----
pat24 <- readRDS("data/pat24MFU.rds")
chtable24 <- pat24%>%
  select(-contains("_CHIP"))%>%
  select(Patient.ID,SRSF2_CH:SETBP1_CH, Arm)%>%
  pivot_longer(SRSF2_CH:SETBP1_CH)%>%
  mutate(value = ifelse(value == "TRUE", 1, 0))
count24 <- data.frame(table(chtable24$Arm, chtable24$name, chtable24$value))
colnames(count24) <- c("Arm", "Gene", "Mut", "n")
count24 <- count24%>%
  pivot_wider(names_from = c(Arm,Mut),
              values_from = n)
count24$pvalue <- 0
count24$OR <- 0
count24 <- subset(count24, VEN_1 + CLB_1 >4) #exclude genes with ≤4 mut

#SUPP TABLE 6: Fisher's exact test for distribution between Clb-Obi and Ven-Obi 24MFU ----
for(gene in count24$Gene){
  count24%>%
    filter(Gene == gene)-> tbl
  observed <- matrix(c(tbl$VEN_1, tbl$CLB_1, tbl$VEN_0, tbl$CLB_0), nrow = 2)
  fisher <- fisher.test(observed)
  count24[count24$Gene == gene, 'pvalue'] <- fisher$p.value
  count24[count24$Gene == gene, 'OR'] <- fisher$estimate
}
count24$p.adjust <- p.adjust(count24$pvalue, method = "BH")
write_xlsx(count24, "Output/R_tables/STab6_fisher_arm_24MFU.xlsx")
