# ==============================================================================
# CLL12 and CLL14 outcomes script
#
# Author: Benjamin Locher
#
# Description: CH and clinical correlations CLL12, CLL14: landmark analysis for CLL14
#
# Input: Sequencing data, patient data, clinical data
#
# Output: Figures, Tables, Statistics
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
library(forestplot)
library(stringr)


# Loading Data ----
# Loading Data ----
pat12_CH <- readRDS("Data/pat12.rds") #patients with CH data available
mut12_CH <- readRDS("Data/df.mut.cologne12.rds") #variant list

pat12 <- read_xlsx('data/CLL12_Endexport 2022_CHIP_20240910.xlsx') #clinical data
adv_ev12 <- read_xlsx('data/CLL12_Endexport 2022_CHIP_safety_20240910.xlsx') #safety data

pat14_CH <- readRDS("data/pat14.rds") #patients with CH data available
mut14_CH <- readRDS("data/df.mut.cologne14.rds") #variant list

pat14 <- read_xlsx('Data/CLL14_Update 2022_CHIP_20240730_landmark.xlsx') #clinical data, C7D1 as landmark
adv_ev14 <- read_xlsx('Data/CLL14_dataset Update 2022_safety_20240502.xlsx') #safety data

# Cleaning and Merging Data ----
##CLL12----
colnames(pat12) <- gsub(" ", "_", colnames(pat12))
colnames(adv_ev12) <- gsub(" ", "_", colnames(adv_ev12))
pat12 <- pat12 %>% rename(Treatment.group = `Treatment_arm_according_to_randomization/registration`)
pat12 <- pat12 %>% rename(Crea_clearance = `Crea_clearence_(mL/min)_[acc._to_formula_of_Cockroft-Gault]`)
pat12 <- pat12 %>% rename(GCLLSG_Prog_Ind = `GCLLSG_Prognostic_Index:_risk_group`)
pat12 <- pat12 %>% rename(Patient.ID = `Patient_identification_GCLLSG`)
pat12 <- pat12 %>% rename(beta2_MG = `Serum_ß2_microglobulin_(mg/L)`)
pat12 <- pat12 %>% rename(Serum_TK = `Serum_thymidine_kinase_(U/L)`)
pat12 <- pat12 %>% rename(Type_hierarchical = `Type_according_to_the_hierarchical_model_(Döhner_et_al.)`)
pat12 <- pat12 %>% rename(Age= `Age_at_study_entry_(years)`)
pat12 <- pat12 %>% rename(PFS.status= `Event_[PFS]`)
pat12 <- pat12 %>% rename(PFS.months= `Time_to_event_[PFS]_(months)`)
pat12 <- pat12 %>% rename(OS.status= `Event_[OS]`)
pat12 <- pat12 %>% rename(OS.months= `Time_to_event_[OS]_(months)`)
pat12 <- pat12 %>% rename(study= Study_identifier)
pat12 <- pat12 %>% rename(ITT.population= Allocation_to_ITT_population)
pat12 <- pat12 %>% rename(Safety.population= Allocation_to_safety_population)
pat12 <- pat12 %>% rename(Randomization.date= Date_of_randomization)
pat12 <- pat12 %>% rename(Sex= Gender)
pat12 <- pat12 %>% rename(ECOG.baseline= ECOG_performance_status)
pat12 <- pat12 %>% rename(Binet.baseline= Binet_stage)
pat12 <- pat12 %>% rename(Bsymp.baseline= `B-symptoms`)
pat12 <- pat12 %>% rename(CIRS = Total_CIRS_score)
pat12 <- pat12 %>% rename(Creatinine.baseline = `Serum_creatinine_[mg/dL]`)
pat12 <- pat12 %>% rename(GFR = Crea_clearance)
pat12 <- pat12 %>% rename(TK.baseline = Serum_TK)
pat12 <- pat12 %>% rename(del17p = Deletion_in_17p)
pat12 <- pat12 %>% rename(del11q = Deletion_in_11q)
pat12 <- pat12 %>% rename(del13q = Deletion_in_13q)
pat12 <- pat12 %>% rename(tri12 = Trisomy_12)
pat12 <- pat12 %>% rename(IGHV.status = IGHV_mutational_status)
pat12 <- pat12 %>% rename(TP53mut = TP53_mutational_status)
pat12 <- pat12 %>% mutate(TP53mut = ifelse(TP53mut == "not mutated", "unmutated", TP53mut))
pat12 <- pat12 %>% rename(Study = study)

#deselect unused variables
pat12 <- pat12 %>% select (-`Age_at_study_entry_(years),_categorial_(cut-off_value_60)`,
                           - `Age_at_study_entry_(years),_categorial`, -`ECOG_performance_status,_categorial_(cut-off_value_0)`,
                           -`Total_CIRS_score,_categorial_(cut-off_value_1)`, -`Total_CIRS_score,_categorial_(cut-off_value_6)`,
                           -`Crea_clearence_(mL/min),_categorial_[acc._to_formula_of_Cockroft-Gault];_cut-off_value_70`,
                          - `Crea_clearence_(mL/min),_categorial_[acc._to_formula_of_Cockroft-Gault];_cut-off_value_30`,
                          - `Serum_ß2_microglobulin_(mg/L),_categorial`, -`Serum_thymidine_kinase_(U/L),_categorial_(cut-off_value_10.0)`)

##CLL14----
pat14 <- pat14 %>% rename(Age= BaselineAge)
pat14 <- pat14 %>% rename(beta2_MG= SerumBeta2microglobulinatBaseline)
pat14 <- pat14 %>% select (-Baselineagecategoricalcutoff60years, -Baselineagecategoricalcutoff65years, -Baselineagecategoricalcutoff70years, -Baselineagecategoricalcutoff75years,
                           -CumulativeIllnessRatingScalecategory, -SerumBeta2microglobulinatBaselinecategorical, -Serumthymidinekinaseatbaselinecategorical)
pat14 <- pat14%>%mutate (TP53_status = ifelse(Deletion17p == "yes" | TP53MutationStatus == "mutated", "deleted and/or mutated", "none")) #TP53_status: del17p pr TP53 mutation
pat14 <- pat14 %>% mutate(Treatment.group = ifelse(Treatmentgroup == "VEN", "Ven-Obi", Treatmentgroup))
pat14 <- pat14 %>% mutate(Treatment.group = ifelse(Treatmentgroup == "CLB", "Clb-Obi", Treatment.group))
pat14 <- pat14 %>% rename(del17p= Deletion17p, del11q = Deletion11q, tri12 = Trisomy12, del13q = Deletion13qchar)
pat14$Type_hierarchical <- ifelse(pat14$del17p == "yes", "del(17p)", #add Döhner hierarchy
                                  ifelse (pat14$del11q == "yes", "del(11q)", 
                                          ifelse (pat14$tri12 == "yes", "Trisomy 12",
                                                  ifelse (pat14$del13q == "yes", "del(13q) sole", "no abonormalities"))))
pat14 <- pat14 %>% rename(Binet.baseline= Binetstatusatbaseline, IGHV.status = IGHVmutation)
pat14 <- pat14 %>% rename(TK.baseline = Serumthymidinekinaseatbaseline)
pat14 <- pat14 %>% rename(ECOG.baseline = ECOGatBaseline, CIRS = CumulativeIllnessRatingScale, GFR = Est.CreatinineClearanceSerumatScreening, TP53mut = TP53MutationStatus)
pat14$CLL_IPI <- ifelse(pat14$Age > 65, 1, 0) #add CLL-IPI (according to Binet, not Rai)
pat14$CLL_IPI <- ifelse(pat14$Binet.baseline %in% c("B","C"), pat14$CLL_IPI+1, pat14$CLL_IPI)
pat14$CLL_IPI <- ifelse(pat14$beta2_MG > 3.5, pat14$CLL_IPI+2, pat14$CLL_IPI)
pat14$CLL_IPI <- ifelse(pat14$IGHV.status == "missing", NA, ifelse(pat14$IGHV.status == "unmutated", pat14$CLL_IPI+2, pat14$CLL_IPI))
pat14$CLL_IPI <- ifelse(pat14$TP53_status == "deleted and/or mutated", pat14$CLL_IPI+4, pat14$CLL_IPI)
pat14$`CLL-IPI_risk_group` <- cut(pat14$CLL_IPI,breaks = c(-Inf, 1, 3, 6, 10),labels = c("Low", "Inter", "High", "Very high"), right = TRUE)

pat14$GCLLSG_prog_score <- ifelse(pat14$Type_hierarchical == "del(17p)", 6, 0) #add GCLLSG Risk score
pat14$GCLLSG_prog_score <- ifelse(pat14$TK.baseline > 10, pat14$GCLLSG_prog_score+2, pat14$GCLLSG_prog_score) 
pat14$GCLLSG_prog_score <- ifelse(pat14$beta2_MG > 1.7, pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score) 
pat14$GCLLSG_prog_score <- ifelse(pat14$beta2_MG > 3.5, pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score) 
pat14$GCLLSG_prog_score <- ifelse(pat14$IGHV.status == "missing", NA, ifelse(pat14$IGHV.status == "unmutated", pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score))
pat14$GCLLSG_prog_score <- ifelse(pat14$ECOG.baseline > 0, pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score) 
pat14$GCLLSG_prog_score <- ifelse(pat14$Type_hierarchical == "del(11q)", pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score)
pat14$GCLLSG_prog_score <- ifelse(pat14$Sex== "M", pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score)
pat14$GCLLSG_prog_score <- ifelse(pat14$Age >60, pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score)
pat14$GCLLSG_prog_score <- ifelse(rowSums(is.na(pat14[c("Type_hierarchical", "TK.baseline", "beta2_MG", 
                                                         "IGHV.status", "ECOG.baseline",  
                                                         "Sex", "Age")])) > 0, NA, pat14$GCLLSG_prog_score)
pat14$GCLLSG_Prog_Ind <- cut(pat14$GCLLSG_prog_score,breaks = c(-Inf, 2, 5, 10, 14),labels = c("Low", "Intermediate", "High", "Very high"), right = TRUE)

## Merge pat12 with pat12_CH and pat14 with pat14_CH ----
pat12 <- pat12 %>%
  mutate(PFS.status = ifelse(PFS.status == "PD/death", 1, 0)) %>%
  mutate(OS.status = ifelse(OS.status == "dead", 1, 0))
pat12_CH$Patient.ID <- gsub("^0+", "", pat12_CH$Patient.ID) # Remove leading zeros
pat12$Patient.ID <- as.character(pat12$Patient.ID)
pat12 <- left_join(pat12, pat12_CH, by = "Patient.ID") #merged pat12
pat12 <- pat12 %>% rename(tCH = tch)

pat12 <- pat12%>% 
  filter(Patient.ID %in% pat12_CH$Patient.ID) #filter: CH data available

pat14 <- pat14 %>% rename(Patient.ID = PatientID)
pat14$Patient.ID <- as.character(pat14$Patient.ID)
pat14_CH$Patient.ID <- as.character(pat14_CH$Patient.ID)
pat14 <- left_join(pat14, pat14_CH, by = "Patient.ID")

pat14 <- pat14%>% 
  filter(!is.na(pat14$mCH)) #remove excluded patients

mut14_CH$Patient.ID <- as.character(mut14_CH$Patient.ID)
mut14_CH$`M-CH_Gene`[mut14_CH$chclass == "m-CH"] <-  TRUE
mut14_CH$`T-CH_Gene`[mut14_CH$chclass == "t-CH"] <-  TRUE
mut14_CH$`M-CH_Gene`[mut14_CH$chclass != "m-CH"] <-  FALSE
mut14_CH$`T-CH_Gene`[mut14_CH$chclass != "t-CH"] <-  FALSE

## Merge pat12 and pat14 ----

#clean mismatching variables/classes
pat12$Safety.population <- ifelse(pat12$Safety.population == "yes", 1, 0)
pat12$`CLL-IPI_risk_group` <- as.factor(pat12$`CLL-IPI_risk_group`)
pat12$Sex <- ifelse(pat12$Sex == "male", "M", "F")
pat12$IGHV.status <- ifelse(pat12$IGHV.status == "not evaluable", "Non-evaluable", pat12$IGHV.status)

#merge pat12 and pat14, mut12_CH and mut14_CH
pat <- bind_rows(pat12, pat14)
mut_CH <- bind_rows(mut12_CH, mut14_CH)

## Processing merged data ----
#clean mismatching values
pat <- pat %>% mutate(Type_hierarchical = ifelse(Type_hierarchical == "no abonormalities", "no abnormalities", Type_hierarchical))
pat <-pat %>% mutate(IGHV.status = ifelse(IGHV.status == "Non-evaluable", "missing", IGHV.status))

#define factor variables, levels and add new variables
pat <- pat %>%  
  mutate(across(c(Treatment.group, Sex, GCLLSG_Prog_Ind, ECOG.baseline, 
                  del11q, del13q, del17p, tri12, 
                  Type_hierarchical, IGHV.status, TP53_status,
                  TP53_status), 
                as.factor))

pat$mCH_label <- factor(pat$mCH, levels = c("TRUE", "FALSE"),
                        labels = c("mCH+", "mCH-"))
pat$mCH_label <- factor(pat$mCH_label, levels = c("mCH-", "mCH+"))
pat$mCHIP_label <- factor(pat$mCHIP, levels = c("TRUE", "FALSE"), #CHIP is CH with >2% VAF
                          labels = c("mCHIP+", "mCHIP-"))
pat$mCHIP_label <- factor(pat$mCHIP_label, levels = c("mCHIP-", "mCHIP+"))
pat$CH <- pat$mCH|pat$tCH #CH: merged mCH (myeloid CH) and tCH (therapy-related CH)
pat$CH_label <- factor(pat$CH, levels = c("TRUE", "FALSE"),
                       labels = c("CH+", "CH-"))
pat$CH_label <- factor(pat$CH_label, levels = c("CH-", "CH+"))

pat$maxVAF_CH <- pmax(pat$maxVAF_mCH, pat$maxVAF_tCH, na.rm = TRUE) #max VAF of mCH and tCH
breaks <- c(0.005,0.02,0.05,0.1,1) 
labels <- c("0.005-0.02", "0.02-0.05", "0.05-0.1", "0.1-1")
pat$VAFgroup_CH <- as.character(cut(pat$maxVAF_CH, breaks = breaks, labels = labels)) #VAFgroup for maxVAF_CH
rm(breaks, labels)

pat$Treatment.group <- factor(pat$Treatment.group, levels = c("Placebo", "Ibrutinib", "Clb-Obi", "Ven-Obi"))
pat$GCLLSG_Prog_Ind <- factor(pat$GCLLSG_Prog_Ind, levels = c("Low", "Intermediate","High", "Very high"))
pat$`CLL-IPI_risk_group` <- factor(pat$`CLL-IPI_risk_group`, levels = c("Low", "Inter","High", "Very high"))

#new variable: number of mutations (categorical: 0, 1, ≥2)
pat$nomut_mCH_cat <- factor(ifelse(pat$nomut_mCH == 0, "0", ifelse(pat$nomut_mCH == 1, "1", "≥2")), levels = c("0", "1", "≥2"))
pat$nomut_mCHIP_cat <- factor(ifelse(pat$nomut_mCHIP == 0, "0", ifelse(pat$nomut_mCHIP == 1, "1", "≥2")), levels = c("0", "1", "≥2"))
pat$nomut_CH <- pat$nomut_mCH+pat$nomut_tCH
pat$nomut_CH_cat <- factor(ifelse(pat$nomut_CH == 0, "0", ifelse(pat$nomut_CH == 1, "1", "≥2")), levels = c("0", "1", "≥2"))

#new variable: Döhner Hierarchical Subtype and/or TP53mut and/or complex karyotype
pat$Type_hierarchical_karyo <- as.character(pat$Type_hierarchical)
pat$Type_hierarchical_karyo[pat$Complexkaryotypeatbaseline == "CKT.HCKT"] <- "del(17p)/TP53mut/CK"
pat$Type_hierarchical_karyo[pat$TP53_status == "deleted and/or mutated"] <- "del(17p)/TP53mut/CK"
pat$Type_hierarchical_karyo[pat$Type_hierarchical_karyo == "del(17p)"] <- "del(17p)/TP53mut/CK"
pat$Type_hierarchical_karyo <- factor(pat$Type_hierarchical_karyo, levels = c("no abnormalities", "del(13q) sole", "Trisomy 12", "del(11q)", "del(17p)/TP53mut/CK"))

pat$Type_hierarchical <- factor(pat$Type_hierarchical, levels = c("no abnormalities", "del(13q) sole", "Trisomy 12", "del(11q)", "del(17p)"))

# Kaplan-Meier analyses PFS CLL14 landmark----
#Create common PFS and OS for CLL12 and CLL14 (landmark)

pat$OS.months <- ifelse(is.na(pat$OS.months), pat$os_months_C7D1, pat$OS.months)
pat$OS.status <- ifelse(is.na(pat$OS.status), pat$os_C7D1_status, pat$OS.status)
pat$PFS.months <- ifelse(is.na(pat$PFS.months), pat$pfs_months_C7D1, pat$PFS.months)
pat$PFS.status <- ifelse(is.na(pat$PFS.status), pat$pfs_C7D1_status, pat$PFS.status)

##SUPP FIGURE21: PFS according to CH (all arms) ----
ch_status_PFS <- survfit(Surv(PFS.months, PFS.status) ~ CH_label, data = pat)  #survfit: Kaplan-Meier analysis

ch_status_PFS_plot <- ggsurvplot(ch_status_PFS, font.main=c(16),
                                 font.x=c(16), font.tickslab=c(16),
                                 font.y=c(16),
                                 font.legend=c(16),
                                 legend.title="",
                                 legend=c(0.15,0.25),legend.labs=c('CH-', 'CH+'),
                                 censor.size=5,
                                 size=1,
                                 title="Progression-free survival (all arms)",font.title = c("bold"),
                                 ylab="PFS probablity",
                                 xlab="Months",
                                 pval = F, conf.int = FALSE,
                                 conf.int.style="0",
                                 risk.table = TRUE, 
                                 risk.table.col = "strata", 
                                 risk.table.height = 0.2,
                                 fontsize=4,
                                 linetype = "solid", 
                                 surv.median.line = "none", 
                                 ggtheme = theme_survminer(), 
                                 palette = c("#0072B9","#BE5E55","green","purple","#636363"),
                                 break.x.by = 12, 
                                 xlim=c(0,90))

ch_status_PFS_plot$table <- ch_status_PFS_plot$table + theme(axis.line = element_blank(),
                                                             axis.text.y= element_blank(),
                                                             axis.text.x = element_blank(),
                                                             axis.ticks = element_blank(),
                                                             axis.title.x = element_blank(),
                                                             plot.title = element_text(size=14))

ch_status_PFS_plot$plot <- ch_status_PFS_plot$plot+theme(plot.title = element_text(hjust = 0.5),
                                                         legend.background  = element_blank(),
                                                         axis.text.y = element_text(size = 18),     
                                                         axis.text.x = element_text(size = 18),
                                                         axis.title.x = element_text(size = 18),
                                                         axis.title.y = element_text(size = 22, face = "bold"),
                                                         legend.text = element_text(size = 22) )
ch_status_PFS_plot

png("output/figures/PFS_CH_landmark/S21_PFS_all_arms_landmark.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_PFS_plot)
dev.off()

## PFS according to VAF groups ----
pat <- pat %>%
  mutate(
    VAFgroup_CH = as.factor(ifelse(is.na(VAFgroup_CH), "NA", as.character(VAFgroup_CH)))
  )

###SUPP FIGURE: Progression-free survival - Clb-Obi (VAFgroup_CH) ----
ch_status_pfs_clb <- survfit(Surv(PFS.months, PFS.status) ~ VAFgroup_CH, data = pat%>%filter(Treatment.group == "Clb-Obi"))

ch_status_pfs_plot_clb <- ggsurvplot(ch_status_pfs_clb, font.main=c(16),
                                     font.x=c(16), font.tickslab=c(16),
                                     font.y=c(16),
                                     font.legend=c(16),
                                     legend.title="",
                                     legend.labs=c('VAF 0.5-2%', 'VAF 2-5%', 'VAF 5-10%', 'VAF 10-100%', "no CH"),
                                     censor.size=5,
                                     size=1,
                                     title="PFS, Clb-Obi",font.title = c("bold"),
                                     ylab="PFS probablity",
                                     xlab="Months",
                                     pval = F, conf.int = FALSE,
                                     conf.int.style="0",
                                     risk.table = TRUE, 
                                     risk.table.col = "strata", 
                                     risk.table.height = 0.2,
                                     fontsize=4,
                                     linetype = "solid", 
                                     surv.median.line = "none", 
                                     ggtheme = theme_survminer(), 
                                     palette = c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#808080"),
                                     break.x.by = 12, 
                                     xlim=c(0,90))

ch_status_pfs_plot_clb$table <- ch_status_pfs_plot_clb$table + theme(axis.line = element_blank(),
                                                                     axis.text.y= element_blank(),
                                                                     axis.text.x = element_blank(),
                                                                     axis.ticks = element_blank(),
                                                                     axis.title.x = element_blank(),
                                                                     plot.title = element_text(size=14))

ch_status_pfs_plot_clb$plot <- ch_status_pfs_plot_clb$plot +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.background = element_blank(),
    legend.position = c(0.05, 0.05),
    legend.justification = c("left", "bottom"),
    legend.direction = "vertical",
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 15),
    axis.title.x = element_text(size = 17, face = "bold"),
    axis.title.y = element_text(size = 17, face = "bold"),
    legend.text = element_text(size = 13)
  )

ch_status_pfs_plot_clb

png("output/figures/PFS_CH_landmark/S22A_Chlorambucil_VAF_cat_landmark.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_pfs_plot_clb)
dev.off()

###SUPP FIGURE: Progression-free survival - Ven-Obi (VAFgroup_CH) ----
ch_status_pfs_ven <- survfit(Surv(PFS.months, PFS.status) ~ VAFgroup_CH, data = pat%>%filter(Treatment.group == "Ven-Obi"))

ch_status_pfs_plot_ven <- ggsurvplot(ch_status_pfs_ven, font.main=c(16),
                                     font.x=c(16), font.tickslab=c(16),
                                     font.y=c(16),
                                     font.legend=c(16),
                                     legend.title="",
                                     legend.labs=c('VAF 0.5-2%', 'VAF 2-5%', 'VAF 5-10%', 'VAF 10-100%', "no CH"),
                                     censor.size=5,
                                     size=1,
                                     title="PFS, Ven-Obi",font.title = c("bold"),
                                     ylab="PFS probablity",
                                     xlab="Months",
                                     pval = F, conf.int = FALSE,
                                     conf.int.style="0",
                                     risk.table = TRUE, 
                                     risk.table.col = "strata", 
                                     risk.table.height = 0.2,
                                     fontsize=4,
                                     linetype = "solid", 
                                     surv.median.line = "none", 
                                     ggtheme = theme_survminer(), 
                                     palette = c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#808080"),
                                     break.x.by = 12, 
                                     xlim=c(0,90))

ch_status_pfs_plot_ven$table <- ch_status_pfs_plot_ven$table + theme(axis.line = element_blank(),
                                                                     axis.text.y= element_blank(),
                                                                     axis.text.x = element_blank(),
                                                                     axis.ticks = element_blank(),
                                                                     axis.title.x = element_blank(),
                                                                     plot.title = element_text(size=14))

ch_status_pfs_plot_ven$plot <- ch_status_pfs_plot_ven$plot +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.background = element_blank(),
    legend.position = c(0.05, 0.05),
    legend.justification = c("left", "bottom"),
    legend.direction = "vertical",
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 15),
    axis.title.x = element_text(size = 17, face = "bold"),
    axis.title.y = element_text(size = 17, face = "bold"),
    legend.text = element_text(size = 13)
  )

ch_status_pfs_plot_ven

png("output/figures/PFS_CH_landmark/S22B_Venetoclax_VAF_cat_landmark.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_pfs_plot_ven)
dev.off()

# Kaplan-Meier analyses OS CLL14 landmark----

##SUPP FIGURE: OS according to CH (all arms) ----

ch_status_os <- survfit(Surv(OS.months, OS.status) ~ CH_label, data = pat)

ch_status_os_plot <- ggsurvplot(ch_status_os, font.main=c(16),
                                font.x=c(16), font.tickslab=c(16),
                                font.y=c(16),
                                font.legend=c(16),
                                legend.title="",
                                legend=c(0.15,0.25),legend.labs=c('CH-', 'CH+'),
                                censor.size=5,
                                size=1,
                                title="Overall survival (all arms)",font.title = c("bold"),
                                ylab="OS probablity",
                                xlab="Months",
                                pval = F, conf.int = FALSE,
                                conf.int.style="0",
                                risk.table = TRUE, 
                                risk.table.col = "strata", 
                                risk.table.height = 0.2,
                                fontsize=5,
                                linetype = "solid", 
                                surv.median.line = "none", 
                                ggtheme = theme_survminer(), 
                                palette = c("#0072B9","#BE5E55","green","purple","#636363"),
                                break.x.by = 12, 
                                xlim=c(0,90))

ch_status_os_plot$table <- ch_status_os_plot$table + theme(axis.line = element_blank(),
                                                           axis.text.y= element_blank(),
                                                           axis.text.x = element_blank(),
                                                           axis.ticks = element_blank(),
                                                           axis.title.x = element_blank(),
                                                           plot.title = element_text(size=14))

ch_status_os_plot$plot <- ch_status_os_plot$plot+theme(plot.title = element_text(hjust = 0.5),
                                                       legend.background  = element_blank(),
                                                       axis.text.y = element_text(size = 18),     
                                                       axis.text.x = element_text(size = 18),
                                                       axis.title.x = element_text(size = 18),
                                                       axis.title.y = element_text(size = 22, face = "bold"),
                                                       legend.text = element_text(size = 22) )
ch_status_os_plot

png("output/figures/OS_CH_landmark/S24_all_arms_landmark.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_os_plot)
dev.off()

## OS according to VAF groups ----
###SUPP FIGURE: Overall survival - Clb-Obi (VAFgroup_CH) ----
ch_status_OS_clb <- survfit(Surv(OS.months, OS.status) ~ VAFgroup_CH, data = pat%>%filter(Treatment.group == "Clb-Obi"))

ch_status_OS_plot_clb <- ggsurvplot(ch_status_OS_clb, font.main=c(16),
                                     font.x=c(16), font.tickslab=c(16),
                                     font.y=c(16),
                                     font.legend=c(16),
                                     legend.title="",
                                     legend.labs=c('VAF 0.5-2%', 'VAF 2-5%', 'VAF 5-10%', 'VAF 10-100%', "no CH"),
                                     censor.size=5,
                                     size=1,
                                     title="OS, Clb-Obi",font.title = c("bold"),
                                     ylab="OS probablity",
                                     xlab="Months",
                                     pval = F, conf.int = FALSE,
                                     conf.int.style="0",
                                     risk.table = TRUE, 
                                     risk.table.col = "strata", 
                                     risk.table.height = 0.2,
                                     fontsize=4,
                                     linetype = "solid", 
                                     surv.median.line = "none", 
                                     ggtheme = theme_survminer(), 
                                     palette = c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#808080"),
                                     break.x.by = 12, 
                                     xlim=c(0,90))

ch_status_OS_plot_clb$table <- ch_status_OS_plot_clb$table + theme(axis.line = element_blank(),
                                                                     axis.text.y= element_blank(),
                                                                     axis.text.x = element_blank(),
                                                                     axis.ticks = element_blank(),
                                                                     axis.title.x = element_blank(),
                                                                     plot.title = element_text(size=14))

ch_status_OS_plot_clb$plot <- ch_status_OS_plot_clb$plot +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.background = element_blank(),
    legend.position = c(0.05, 0.05),
    legend.justification = c("left", "bottom"),
    legend.direction = "vertical",
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 15),
    axis.title.x = element_text(size = 17, face = "bold"),
    axis.title.y = element_text(size = 17, face = "bold"),
    legend.text = element_text(size = 13)
  )

ch_status_OS_plot_clb

png("output/figures/OS_CH_landmark/S25A_Chlorambucil_VAF_cat_landmark.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_OS_plot_clb)
dev.off()

###SUPP FIGURE: Overall survival - Ven-Obi (VAFgroup_CH) ----
ch_status_OS_ven <- survfit(Surv(OS.months, OS.status) ~ VAFgroup_CH, data = pat%>%filter(Treatment.group == "Ven-Obi"))

ch_status_OS_plot_ven <- ggsurvplot(ch_status_OS_ven, font.main=c(16),
                                     font.x=c(16), font.tickslab=c(16),
                                     font.y=c(16),
                                     font.legend=c(16),
                                     legend.title="",
                                     legend.labs=c('VAF 0.5-2%', 'VAF 2-5%', 'VAF 5-10%', 'VAF 10-100%', "no CH"),
                                     censor.size=5,
                                     size=1,
                                     title="OS, Ven-Obi",font.title = c("bold"),
                                     ylab="OS probablity",
                                     xlab="Months",
                                     pval = F, conf.int = FALSE,
                                     conf.int.style="0",
                                     risk.table = TRUE, 
                                     risk.table.col = "strata", 
                                     risk.table.height = 0.2,
                                     fontsize=4,
                                     linetype = "solid", 
                                     surv.median.line = "none", 
                                     ggtheme = theme_survminer(), 
                                     palette = c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#808080"),
                                     break.x.by = 12, 
                                     xlim=c(0,90))

ch_status_OS_plot_ven$table <- ch_status_OS_plot_ven$table + theme(axis.line = element_blank(),
                                                                     axis.text.y= element_blank(),
                                                                     axis.text.x = element_blank(),
                                                                     axis.ticks = element_blank(),
                                                                     axis.title.x = element_blank(),
                                                                     plot.title = element_text(size=14))

ch_status_OS_plot_ven$plot <- ch_status_OS_plot_ven$plot +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.background = element_blank(),
    legend.position = c(0.05, 0.05),
    legend.justification = c("left", "bottom"),
    legend.direction = "vertical",
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 15),
    axis.title.x = element_text(size = 17, face = "bold"),
    axis.title.y = element_text(size = 17, face = "bold"),
    legend.text = element_text(size = 13)
  )

ch_status_OS_plot_ven

png("output/figures/OS_CH_landmark/S25B_Venetoclax_VAF_cat_landmark.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_OS_plot_ven)
dev.off()

###SUPP FIGURE: Overall survival - PPM1D mutated pat in Clb-Obi landmark ----
pat_filtered <- pat %>% filter(Treatment.group == "Clb-Obi") #consider Clb-Obi arm
pat_filtered$PPM1D_CH <- factor(pat_filtered$PPM1D_CH, levels = c(FALSE, TRUE))

ch_status <- survfit(Surv(OS.months, OS.status) ~ PPM1D_CH, data = pat_filtered)

ch_status_plot <- ggsurvplot(ch_status, font.main=c(16),
                             font.x=c(16), font.tickslab=c(16),
                             font.y=c(16),
                             font.legend=c(16),
                             legend.title="",
                             legend.labs = c("Other", "PPM1D-mutated CH"),
                             censor.size=5,
                             size=1,
                             title= "OS, Clb-Obi",font.title = c("bold"),
                             ylab=paste0("OS Probablity"),
                             xlab="Months",
                             pval = F, conf.int = FALSE,
                             conf.int.style="0",
                             risk.table = TRUE,
                             risk.table.col = "strata",
                             risk.table.height = 0.2,
                             fontsize=5,
                             linetype = "solid",
                             surv.median.line = "none",
                             ggtheme = theme_survminer(),
                             palette = c("#00315A", "#ff800e"),
                             break.x.by = 12,
                             xlim=c(0,90))

ch_status_plot$table <- ch_status_plot$table + theme(axis.line = element_blank(),
                                                     axis.text.y= element_blank(),
                                                     axis.text.x = element_blank(),
                                                     axis.ticks = element_blank(),
                                                     axis.title.x = element_blank(),
                                                     plot.title = element_text(size=14))

ch_status_plot$plot <- ch_status_plot$plot +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.background = element_blank(),
    legend.position = c(0.05, 0.05),
    legend.justification = c("left", "bottom"),
    legend.direction = "vertical",
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 15),
    axis.title.x = element_text(size = 17, face = "bold"),
    axis.title.y = element_text(size = 17, face = "bold"),
    legend.text = element_text(size = 13)
  )
ch_status_plot

png("output/figures/OS_CH_landmark/S27_PPM1D_Clb-Obi_atrisk_landmark.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_plot)
dev.off()

#PFS and OS Cox univariate and multivariate analysis ----

#set reference levels for Cox analysis
pat <- pat%>%mutate(CH_label=relevel(CH_label, ref="CH-"))%>%
  mutate(VAFgroup_CH=relevel(VAFgroup_CH, ref="NA"))%>%
  mutate(TP53_status=relevel(del17p, ref="no"))%>%
  mutate(IGHV.status=relevel(IGHV.status, ref = "mutated"))

#dependent variables for PFS and OS
dependent_pfs <- "Surv(PFS.months, PFS.status)"
dependent_os <- "Surv(OS.months, OS.status)"

#function for Forest Plot
plot_forest <- function(tabletext_name, df_forest_name, xticks = c(0.25, 1, 4, 8)) {
  forestplot(
    tabletext_list[[tabletext_name]],
    df_forest_list[[df_forest_name]],
    align = c("l"),
    xlab = "Hazard Ratio (95% CI)",
    hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
    xticks = xticks, 
    zero = c(1),
    colgap = unit(5, "mm"),
    ci.vertices = TRUE,
    boxsize = 0.25,
    new_page = FALSE,
    txt_gp = fpTxtGp(
      label = gpar(fontfamily = "sans", cex = 1.25),
      ticks = gpar(cex = 1.1),
      xlab = gpar(cex = 1.2),
      title = gpar(cex = 1.2)
    ),
    graph.pos = 3,
    col = fpColors(box = "black", lines = "black", zero = "gray70")
  )
}

## PFS and OS according to VAF groups ----
exploratory_VAFs <- c("Age", "VAFgroup_CH", "IGHV.status", "del17p") # to adjust for age, IGHV and del17p

###Loop for Forest plots ----
# initialize lists
tabletext_list <- list()
df_forest_list <- list()

for (surv in c("PFS", "OS")) { #for PFS and OS
  for (arm in c("Placebo", "Ibrutinib", "Clb-Obi", "Ven-Obi")) { #for all treatment arms
    print(paste0(surv, " ", arm))
    
    pat_filtered <- pat %>% filter(Treatment.group == arm) #pat in current arm
    
    dependent_var <- if (surv == "PFS") { #set dependent_var according to surv
      "Surv(PFS.months, PFS.status)"
    } else {
      "Surv(OS.months, OS.status)"
    }
    
    finalfit_table <- pat_filtered %>%
      finalfit(dependent = dependent_var, explanatory = exploratory_VAFs)
    
    plot_data <- pat_filtered %>% #for plot, modify names
      finalfit(dependent = dependent_var, explanatory = exploratory_VAFs, metrics = FALSE) %>%
      mutate(
        HR_multi = as.numeric(str_extract(`HR (multivariable)`, "^[0-9.]+")),
        Conf.low_multi = as.numeric(str_extract(`HR (multivariable)`, "(?<=\\()[0-9.]+")),
        Conf.high_multi = as.numeric(str_extract(`HR (multivariable)`, "(?<=-)[0-9.]+")),
        p_value_multi = ifelse(
          str_detect(`HR (multivariable)`, "p<"),
          str_extract(`HR (multivariable)`, "<0\\.\\d+"),
          paste0(sprintf("%.3f", as.numeric(str_extract(`HR (multivariable)`, "(?<=p=)[0-9.]+"))))
        ))%>%
      rename(Variable = !!sym(paste0("Dependent: Surv(", surv, ".months, ", surv, ".status)"))) %>%
      rename_with(~ "Value", .cols = 2) %>%
      mutate(Variable = ifelse(is.na(Variable) | Variable == "", NA, Variable)) %>%
      fill(Variable, .direction = "down") %>%
      filter(Value %in% c("Mean (SD)", "0.005-0.02", "0.02-0.05","0.05-0.1", "0.1-1","unmutated","yes"))
    
    plot_data <- plot_data %>% #further modify labels
      mutate(
        Value = case_when(
          Value == "Mean (SD)" ~ "Age",
          Value == "unmutated" ~ "IGHV unmutated",
          Value == "yes" ~ "del17p",
          Value == "0.005-0.02" ~ "VAF 0.5-2%",
          Value == "0.02-0.05" ~ "VAF 2-5%",
          Value == "0.05-0.1" ~ "VAF 5-10%",
          Value == "0.1-1" ~ "VAF 10-100%",
          TRUE ~ Variable
        )
      ) %>%
      mutate(Value = factor(Value, levels = c("Age", "IGHV unmutated","del17p", "VAF 0.5-2%", "VAF 2-5%", "VAF 5-10%", "VAF 10-100%"))) %>%
      arrange(Value)
    
    tabletext_me <- cbind( #text table for forest plot
      c("Variable", as.character(plot_data$Value)),
      c("HR", sprintf("%.2f", plot_data$HR_multi)),
      c("95% CI", sprintf("[%.2f - %.2f]", plot_data$Conf.low_multi, plot_data$Conf.high_multi)),
      c("p-value", plot_data$p_value_multi)
    )
    
    df_forest <- data.frame( #numeric table for forest plot
      mean = c(NA, plot_data$HR_multi),
      lower = c(NA, plot_data$Conf.low_multi),
      upper = c(NA, plot_data$Conf.high_multi)
    )
    
    name <- paste0("tabletext_", surv, "_", arm)
    forest_name <- paste0("df_forest_", surv, "_", arm)
    
    tabletext_list[[name]] <- tabletext_me
    df_forest_list[[forest_name]] <- df_forest
  }
}

#Create Forest Plots
### SUPP FIGURE PFS Clb-Obi ----
png(filename = "Output/Figures/PFS_CH_landmark/S23A_Chlorambucil_VAFgroup_ForestPlot_landmark.png", width = 600, height = 400)
plot_forest("tabletext_PFS_Clb-Obi", "df_forest_PFS_Clb-Obi", xticks = c(0.25, 1, 3, 5))
dev.off()

### SUPP FIGURE PFS Ven-Obi ----
png(filename = "Output/Figures/PFS_CH_landmark/S23B_Venetoclax_VAFgroup_ForestPlot_landmark.png", width = 600, height = 400)
plot_forest("tabletext_PFS_Ven-Obi", "df_forest_PFS_Ven-Obi", xticks = c(0.25, 1, 4, 8))
dev.off()

### SUPP FIGURE OS Clb-Obi ----
png(filename = "Output/Figures/OS_CH_landmark/S26A_Chlorambucil_VAFgroup_ForestPlot_landmark.png", width = 600, height = 400)
plot_forest("tabletext_OS_Clb-Obi", "df_forest_OS_Clb-Obi", xticks = c(0.25, 1, 3, 5))
dev.off()

### SUPP FIGURE OS Ven-Obi ----
png(filename = "Output/Figures/OS_CH_landmark/S26B_Venetoclax_VAFgroup_ForestPlot_landmark.png", width = 600, height = 400)
plot_forest("tabletext_OS_Ven-Obi", "df_forest_OS_Ven-Obi", xticks = c(0.25, 1, 4, 8))
dev.off()

