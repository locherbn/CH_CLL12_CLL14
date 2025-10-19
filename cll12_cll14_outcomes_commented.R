# ==============================================================================
# CLL12 and CLL14 outcomes script
#
# Author: Benjamin Locher
#
# Description: CH and clinical correlations CLL12, CLL14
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

#setwd()

# Loading Data ----
pat12_CH <- readRDS("Data/pat12.rds") #patients with CH data available
pat12_CH <- pat12_CH%>%filter(Patient.ID != "115615") #exclude pat with contaminated sample
mut12_CH <- readRDS("Data/df.mut.cologne12.rds") #variant list
mut12_CH <- mut12_CH%>%filter(Patient.ID != "115615") #exclude pat with contaminated sample
mut12_CH <- mut12_CH%>%filter(!(Patient.ID == "100585" & Gene %in% c("SF3B1", "BRCC3"))) #exclude CLL variants in pat with contamination (but keep m-CH Mutation)



pat12 <- read_xlsx('data/CLL12_Endexport 2022_CHIP_20240910.xlsx') #clinical data
adv_ev12 <- read_xlsx('data/CLL12_Endexport 2022_CHIP_safety_20240910.xlsx') #safety data

pat14_CH <- readRDS("data/pat14.rds") #patients with CH data available
mut14_CH <- readRDS("data/df.mut.cologne14.rds") #variant list

pat14 <- read_xlsx('Data/CLL14_meta_survival_20230511_labels.xlsx') #clinical data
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
pat14 <- pat14 %>% rename(Age= Baseline.age)
pat14 <- pat14 %>% rename(beta2_MG= `ß2M.baseline`)
pat14 <- pat14 %>% select (-Baseline.age.60.categ, -Baseline.age.65.categ, -Baseline.age.70.categ, -Baseline.age.75.categ,
                           -CIRS.categ, -GFR.categ, -ß2M.baseline.categ, -TK.baseline.categ)
pat14 <- pat14%>%mutate (TP53_status = ifelse(del17p == "yes" | TP53mut == "mutated", "deleted and/or mutated", "none")) #TP53_status: del17p pr TP53 mutation
pat14 <- pat14 %>% mutate(Treatment.group = ifelse(Treatment.group == "VEN", "Ven-Obi", Treatment.group))
pat14 <- pat14 %>% mutate(Treatment.group = ifelse(Treatment.group == "CLB", "Clb-Obi", Treatment.group))
pat14$Type_hierarchical <- ifelse(pat14$del17p == "yes", "del(17p)", #add Döhner hierarchy
                                  ifelse (pat14$del11q == "yes", "del(11q)", 
                                          ifelse (pat14$tri12 == "yes", "Trisomy 12",
                                                  ifelse (pat14$del13q == "yes", "del(13q) sole", "no abonormalities"))))

pat14$CLL_IPI <- ifelse(pat14$Age > 65, 1, 0) #add CLL-IPI (according to Binet, not Rai)
pat14$CLL_IPI <- ifelse(pat14$Binet.baseline %in% c("B","C"), pat14$CLL_IPI+1, pat14$CLL_IPI)
pat14$CLL_IPI <- ifelse(is.na(pat14$beta2_MG), NA, ifelse(pat14$beta2_MG > 3.5, pat14$CLL_IPI+2, pat14$CLL_IPI))
pat14$CLL_IPI <- ifelse(pat14$IGHV.status %in% c("missing","Non-evaluable"), NA, ifelse(pat14$IGHV.status == "unmutated", pat14$CLL_IPI+2, pat14$CLL_IPI))
pat14$CLL_IPI <- ifelse(is.na(pat14$TP53_status), NA, ifelse(pat14$TP53_status == "deleted and/or mutated", pat14$CLL_IPI+4, pat14$CLL_IPI))
pat14$`CLL-IPI_risk_group` <- cut(pat14$CLL_IPI,breaks = c(-Inf, 1, 3, 6, 10),labels = c("Low", "Inter", "High", "Very high"), right = TRUE)

pat14$GCLLSG_prog_score <- ifelse(pat14$Type_hierarchical == "del(17p)", 6, 0) #add GCLLSG Risk score
pat14$GCLLSG_prog_score <- ifelse(pat14$TK.baseline > 10, pat14$GCLLSG_prog_score+2, pat14$GCLLSG_prog_score) 
pat14$GCLLSG_prog_score <- ifelse(pat14$beta2_MG > 1.7, pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score) 
pat14$GCLLSG_prog_score <- ifelse(pat14$beta2_MG > 3.5, pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score) 
pat14$GCLLSG_prog_score <- ifelse(pat14$IGHV.status %in% c("missing","Non-evaluable"), NA, ifelse(pat14$IGHV.status == "unmutated", pat14$GCLLSG_prog_score+1, pat14$GCLLSG_prog_score))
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

#unmatched <- anti_join(pat12_CH, pat12, by = "Patient.ID") #check whether all patients in pat12_CH were found in pat12
#unmatched <- anti_join(pat12, pat12_CH, by = "Patient.ID") #no CH data for 238 patients
#rm(unmatched)

pat12 <- pat12%>% 
  filter(Patient.ID %in% pat12_CH$Patient.ID) #filter: CH data available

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

# unmatched <- anti_join(pat14_CH, pat14, by = "Patient.ID") #check whether all patients in pat14_CH were found in pat14
# unmatched <- anti_join(pat14, pat14_CH, by = "Patient.ID") #no CH data for 80 patients
# rm(unmatched)

## Check pat12 and pat14 for class and value match and merge them ----

#Check whether columns have same class and values
# common_columns <- intersect(names(pat12), names(pat14))

# class_check <- sapply(common_columns, function(col) {
#   class_df1 <- class(pat12[[col]])
#   class_df2 <- class(pat14[[col]])
#   identical(class_df1, class_df2)
# })
# compare_unique_values <- function(column) {
#   unique_df1 <- unique(pat12[[column]])
#   unique_df2 <- unique(pat14[[column]])
#   cat("Column:", column, "\n")
#   cat("pat12 unique values:\n", unique_df1, "\n")
#   cat("pat14 unique values:\n", unique_df2, "\n\n")
# }
# value_check <- sapply(common_columns, compare_unique_values)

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
pat$Type_hierarchical_karyo[pat$CKT.baseline == "CKT.HCKT"] <- "del(17p)/TP53mut/CK"
pat$Type_hierarchical_karyo[pat$TP53_status == "deleted and/or mutated"] <- "del(17p)/TP53mut/CK"
pat$Type_hierarchical_karyo[pat$Type_hierarchical_karyo == "del(17p)"] <- "del(17p)/TP53mut/CK"
pat$Type_hierarchical_karyo <- factor(pat$Type_hierarchical_karyo, levels = c("no abnormalities", "del(13q) sole", "Trisomy 12", "del(11q)", "del(17p)/TP53mut/CK"))

pat$Type_hierarchical <- factor(pat$Type_hierarchical, levels = c("no abnormalities", "del(13q) sole", "Trisomy 12", "del(11q)", "del(17p)"))

#Baseline characteristics ----
table(pat$Treatment.group, pat$CH)

##TABLE: Baseline characteristics according to CH (CLL12 and CLL14 separated AND pooled)----
#CreateTableOne function used
#CLL12
vars_to_compare <- c("Treatment.group", "Age", "Sex", "ECOG.baseline", "CIRS", 
                     "GFR", "beta2_MG", "TK.baseline", "GCLLSG_Prog_Ind","CLL-IPI_risk_group", "Type_hierarchical_karyo",
                     "del17p", "del11q", "tri12", "del13q", "TP53mut", "IGHV.status")
cat_vars <- c("Treatment.group", "Sex", "ECOG.baseline", "CLL-IPI_risk_group", "GCLLSG_Prog_Ind","Type_hierarchical_karyo", "del17p", 
              "del11q", "tri12", "del13q", "TP53mut", "IGHV.status")

table1_cll12 <- CreateTableOne(
  vars = vars_to_compare, 
  strata = "CH_label",
  data = subset(pat, Study == "CLL12"), 
  factorVars = cat_vars)

table1_cll12_df <- as.data.frame(print(table1_cll12, showAllLevels = TRUE,nonnormal = 
                                         c("Age","CIRS","GFR", "beta2_MG","TK.baseline"))) #non-normal variables => Rank test instead of t-test
table1_cll12_df <- cbind(Variable = rownames(table1_cll12_df), table1_cll12_df)
rownames(table1_cll12_df) <- NULL
table1_cll12_df$Variable <- sub("^X", "", table1_cll12_df$Variable)
table1_cll12_df$Variable <- sub("\\..*", "", table1_cll12_df$Variable)
table1_cll12_df$Variable[16] <- "CLL_IPI"
write_xlsx(table1_cll12_df, path = "Output/R_tables/Tab1.1_CH_CLL12_IQR.xlsx")

#CLL14
table1_cll14 <- CreateTableOne(
  vars = vars_to_compare, 
  strata = "CH_label",
  data = subset(pat, Study == "CLL14"), 
  factorVars = cat_vars
)
table1_cll14_df <- as.data.frame(print(table1_cll14, showAllLevels = TRUE,nonnormal = 
                                         c("Age","CIRS","GFR", "beta2_MG","TK.baseline")))#non-normal variables
table1_cll14_df <- cbind(Variable = rownames(table1_cll14_df), table1_cll14_df)
rownames(table1_cll14_df) <- NULL
table1_cll14_df$Variable <- sub("^X", "", table1_cll14_df$Variable)
table1_cll14_df$Variable <- sub("\\..*", "", table1_cll14_df$Variable)
table1_cll14_df$Variable[18] <- "CLL_IPI"
write_xlsx(table1_cll14_df, path = "Output/R_tables/Tab1.2_CH_CLL14_IQR.xlsx")

#pooled
table1_pooled <- CreateTableOne(
  vars = vars_to_compare, 
  strata = "CH_label",
  data = pat, 
  factorVars = cat_vars
)
table1_pooled_df <- as.data.frame(print(table1_pooled, showAllLevels = TRUE,nonnormal = 
                                          c("Age","CIRS","GFR", "beta2_MG","TK.baseline")))#non-normal variables
table1_pooled_df <- cbind(Variable = rownames(table1_pooled_df), table1_pooled_df)
rownames(table1_pooled_df) <- NULL
table1_pooled_df$Variable <- sub("^X", "", table1_pooled_df$Variable)
table1_pooled_df$Variable <- sub("\\..*", "", table1_pooled_df$Variable)
table1_pooled_df$Variable[20] <- "CLL_IPI"
write_xlsx(table1_pooled_df, path = "Output/R_tables/Tab1.3_CH_pooled_IQR.xlsx")

##SUPP TABLE: Baseline characteristics according to BAX CH status (CLL14) ----
baxpat <- pat14%>%filter(BAX_CH)%>%.$Patient.ID #Patients with BAX mutations at C7D1
pat$baxpat <- pat$Patient.ID %in% baxpat

table1_bax <- CreateTableOne(
  vars = vars_to_compare,
  strata = "baxpat",
  data = subset(pat, Study == "CLL14"),
  factorVars = cat_vars
)
table1_bax_df <- as.data.frame(print(table1_bax, showAllLevels = TRUE,nonnormal = 
                                         c("Age","CIRS","GFR", "beta2_MG","TK.baseline")))#non-normal variables
table1_bax_df <- cbind(Variable = rownames(table1_bax_df), table1_bax_df)
rownames(table1_bax_df) <- NULL
table1_bax_df$Variable <- sub("^X", "", table1_bax_df$Variable)
table1_bax_df$Variable <- sub("\\..*", "", table1_bax_df$Variable)
table1_bax_df$Variable[16] <- "CLL_IPI"
write_xlsx(table1_bax_df, path = "Output/R_tables/STab7_baxpat_IQR.xlsx")

rm(baxpat, table1_bax_df,table1_cll12_df,table1_cll14_df,table1_pooled_df, table1_bax,
   table1_cll12, table1_cll14, table1_pooled)

##SUPP TABLE: Baseline characteristics according to U2AF1 CH status at 24MFU (CLL14) ----
u2af1pat <- c("1042", "1182", "1208", "1221", "1369", "1413", "1438") #Patients with U2AF1 mutations at 24MFU
pat$u2af1pat <- pat$Patient.ID %in% u2af1pat

table1_u2af1 <- CreateTableOne(
  vars = vars_to_compare,
  strata = "u2af1pat",
  data = subset(pat, Study == "CLL14"),
  factorVars = cat_vars
)
table1_u2af1_df <- as.data.frame(print(table1_u2af1, showAllLevels = TRUE,nonnormal = 
                                       c("Age","CIRS","GFR", "beta2_MG","TK.baseline")))#non-normal variables
table1_u2af1_df <- cbind(Variable = rownames(table1_u2af1_df), table1_u2af1_df)
rownames(table1_u2af1_df) <- NULL
table1_u2af1_df$Variable <- sub("^X", "", table1_u2af1_df$Variable)
table1_u2af1_df$Variable <- sub("\\..*", "", table1_u2af1_df$Variable)
table1_u2af1_df$Variable[16] <- "CLL_IPI"
write_xlsx(table1_u2af1_df, path = "Output/R_tables/u2af1pat_IQR.xlsx")

rm(u2af1pat, table1_u2af1_df, table1_u2af1)

##Baseline characteristics according to PPM1D CH status (CLL14 separated AND pooled) ----
ppm1dpat <- pat%>%filter(PPM1D_CH)%>%.$Patient.ID #Patients with PPM1D mutations
pat$ppm1dpat <- pat$Patient.ID %in% ppm1dpat

table1_ppm1d <- CreateTableOne(
  vars = vars_to_compare,
  strata = "ppm1dpat",
  data = subset(pat, Study == "CLL14"),
  factorVars = cat_vars
)
table1_ppm1d_df <- as.data.frame(print(table1_ppm1d, showAllLevels = TRUE,nonnormal = 
                                       c("Age","CIRS","GFR", "beta2_MG","TK.baseline")))#non-normal variables
table1_ppm1d_df <- cbind(Variable = rownames(table1_ppm1d_df), table1_ppm1d_df)
rownames(table1_ppm1d_df) <- NULL
table1_ppm1d_df$Variable <- sub("^X", "", table1_ppm1d_df$Variable)
table1_ppm1d_df$Variable <- sub("\\..*", "", table1_ppm1d_df$Variable)
table1_ppm1d_df$Variable[18] <- "CLL_IPI"
write_xlsx(table1_ppm1d_df, path = "Output/R_tables/ppm1dpat_IQR_cll14.xlsx")

table1_ppm1d <- CreateTableOne(
  vars = vars_to_compare,
  strata = "ppm1dpat",
  data = pat,
  factorVars = cat_vars
)
table1_ppm1d_df <- as.data.frame(print(table1_ppm1d, showAllLevels = TRUE,nonnormal = 
                                         c("Age","CIRS","GFR", "beta2_MG","TK.baseline")))#non-normal variables
table1_ppm1d_df <- cbind(Variable = rownames(table1_ppm1d_df), table1_ppm1d_df)
rownames(table1_ppm1d_df) <- NULL
table1_ppm1d_df$Variable <- sub("^X", "", table1_ppm1d_df$Variable)
table1_ppm1d_df$Variable <- sub("\\..*", "", table1_ppm1d_df$Variable)
table1_ppm1d_df$Variable[20] <- "CLL_IPI"
write_xlsx(table1_ppm1d_df, path = "Output/R_tables/ppm1dpat_IQR_pooled.xlsx")

rm(ppm1dpat, table1_ppm1d_df)

#Kaplan-Meier analyses PFS ----
##SUPP FIGURE: PFS according to CH (all arms) ----
ch_status_PFS <- survfit(Surv(PFS.months, PFS.status) ~ CH_label, data = pat) #survfit: Kaplan-Meier analysis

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

png("output/figures/PFS_CH/S7_PFS_all_arms.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_PFS_plot)
dev.off()

## PFS according to VAF groups ----
pat <- pat %>%
  mutate(
    VAFgroup_CH = as.factor(ifelse(is.na(VAFgroup_CH), "NA", as.character(VAFgroup_CH)))) #put NA as factor

###SUPP FIGURE: Progression-free survival - Placebo (VAFgroup_CH) ----
ch_status_pfs_plac <- survfit(Surv(PFS.months, PFS.status) ~ VAFgroup_CH, data = pat%>%filter(Treatment.group == "Placebo"))

ch_status_pfs_plot_plac <- ggsurvplot(ch_status_pfs_plac, font.main=c(16),
                                      font.x=c(16), font.tickslab=c(16),
                                      font.y=c(16),
                                      font.legend=c(16),
                                      legend.title="",
                                      legend.labs=c('VAF 0.5-2%', 'VAF 2-5%', 'VAF 5-10%', 'VAF 10-100%', "no CH"),
                                      censor.size=5,
                                      size=1,
                                      title="PFS, Placebo",font.title = c("bold"),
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

ch_status_pfs_plot_plac$table <- ch_status_pfs_plot_plac$table + theme(axis.line = element_blank(),
                                                                       axis.text.y= element_blank(),
                                                                       axis.text.x = element_blank(),
                                                                       axis.ticks = element_blank(),
                                                                       axis.title.x = element_blank(),
                                                                       plot.title = element_text(size=14))

ch_status_pfs_plot_plac$plot <- ch_status_pfs_plot_plac$plot +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.background = element_blank(),
    legend.position = c(0.95, 0.95),
    legend.justification = c("right", "top"),
    legend.direction = "vertical",
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 15),
    axis.title.x = element_text(size = 17, face = "bold"),
    axis.title.y = element_text(size = 17, face = "bold"),
    legend.text = element_text(size = 13)
  )

ch_status_pfs_plot_plac 

png("output/figures/PFS_CH/S10_Placebo_VAF_cat.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_pfs_plot_plac)
dev.off()

###SUPP FIGURE: Progression-free survival - Ibrutinib (VAFgroup_CH) ----
ch_status_pfs_ibr <- survfit(Surv(PFS.months, PFS.status) ~ VAFgroup_CH, data = pat%>%filter(Treatment.group == "Ibrutinib"))

ch_status_pfs_plot_ibr <- ggsurvplot(ch_status_pfs_ibr, font.main=c(16),
                                      font.x=c(16), font.tickslab=c(16),
                                      font.y=c(16),
                                      font.legend=c(16),
                                      legend.title="",
                                      legend.labs=c('VAF 0.5-2%', 'VAF 2-5%', 'VAF 5-10%', 'VAF 10-100%', "no CH"),
                                      censor.size=5,
                                      size=1,
                                      title="PFS, Ibrutinib",font.title = c("bold"),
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

ch_status_pfs_plot_ibr$table <- ch_status_pfs_plot_ibr$table + theme(axis.line = element_blank(),
                                                                       axis.text.y= element_blank(),
                                                                       axis.text.x = element_blank(),
                                                                       axis.ticks = element_blank(),
                                                                       axis.title.x = element_blank(),
                                                                       plot.title = element_text(size=14))

ch_status_pfs_plot_ibr$plot <- ch_status_pfs_plot_ibr$plot +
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

ch_status_pfs_plot_ibr

png("output/figures/PFS_CH/S11_Ibrutinib_VAF_cat.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_pfs_plot_ibr)
dev.off()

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

png("output/figures/PFS_CH/S18_Chlorambucil_VAF_cat.png", width = 7*250, height = 7*250, res = 250)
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

png("output/figures/PFS_CH/S19_Venetoclax_VAF_cat.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_pfs_plot_ven)
dev.off()

#Kaplan-Meier analyses OS ----
##FIGURE : OS according to CH (all arms) ----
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

png("output/figures/OS_CH/5A_all_arms.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_os_plot)
dev.off()

# library(survival)
# 
# cox_fit <- coxph(Surv(OS.months, OS.status) ~ CH_label, data = pat)
# summary(cox_fit)


## OS according to VAF groups ----
###SUPP FIGURE: Overall survival - Placebo (VAFgroup_CH) ----
ch_status_OS_plac <- survfit(Surv(OS.months, OS.status) ~ VAFgroup_CH, data = pat%>%filter(Treatment.group == "Placebo"))

ch_status_OS_plot_plac <- ggsurvplot(ch_status_OS_plac, font.main=c(16),
                                      font.x=c(16), font.tickslab=c(16),
                                      font.y=c(16),
                                      font.legend=c(16),
                                      legend.title="",
                                      legend.labs=c('VAF 0.5-2%', 'VAF 2-5%', 'VAF 5-10%', 'VAF 10-100%', "no CH"),
                                      censor.size=5,
                                      size=1,
                                      title="OS, Placebo",font.title = c("bold"),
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

ch_status_OS_plot_plac$table <- ch_status_OS_plot_plac$table + theme(axis.line = element_blank(),
                                                                       axis.text.y= element_blank(),
                                                                       axis.text.x = element_blank(),
                                                                       axis.ticks = element_blank(),
                                                                       axis.title.x = element_blank(),
                                                                       plot.title = element_text(size=14))

ch_status_OS_plot_plac$plot <- ch_status_OS_plot_plac$plot +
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

ch_status_OS_plot_plac

png("output/figures/OS_CH/S8_Placebo_VAF_cat.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_OS_plot_plac)
dev.off()

###SUPP FIGURE: Overall survival - Ibrutinib (VAFgroup_CH) ----
ch_status_OS_ibr <- survfit(Surv(OS.months, OS.status) ~ VAFgroup_CH, data = pat%>%filter(Treatment.group == "Ibrutinib"))

ch_status_OS_plot_ibr <- ggsurvplot(ch_status_OS_ibr, font.main=c(16),
                                     font.x=c(16), font.tickslab=c(16),
                                     font.y=c(16),
                                     font.legend=c(16),
                                     legend.title="",
                                     legend.labs=c('VAF 0.5-2%', 'VAF 2-5%', 'VAF 5-10%', 'VAF 10-100%', "no CH"),
                                     censor.size=5,
                                     size=1,
                                     title="OS, Ibrutinib",font.title = c("bold"),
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

ch_status_OS_plot_ibr$table <- ch_status_OS_plot_ibr$table + theme(axis.line = element_blank(),
                                                                     axis.text.y= element_blank(),
                                                                     axis.text.x = element_blank(),
                                                                     axis.ticks = element_blank(),
                                                                     axis.title.x = element_blank(),
                                                                     plot.title = element_text(size=14))

ch_status_OS_plot_ibr$plot <- ch_status_OS_plot_ibr$plot +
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

ch_status_OS_plot_ibr

png("output/figures/OS_CH/S9_Ibrutinib_VAF_cat.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_OS_plot_ibr)
dev.off()


###SUPP FIGURE : Overall survival - Clb-Obi (VAFgroup_CH) ----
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

png("output/figures/OS_CH/S14_Chlorambucil_VAF_cat.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_OS_plot_clb)
dev.off()

###SUPP FIGURE: Overall survival - Venetoclax (VAFgroup_CH) ----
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

png("output/figures/OS_CH/S15_Venetoclax_VAF_cat.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_OS_plot_ven)
dev.off()

###SUPP FIGURE: Overall survival - PPM1D mutated pat in Clb-Obi ----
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
  
png("output/figures/OS_CH/S20_PPM1D_Clb-Obi_atrisk.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_plot)
dev.off()

###Overall survival - BAX mutated pat in Ven-Obi (at C7D1) ----
pat_filtered <- pat %>% filter(Treatment.group == "Ven-Obi") #consider Ven-Obi arm

ch_status <- survfit(Surv(OS.months, OS.status) ~ baxpat, data = pat_filtered)

ch_status_plot <- ggsurvplot(ch_status, font.main=c(16),
                             font.x=c(16), font.tickslab=c(16),
                             font.y=c(16),
                             font.legend=c(16),
                             legend.title="",
                             legend.labs = c("Other", "BAX-mutated CH"),
                             censor.size=5,
                             size=1,
                             title= "OS, Ven-Obi",font.title = c("bold"),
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

png("output/figures/OS_CH/BAX_Ven-Obi_atrisk.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_plot)
dev.off()


###Overall survival - U2AF1 mutated pat in Ven-Obi (at 24MFU)----
pat_filtered <- pat %>% filter(Treatment.group == "Ven-Obi") #consider Ven-Obi arm

ch_status <- survfit(Surv(OS.months, OS.status) ~ u2af1pat, data = pat_filtered)

ch_status_plot <- ggsurvplot(ch_status, font.main=c(16),
                             font.x=c(16), font.tickslab=c(16),
                             font.y=c(16),
                             font.legend=c(16),
                             legend.title="",
                             legend.labs = c("Other", "U2AF1-mutated CH"),
                             censor.size=5,
                             size=1,
                             title= "OS, Ven-Obi",font.title = c("bold"),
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

png("output/figures/OS_CH/U2AF1_Ven-Obi_atrisk.png", width = 7*250, height = 7*250, res = 250)
print(ch_status_plot)
dev.off()

      
#PFS and OS Cox multivariate analysis ----

#set reference levels for Cox analysis
pat <- pat%>%mutate(CH_label=relevel(CH_label, ref="CH-"))%>%
  mutate(VAFgroup_CH=relevel(VAFgroup_CH, ref="NA"))%>%
  mutate(TP53_status=relevel(del17p, ref="no"))%>%
  mutate(IGHV.status=relevel(IGHV.status, ref = "mutated"))

#dependent variables for PFS and OS
dependent_pfs <- "Surv(PFS.months, PFS.status)"
dependent_os <- "Surv(OS.months, OS.status)"

#function for Forest Plots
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

# #OS multivariable according to CH ----
# 
# library(dplyr)
# library(finalfit)
# library(forestplot)
# library(grid)   
# library(stringr)
# library(tidyr)
# 
# explanatory_CH <- c("Age", "CH_label", "IGHV.status", "del17p")
# dependent_os <- "Surv(OS.months, OS.status)"
# ff_tab <- pat %>%
#   finalfit(dependent = dependent_os, explanatory = explanatory_CH)
# 
# plot_data <- pat %>%
#   finalfit(dependent = dependent_os, explanatory = explanatory_CH, metrics = FALSE) %>%
#   mutate(
#     HR_multi        = as.numeric(str_extract(`HR (multivariable)`, "^[0-9.]+")),
#     Conf.low_multi  = as.numeric(str_extract(`HR (multivariable)`, "(?<=\\()[0-9.]+")),
#     Conf.high_multi = as.numeric(str_extract(`HR (multivariable)`, "(?<=-)[0-9.]+")),
#     p_value_multi   = ifelse(
#       str_detect(`HR (multivariable)`, "p<"),
#       str_extract(`HR (multivariable)`, "<0\\.\\d+"),
#       paste0(sprintf("%.3f", as.numeric(str_extract(`HR (multivariable)`, "(?<=p=)[0-9.]+"))))
#     )
#   ) %>%
#   rename(Variable = !!sym(paste0("Dependent: ", dependent_os))) %>%
#   rename_with(~ "Value", .cols = 2) %>%
#   mutate(Variable = ifelse(is.na(Variable) | Variable == "", NA, Variable)) %>%
#   tidyr::fill(Variable, .direction = "down") %>%
#   filter(Value %in% c("Mean (SD)", "CH+", "unmutated", "yes")) %>%
#   mutate(
#     Value = dplyr::case_when(
#       Value == "Mean (SD)" ~ "Age",
#       Value == "CH+"       ~ "CH+",
#       Value == "unmutated" ~ "IGHV unmutated",
#       Value == "yes"       ~ "del17p",
#       TRUE ~ Value
#     )
#   ) %>%
#   mutate(Value = factor(Value, levels = c("Age", "IGHV unmutated", "del17p", "CH+"))) %>%
#   arrange(Value)
# 
# tabletext <- cbind(
#   c("Variable", as.character(plot_data$Value)),
#   c("HR",       sprintf("%.2f", plot_data$HR_multi)),
#   c("95% CI",   sprintf("[%.2f - %.2f]", plot_data$Conf.low_multi, plot_data$Conf.high_multi)),
#   c("p-value",  plot_data$p_value_multi)
# )
# 
# df_forest <- data.frame(
#   mean  = c(NA, plot_data$HR_multi),
#   lower = c(NA, plot_data$Conf.low_multi),
#   upper = c(NA, plot_data$Conf.high_multi)
# )
# 
# forestplot(
#   labeltext   = tabletext,
#   mean  = df_forest$mean,
#   lower = df_forest$lower,
#   upper = df_forest$upper,
#   align = c("l"),
#   xlab  = "Hazard Ratio (95% CI)",
#   hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
#   xticks = c(0.25, 1, 4, 8),
#   zero = 1,
#   colgap = unit(5, "mm"),
#   ci.vertices = TRUE,
#   boxsize = 0.25,
#   new_page = TRUE,
#   txt_gp = fpTxtGp(
#     label = gpar(fontfamily = "sans", cex = 1.25),
#     ticks = gpar(cex = 1.1),
#     xlab  = gpar(cex = 1.2),
#     title = gpar(cex = 1.2)
#   ),
#   graph.pos = 3,
#   col = fpColors(box = "black", lines = "black", zero = "gray70")
# )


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
### SUPP FIGURE PFS Placebo ----
png(filename = "Output/Figures/PFS_CH/S12_Placebo_VAFgroup_ForestPlot.png", width = 600, height = 400)
plot_forest("tabletext_PFS_Placebo", "df_forest_PFS_Placebo", xticks = c(0.25, 1, 4, 8))
dev.off()

#check convergence of regression coefficients
cox_model <- coxph(Surv(PFS.months, PFS.status) ~ Age + VAFgroup_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Placebo"))
summary(cox_model)

 ### SUPP FIGURE PFS Ibrutinib ----
png(filename = "Output/Figures/PFS_CH/S13_Ibrutinib_VAFgroup_ForestPlot.png", width = 600, height = 400)
plot_forest("tabletext_PFS_Ibrutinib", "df_forest_PFS_Ibrutinib", xticks = c(0.25, 10, 40))
dev.off()

#check convergence of regression coefficients
cox_model <- coxph(Surv(PFS.months, PFS.status) ~ Age + VAFgroup_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Ibrutinib"))
summary(cox_model)

### FIGURE PFS Clb-Obi ----
png(filename = "Output/Figures/PFS_CH/5D_Chlorambucil_VAFgroup_ForestPlot.png", width = 600, height = 400)
plot_forest("tabletext_PFS_Clb-Obi", "df_forest_PFS_Clb-Obi", xticks = c(0.25, 1, 3, 5))
dev.off()

#check convergence of regression coefficients
cox_model <- coxph(Surv(PFS.months, PFS.status) ~ Age + VAFgroup_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Clb-Obi"))
summary(cox_model)

### FIGURE PFS Ven-Obi ----
png(filename = "Output/Figures/PFS_CH/5E_Venetoclax_VAFgroup_ForestPlot.png", width = 600, height = 400)
plot_forest("tabletext_PFS_Ven-Obi", "df_forest_PFS_Ven-Obi", xticks = c(0.25, 1, 4, 8))
dev.off()

#check convergence of regression coefficients
cox_model <- coxph(Surv(PFS.months, PFS.status) ~ Age + VAFgroup_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Ven-Obi"))
summary(cox_model)

### FIGURE OS Placebo ----
png(filename = "Output/Figures/OS_CH/5B_Placebo_VAFgroup_ForestPlot.png", width = 600, height = 400)
plot_forest("tabletext_OS_Placebo", "df_forest_OS_Placebo", xticks = c(0.25, 10, 40))
dev.off()

#check convergence of regression coefficients
cox_model <- coxph(Surv(OS.months, OS.status) ~ Age + VAFgroup_CH + IGHV.status + del17p,
data = pat%>%filter(Treatment.group == "Placebo"))
summary(cox_model)

### FIGURE OS Ibrutinib ----
png(filename = "Output/Figures/OS_CH/5C_Ibrutinib_VAFgroup_ForestPlot.png", width = 600, height = 400)
plot_forest("tabletext_OS_Ibrutinib", "df_forest_OS_Ibrutinib", xticks = c(0.25, 10, 30))
dev.off()

#check convergence of regression coefficients
cox_model <- coxph(Surv(OS.months, OS.status) ~ Age + VAFgroup_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Ibrutinib"))
summary(cox_model)

### SUPP FIGURE OS Clb-Obi ----
png(filename = "Output/Figures/OS_CH/S16_Chlorambucil_VAFgroup_ForestPlot.png", width = 600, height = 400)
plot_forest("tabletext_OS_Clb-Obi", "df_forest_OS_Clb-Obi", xticks = c(0.25, 1, 3, 5))
dev.off()

#check convergence of regression coefficients
cox_model <- coxph(Surv(OS.months, OS.status) ~ Age + VAFgroup_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Clb-Obi"))
summary(cox_model)

### SUPP FIGURE OS Ven-Obi ----
png(filename = "Output/Figures/OS_CH/S17_Venetoclax_VAFgroup_ForestPlot.png", width = 600, height = 400)
plot_forest("tabletext_OS_Ven-Obi", "df_forest_OS_Ven-Obi", xticks = c(0.25, 1, 4, 8))
dev.off()

#check convergence of regression coefficients
cox_model <- coxph(Surv(OS.months, OS.status) ~ Age + VAFgroup_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Ven-Obi"))
summary(cox_model)

## PFS and OS according to maxVAF ----
pat$maxVAF_CH[is.na(pat$maxVAF_CH)] <- 0 #set maxVAF to 0 for CH-

#PFS Placebo
#check convergence of regression coefficients
cox_model <- coxph(Surv(PFS.months, PFS.status) ~ Age + maxVAF_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Placebo"))
summary(cox_model)

#PFS Ibrutinib
#check convergence of regression coefficients
cox_model <- coxph(Surv(PFS.months, PFS.status) ~ Age + maxVAF_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Ibrutinib"))
summary(cox_model)

#PFS Clb-Obi
#check convergence of regression coefficients
cox_model <- coxph(Surv(PFS.months, PFS.status) ~ Age + maxVAF_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Clb-Obi"))
summary(cox_model)

#PFS Ven-Obi
#check convergence of regression coefficients
cox_model <- coxph(Surv(PFS.months, PFS.status) ~ Age + maxVAF_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Ven-Obi"))
summary(cox_model)

#OS Placebo
#check convergence of regression coefficients
cox_model <- coxph(Surv(OS.months, OS.status) ~ Age + maxVAF_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Placebo"))
summary(cox_model)

#OS Ibrutinib
#check convergence of regression coefficients
cox_model <- coxph(Surv(OS.months, OS.status) ~ Age + maxVAF_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Ibrutinib"))
summary(cox_model)

#OS Clb-Obi
#check convergence of regression coefficients
cox_model <- coxph(Surv(OS.months, OS.status) ~ Age + maxVAF_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Clb-Obi"))
summary(cox_model)

#OS Ven-Obi
#check convergence of regression coefficients
cox_model <- coxph(Surv(OS.months, OS.status) ~ Age + maxVAF_CH + IGHV.status + del17p,
                   data = pat%>%filter(Treatment.group == "Ven-Obi"))
summary(cox_model)

rm(list = setdiff(ls(), c("pat", "pat12", "pat14", "adv_ev12", "adv_ev14", "mut12_CH", "mut14_CH", "mut_CH", "gene_colors")))

#Safety Cohort ----
##Preprocessing ----
#rename variables for merge
adv_ev12 <- adv_ev12 %>% rename(Patient.ID = `Patient_identification_GCLLSG`)
adv_ev12$Resolution_date <- as.Date(as.numeric(adv_ev12$Resolution_date), origin = "1899-12-30")
adv_ev12$Duration <- as.numeric(difftime(adv_ev12$Resolution_date, adv_ev12$Date_of_onset, units = "days"))
adv_ev12 <- adv_ev12 %>% rename(study = Study_identifier)
adv_ev12 <- adv_ev12 %>% rename(Treatment.group = Actual_study_treatment_received) #in CLL12, 3 pat got Ibr despite randomization to Plac
adv_ev14 <- adv_ev14 %>% rename(Treatment.group = CT_fl_reg)
adv_ev12 <- adv_ev12 %>% rename(Safety.population = Allocation_to_safety_population)
adv_ev12 <- adv_ev12 %>% mutate(Safety.population = ifelse(Safety.population == "yes", 1, 0))
adv_ev12 <- adv_ev12 %>% rename(Term = `Diagnosis_/_side_effect`)
adv_ev14 <- adv_ev14 %>% rename(SOC_MedDRA = SOC)
adv_ev14 <- adv_ev14 %>% rename(MedDRA_PT = PT)
adv_ev14 <- adv_ev14 %>% rename(HLGT_MedDRA = HLGT.medra)
adv_ev14 <- adv_ev14 %>% rename(HLT_MedDRA = HLT.medra)
adv_ev14 <- adv_ev14 %>% rename(Maximum_CTC_grade = maxCTC)
adv_ev12 <- adv_ev12 %>% rename(SAE = `Serious_AE?`)
adv_ev12$Date_of_onset <- as.Date((adv_ev12$Date_of_onset))
adv_ev14$onset.date <- as.Date((adv_ev14$onset.date))
adv_ev14$resolution.date <- as.Date(adv_ev14$resolution.date)
adv_ev14 <- adv_ev14 %>% rename(Date_of_onset = onset.date)
adv_ev14 <- adv_ev14 %>% rename(Resolution_date = resolution.date)
adv_ev14$Duration <- as.numeric(difftime(adv_ev14$Resolution_date, adv_ev14$Date_of_onset, units = "days"))
adv_ev12 <- adv_ev12 %>% rename(related = Relationship_to_study_drugs)
adv_ev12 <- adv_ev12 %>% rename(outcome = Outcome_of_event)

#Define Safety cohort
pat_safety <-  pat%>%filter(Safety.population == 1)
pat_safety$Treatment.group[pat_safety$Study == "CLL12"] <- pat_safety$Actual_study_treatment_received[pat_safety$Study == "CLL12"] #Caution: Treatment.group is ITT in pat, but actually received in pat_safety

## merge adv_ev12 and adv_ev14 ----

## Check pat12 and pat14 for class and value match and merge them 
#Check whether columns have same class and values
# common_columns <- intersect(names(adv_ev12), names(adv_ev14))
# class_check <- sapply(common_columns, function(col) {
#   class_df1 <- class(adv_ev12[[col]])
#   class_df2 <- class(adv_ev14[[col]])
#   identical(class_df1, class_df2)
# })
# compare_unique_values <- function(column) {
#   unique_df1 <- unique(adv_ev12[[column]])
#   unique_df2 <- unique(adv_ev14[[column]])
#   cat("Column:", column, "\n")
#   cat("adv_ev12 unique values:\n", unique_df1, "\n")
#   cat("adv_ev14 unique values:\n", unique_df2, "\n\n")
# }
# value_check <- sapply(common_columns, compare_unique_values)

adv_ev <- bind_rows(adv_ev12, adv_ev14)

cytopenias14 <- adv_ev14%>%filter(HLT_MedDRA %in% c("Anaemias NEC","Neutropenias","Thrombocytopenias"))
table(cytopenias14$Period)

neutropeniasven <- adv_ev14%>%filter(HLT_MedDRA == "Neutropenias")%>%filter(Treatment.group == "VEN")
table(neutropeniasven$Period)

for (p in pat$Patient.ID){
  adv_ev_pat <- adv_ev%>%filter(Patient.ID == p) #data frame for adverse events per patient
  
  #incorporate in pat_safety
  pat_safety[["anemia"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$HLT_MedDRA == "Anaemias NEC") #deficiency and hemolytic anemias are not included
  pat_safety[["anemia_max_duration"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Duration[adv_ev_pat$HLT_MedDRA == "Anaemias NEC"])
  pat_safety[["anemia_max_CTC_grade"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Maximum_CTC_grade[adv_ev_pat$HLT_MedDRA == "Anaemias NEC"])
  pat_safety[["anemia_trt_period"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$Period[adv_ev_pat$HLT_MedDRA == "Anaemias NEC"] %in% c("Combination Treatment Period",
                                                                                                                                         "Ven Single Agent Treatment Period",
                                                                                                                                         "Clb Single Agent Treatment Period"))
  pat_safety[["anemia_posttrt_period"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$Period[adv_ev_pat$HLT_MedDRA == "Anaemias NEC"] %in% c("Ven Post-Treatment Period",
                                                                                                                                         "Clb Post-Treatment Period"))
  pat_safety[["neutropenia"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$HLT_MedDRA == "Neutropenias") 
  pat_safety[["neutropenia_max_duration"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Duration[adv_ev_pat$HLT_MedDRA == "Neutropenias"])
  pat_safety[["neutropenia_max_CTC_grade"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Maximum_CTC_grade[adv_ev_pat$HLT_MedDRA == "Neutropenias"])
  pat_safety[["neutropenia_trt_period"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$Period[adv_ev_pat$HLT_MedDRA == "Neutropenias"] %in% c("Combination Treatment Period",
                                                                                                                                         "Ven Single Agent Treatment Period",
                                                                                                                                         "Clb Single Agent Treatment Period"))
  pat_safety[["neutropenia_posttrt_period"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$Period[adv_ev_pat$HLT_MedDRA == "Neutropenias"] %in% c("Ven Post-Treatment Period",
                                                                                                                                             "Clb Post-Treatment Period"))
  
  pat_safety[["thrombocytopenia"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$HLT_MedDRA == "Thrombocytopenias") #immune thrombocytopenias not included
  pat_safety[["thrombocytopenia_max_duration"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Duration[adv_ev_pat$HLT_MedDRA == "Thrombocytopenias"])
  pat_safety[["thrombocytopenia_max_CTC_grade"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Maximum_CTC_grade[adv_ev_pat$HLT_MedDRA == "Thrombocytopenias"])
  pat_safety[["thrombocytopenia_trt_period"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$Period[adv_ev_pat$HLT_MedDRA == "Thrombocytopenias"] %in% c("Combination Treatment Period",
                                                                                                                                         "Ven Single Agent Treatment Period",
                                                                                                                                         "Clb Single Agent Treatment Period"))
  pat_safety[["thrombocytopenia_posttrt_period"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$Period[adv_ev_pat$HLT_MedDRA == "Thrombocytopenias"] %in% c("Ven Post-Treatment Period",
                                                                                                                                             "Clb Post-Treatment Period"))
  
  pat_safety[["cardiac_arrhythmias"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$HLGT_MedDRA == "Cardiac arrhythmias")
  pat_safety[["cardiac_arrhythmias_max_CTC_grade"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Maximum_CTC_grade[adv_ev_pat$HLGT_MedDRA == "Cardiac arrhythmias"])
  pat_safety[["atr_fib"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$MedDRA_PT == "Atrial fibrillation")
  pat_safety[["atr_fib_max_CTC_grade"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Maximum_CTC_grade[adv_ev_pat$MedDRA_PT == "Atrial fibrillation"])
  pat_safety[["hypertens_disorders"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$HLGT_MedDRA == "Vascular hypertensive disorders")
  pat_safety[["hypertens_disorders_max_CTC_grade"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Maximum_CTC_grade[adv_ev_pat$HLGT_MedDRA == "Vascular hypertensive disorders"])
  pat_safety[["hemorrhages"]][pat_safety$Patient.ID == p] <- any(adv_ev_pat$HLGT_MedDRA == "Vascular haemorrhagic disorders")
  pat_safety[["hemorrhages_max_CTC_grade"]][pat_safety$Patient.ID == p] <- max(adv_ev_pat$Maximum_CTC_grade[adv_ev_pat$HLGT_MedDRA == "Vascular haemorrhagic disorders"])
}

#define any_cytopenia
pat_safety$any_cytopenia <- pat_safety$anemia | pat_safety$neutropenia | pat_safety$thrombocytopenia
pat_safety$any_cytopenia_max_CTC_grade <- pmax(pat_safety$anemia_max_CTC_grade, 
                                               pat_safety$neutropenia_max_CTC_grade, 
                                               pat_safety$thrombocytopenia_max_CTC_grade, 
                                               na.rm = TRUE)
pat_safety$any_cytopenia_trt_period <- pat_safety$anemia_trt_period | pat_safety$neutropenia_trt_period | pat_safety$thrombocytopenia_trt_period
pat_safety$any_cytopenia_posttrt_period <- pat_safety$anemia_posttrt_period | pat_safety$neutropenia_posttrt_period | pat_safety$thrombocytopenia_posttrt_period

#safety data frames for treatment arms
pat_safety_ibr <- pat_safety%>%filter(Treatment.group == "Ibrutinib") #Treatment group here: treatment actually received
pat_safety_plac <- pat_safety%>%filter(Treatment.group == "Placebo")
pat_safety_ven <-  pat_safety%>%filter(Treatment.group == "Ven-Obi")
pat_safety_clb <-  pat_safety%>%filter(Treatment.group == "Clb-Obi")
pat_safety_cll12 <- pat_safety%>%filter(Treatment.group %in% c("Ibrutinib", "Placebo"))
pat_safety_cll14 <- pat_safety%>%filter(Treatment.group %in% c("Ven-Obi", "Clb-Obi"))

  ##Safety: statistical testing ----
### Influence of CH on toxicity outcomes ----
columns_to_test <- c("any_cytopenia", "anemia", "neutropenia", "thrombocytopenia", "cardiac_arrhythmias", "atr_fib", "hypertens_disorders", "hemorrhages")

# Function to apply Fisher's test between col1 and col2 in data
apply_fisher_test <- function(data, col1, col2) {
  contingency_table <- table(data[[col1]], data[[col2]])
  fisher_test_result <- fisher.test(contingency_table)
  list(
    column1 = col1,
    column2 = col2,
    p_value = fisher_test_result$p.value,
    odds_ratio = ifelse(!is.null(fisher_test_result$estimate), fisher_test_result$estimate, NA),
    conf_lower = ifelse(!is.null(fisher_test_result$conf.int), fisher_test_result$conf.int[1], NA),
    conf_upper = ifelse(!is.null(fisher_test_result$conf.int), fisher_test_result$conf.int[2], NA)
  )
}

#CH on columns_to_test in patients of all arms
fisher_results <- lapply(columns_to_test, function(col) apply_fisher_test(pat_safety, "CH", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df%>%
  rename(Outcome = column2)%>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages"))%>%
  mutate(Outcome = factor(Outcome, levels = rev(c("Any Cytopenia","Anemia","Neutropenia","Thrombocytopenia",
                                                "Cardiac Arrhythmias", "Atrial Fibrillation","Hypertensive Disorders",
                                                 "Hemorrhages"))))%>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

####FIGURE: Forest Plot Toxicity all arms----
png(filename = "Output/Figures/4A_allarms_toxicity_CH.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

####with treatment vs. post treatment period cytopenias (CLL14 only)----
columns_to_test_trt <- c("any_cytopenia", "anemia", "neutropenia", "thrombocytopenia", "cardiac_arrhythmias", "atr_fib", "hypertens_disorders", "hemorrhages", "anemia_trt_period",
                         "anemia_posttrt_period","neutropenia_trt_period","neutropenia_posttrt_period","thrombocytopenia_trt_period","thrombocytopenia_posttrt_period")

fisher_results <- lapply(columns_to_test_trt, function(col) apply_fisher_test(pat_safety_cll14, "CH", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df %>%
  rename(Outcome = column2) %>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages",
      Outcome == "anemia_trt_period" ~ "Anemia (Trt Period)",
      Outcome == "anemia_posttrt_period" ~ "Anemia (Post-Trt Period)",
      Outcome == "neutropenia_trt_period" ~ "Neutropenia (Trt Period)",
      Outcome == "neutropenia_posttrt_period" ~ "Neutropenia (Post-Trt Period)",
      Outcome == "thrombocytopenia_trt_period" ~ "Thrombocytopenia (Trt Period)",
      Outcome == "thrombocytopenia_posttrt_period" ~ "Thrombocytopenia (Post-Trt Period)"
    )
  ) %>%
  mutate(Outcome = factor(Outcome, levels = rev(c(
    "Any Cytopenia", "Anemia", "Anemia (Trt Period)", "Anemia (Post-Trt Period)","Neutropenia","Neutropenia (Trt Period)", "Neutropenia (Post-Trt Period)",
    "Thrombocytopenia", "Thrombocytopenia (Trt Period)", "Thrombocytopenia (Post-Trt Period)",
    "Cardiac Arrhythmias", "Atrial Fibrillation", "Hypertensive Disorders", "Hemorrhages"
  )))) %>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)
df_forest_ae[2, 1] <- 100 #Inf not possible => approximate
df_forest_ae[2, 3] <- 100 #Inf not possible => approximate
#####Forest Plot Toxicity cll14 (treatment period)----
png(filename = "Output/Figures/cll14_toxicity_CH_period.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()


 ####u2af1pat on toxicity ----
#u2af1pat on columns_to_test_trt in patients of all arms
fisher_results <- lapply(columns_to_test, function(col) apply_fisher_test(pat_safety, "u2af1pat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df%>%
  rename(Outcome = column2)%>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages"))%>%
  mutate(Outcome = factor(Outcome, levels = rev(c("Any Cytopenia","Anemia","Neutropenia","Thrombocytopenia",
                                                  "Cardiac Arrhythmias", "Atrial Fibrillation","Hypertensive Disorders",
                                                  "Hemorrhages"))))%>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity all arms U2AF1----
png(filename = "Output/Figures/allarms_toxicity_u2af1.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

####u2af1pat on columns_to_test in patients of CLL14 (incl. period)
fisher_results <- lapply(columns_to_test_trt, function(col) apply_fisher_test(pat_safety_cll14, "u2af1pat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df %>%
  rename(Outcome = column2) %>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages",
      Outcome == "anemia_trt_period" ~ "Anemia (Trt Period)",
      Outcome == "anemia_posttrt_period" ~ "Anemia (Post-Trt Period)",
      Outcome == "neutropenia_trt_period" ~ "Neutropenia (Trt Period)",
      Outcome == "neutropenia_posttrt_period" ~ "Neutropenia (Post-Trt Period)",
      Outcome == "thrombocytopenia_trt_period" ~ "Thrombocytopenia (Trt Period)",
      Outcome == "thrombocytopenia_posttrt_period" ~ "Thrombocytopenia (Post-Trt Period)"
    )
  ) %>%
  mutate(Outcome = factor(Outcome, levels = rev(c(
    "Any Cytopenia", "Anemia", "Anemia (Trt Period)", "Anemia (Post-Trt Period)","Neutropenia","Neutropenia (Trt Period)", "Neutropenia (Post-Trt Period)",
    "Thrombocytopenia", "Thrombocytopenia (Trt Period)", "Thrombocytopenia (Post-Trt Period)",
    "Cardiac Arrhythmias", "Atrial Fibrillation", "Hypertensive Disorders", "Hemorrhages"
  )))) %>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity CLL14 U2AF1----
png(filename = "Output/Figures/cll14_toxicity_u2af1.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

#u2af1pat on columns_to_test_trt in patients of Ven-Obi (incl. period)
fisher_results <- lapply(columns_to_test_trt, function(col) apply_fisher_test(pat_safety_ven, "u2af1pat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df %>%
  rename(Outcome = column2) %>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages",
      Outcome == "anemia_trt_period" ~ "Anemia (Trt Period)",
      Outcome == "anemia_posttrt_period" ~ "Anemia (Post-Trt Period)",
      Outcome == "neutropenia_trt_period" ~ "Neutropenia (Trt Period)",
      Outcome == "neutropenia_posttrt_period" ~ "Neutropenia (Post-Trt Period)",
      Outcome == "thrombocytopenia_trt_period" ~ "Thrombocytopenia (Trt Period)",
      Outcome == "thrombocytopenia_posttrt_period" ~ "Thrombocytopenia (Post-Trt Period)"
    )
  ) %>%
  mutate(Outcome = factor(Outcome, levels = rev(c(
    "Any Cytopenia", "Anemia", "Anemia (Trt Period)", "Anemia (Post-Trt Period)","Neutropenia","Neutropenia (Trt Period)", "Neutropenia (Post-Trt Period)",
    "Thrombocytopenia", "Thrombocytopenia (Trt Period)", "Thrombocytopenia (Post-Trt Period)",
    "Cardiac Arrhythmias", "Atrial Fibrillation", "Hypertensive Disorders", "Hemorrhages"
  )))) %>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity Ven-Obi U2AF1----
png(filename = "Output/Figures/ven_obi_toxicity_u2af1_period.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()



####ppm1dpat on toxicity ----
# columns_to_test_trt in patients of all arms
fisher_results <- lapply(columns_to_test, function(col) apply_fisher_test(pat_safety, "ppm1dpat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df%>%
  rename(Outcome = column2)%>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages"))%>%
  mutate(Outcome = factor(Outcome, levels = rev(c("Any Cytopenia","Anemia","Neutropenia","Thrombocytopenia",
                                                  "Cardiac Arrhythmias", "Atrial Fibrillation","Hypertensive Disorders",
                                                  "Hemorrhages"))))%>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity all arms PPM1D----
png(filename = "Output/Figures/allarms_toxicity_ppm1d.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

####ppm1dpat on columns_to_test in patients of CLL14 (incl. period)
fisher_results <- lapply(columns_to_test_trt, function(col) apply_fisher_test(pat_safety_cll14, "ppm1dpat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df %>%
  rename(Outcome = column2) %>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages",
      Outcome == "anemia_trt_period" ~ "Anemia (Trt Period)",
      Outcome == "anemia_posttrt_period" ~ "Anemia (Post-Trt Period)",
      Outcome == "neutropenia_trt_period" ~ "Neutropenia (Trt Period)",
      Outcome == "neutropenia_posttrt_period" ~ "Neutropenia (Post-Trt Period)",
      Outcome == "thrombocytopenia_trt_period" ~ "Thrombocytopenia (Trt Period)",
      Outcome == "thrombocytopenia_posttrt_period" ~ "Thrombocytopenia (Post-Trt Period)"
    )
  ) %>%
  mutate(Outcome = factor(Outcome, levels = rev(c(
    "Any Cytopenia", "Anemia", "Anemia (Trt Period)", "Anemia (Post-Trt Period)","Neutropenia","Neutropenia (Trt Period)", "Neutropenia (Post-Trt Period)",
    "Thrombocytopenia", "Thrombocytopenia (Trt Period)", "Thrombocytopenia (Post-Trt Period)",
    "Cardiac Arrhythmias", "Atrial Fibrillation", "Hypertensive Disorders", "Hemorrhages"
  )))) %>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity CLL14 PPM1D----
png(filename = "Output/Figures/cll14_toxicity_ppm1d.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

####ppm1dpat on columns_to_test in patients of Clb-Obi (incl. period)
fisher_results <- lapply(columns_to_test_trt, function(col) apply_fisher_test(pat_safety_clb, "ppm1dpat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df %>%
  rename(Outcome = column2) %>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages",
      Outcome == "anemia_trt_period" ~ "Anemia (Trt Period)",
      Outcome == "anemia_posttrt_period" ~ "Anemia (Post-Trt Period)",
      Outcome == "neutropenia_trt_period" ~ "Neutropenia (Trt Period)",
      Outcome == "neutropenia_posttrt_period" ~ "Neutropenia (Post-Trt Period)",
      Outcome == "thrombocytopenia_trt_period" ~ "Thrombocytopenia (Trt Period)",
      Outcome == "thrombocytopenia_posttrt_period" ~ "Thrombocytopenia (Post-Trt Period)"
    )
  ) %>%
  mutate(Outcome = factor(Outcome, levels = rev(c(
    "Any Cytopenia", "Anemia", "Anemia (Trt Period)", "Anemia (Post-Trt Period)","Neutropenia","Neutropenia (Trt Period)", "Neutropenia (Post-Trt Period)",
    "Thrombocytopenia", "Thrombocytopenia (Trt Period)", "Thrombocytopenia (Post-Trt Period)",
    "Cardiac Arrhythmias", "Atrial Fibrillation", "Hypertensive Disorders", "Hemorrhages"
  )))) %>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity Clb-Obi PPM1D----
png(filename = "Output/Figures/clb_obi_toxicity_ppm1d.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

####baxpat on columns_to_test_trt in patients of all arms ----
fisher_results <- lapply(columns_to_test, function(col) apply_fisher_test(pat_safety, "baxpat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df%>%
  rename(Outcome = column2)%>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages"))%>%
  mutate(Outcome = factor(Outcome, levels = rev(c("Any Cytopenia","Anemia","Neutropenia","Thrombocytopenia",
                                                  "Cardiac Arrhythmias", "Atrial Fibrillation","Hypertensive Disorders",
                                                  "Hemorrhages"))))%>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity all arms BAX----
png(filename = "Output/Figures/allarms_toxicity_bax.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

####baxpat on columns_to_test in patients of CLL14 (incl. period)
fisher_results <- lapply(columns_to_test_trt, function(col) apply_fisher_test(pat_safety_cll14, "baxpat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df %>%
  rename(Outcome = column2) %>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages",
      Outcome == "anemia_trt_period" ~ "Anemia (Trt Period)",
      Outcome == "anemia_posttrt_period" ~ "Anemia (Post-Trt Period)",
      Outcome == "neutropenia_trt_period" ~ "Neutropenia (Trt Period)",
      Outcome == "neutropenia_posttrt_period" ~ "Neutropenia (Post-Trt Period)",
      Outcome == "thrombocytopenia_trt_period" ~ "Thrombocytopenia (Trt Period)",
      Outcome == "thrombocytopenia_posttrt_period" ~ "Thrombocytopenia (Post-Trt Period)"
    )
  ) %>%
  mutate(Outcome = factor(Outcome, levels = rev(c(
    "Any Cytopenia", "Anemia", "Anemia (Trt Period)", "Anemia (Post-Trt Period)","Neutropenia","Neutropenia (Trt Period)", "Neutropenia (Post-Trt Period)",
    "Thrombocytopenia", "Thrombocytopenia (Trt Period)", "Thrombocytopenia (Post-Trt Period)",
    "Cardiac Arrhythmias", "Atrial Fibrillation", "Hypertensive Disorders", "Hemorrhages"
  )))) %>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity CLL14 BAX----
png(filename = "Output/Figures/cll14_toxicity_bax.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

####baxpat on columns_to_test in patients of Ven-Obi (incl. period)
fisher_results <- lapply(columns_to_test_trt, function(col) apply_fisher_test(pat_safety_ven, "baxpat", col))
fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

#Prepare Forest Plot
fisher_results_df <- fisher_results_df %>%
  rename(Outcome = column2) %>%
  mutate(
    Outcome = case_when(
      Outcome == "any_cytopenia" ~ "Any Cytopenia",
      Outcome == "anemia" ~ "Anemia",
      Outcome == "neutropenia" ~ "Neutropenia",
      Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
      Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
      Outcome == "atr_fib" ~ "Atrial Fibrillation",
      Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
      Outcome == "hemorrhages" ~ "Hemorrhages",
      Outcome == "anemia_trt_period" ~ "Anemia (Trt Period)",
      Outcome == "anemia_posttrt_period" ~ "Anemia (Post-Trt Period)",
      Outcome == "neutropenia_trt_period" ~ "Neutropenia (Trt Period)",
      Outcome == "neutropenia_posttrt_period" ~ "Neutropenia (Post-Trt Period)",
      Outcome == "thrombocytopenia_trt_period" ~ "Thrombocytopenia (Trt Period)",
      Outcome == "thrombocytopenia_posttrt_period" ~ "Thrombocytopenia (Post-Trt Period)"
    )
  ) %>%
  mutate(Outcome = factor(Outcome, levels = rev(c(
    "Any Cytopenia", "Anemia", "Anemia (Trt Period)", "Anemia (Post-Trt Period)","Neutropenia","Neutropenia (Trt Period)", "Neutropenia (Post-Trt Period)",
    "Thrombocytopenia", "Thrombocytopenia (Trt Period)", "Thrombocytopenia (Post-Trt Period)",
    "Cardiac Arrhythmias", "Atrial Fibrillation", "Hypertensive Disorders", "Hemorrhages"
  )))) %>%
  arrange(Outcome)

tabletext_ae <- cbind( #text table for forest plot
  c("Outcome", as.character(fisher_results_df$Outcome)),  
  c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
  c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
)

df_forest_ae <- data.frame( #numeric table for forest plot
  mean = c(NA, fisher_results_df$odds_ratio),
  lower = c(NA, fisher_results_df$conf_lower),
  upper = c(NA, fisher_results_df$conf_upper)
)

#####Forest Plot Toxicity Ven-Obi BAX----
png(filename = "Output/Figures/ven_obi_toxicity_bax.png", width = 800, height = 500)

forestplot(
  tabletext_ae,
  df_forest_ae,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = c(0.1, 1, 2, 3),  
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

dev.off()

# ####Clonal fitness on toxicity ----
# load('data/clonalpat.RData') 
# 
# #patients included in CF analysis between C7D1 (1), 24MFU (2), 48MFU (3), respectively.
# pat_safety_CF_12 <- pat_safety_cll14%>%filter(Patient.ID %in% clonalpat12$Patient.ID)%>%
#   left_join(clonalpat12, by = "Patient.ID")%>%
#   mutate(dyn_pos = factor(dyn_pos, levels = c(FALSE, TRUE)))
# 
# pat_safety_CF_13 <- pat_safety_cll14%>%filter(Patient.ID %in% clonalpat13$Patient.ID)%>%
#   left_join(clonalpat13, by = "Patient.ID")%>%
#   mutate(dyn_pos = factor(dyn_pos, levels = c(FALSE, TRUE)))
# 
# pat_safety_CF_23 <- pat_safety_cll14%>%filter(Patient.ID %in% clonalpat23$Patient.ID)%>%
#   left_join(clonalpat23, by = "Patient.ID")%>%
#   mutate(dyn_pos = factor(dyn_pos, levels = c(FALSE, TRUE)))
# 
# #####C7D1 to 24MFU ----
# fisher_results <- lapply(columns_to_test, function(col) apply_fisher_test(pat_safety_CF_12, "dyn_pos", col))
# fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))
# 
# #Prepare Forest Plot
# fisher_results_df <- fisher_results_df%>%
#   rename(Outcome = column2)%>%
#   mutate(
#     Outcome = case_when(
#       Outcome == "any_cytopenia" ~ "Any Cytopenia",
#       Outcome == "anemia" ~ "Anemia",
#       Outcome == "neutropenia" ~ "Neutropenia",
#       Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
#       Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
#       Outcome == "atr_fib" ~ "Atrial Fibrillation",
#       Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
#       Outcome == "hemorrhages" ~ "Hemorrhages"))%>%
#   mutate(Outcome = factor(Outcome, levels = rev(c("Any Cytopenia","Anemia","Neutropenia","Thrombocytopenia",
#                                                   "Cardiac Arrhythmias", "Atrial Fibrillation","Hypertensive Disorders",
#                                                   "Hemorrhages"))))%>%
#   arrange(Outcome)
# 
# tabletext_ae <- cbind( #text table for forest plot
#   c("Outcome", as.character(fisher_results_df$Outcome)),  
#   c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
#   c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
#   c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
# )
# 
# df_forest_ae <- data.frame( #numeric table for forest plot
#   mean = c(NA, fisher_results_df$odds_ratio),
#   lower = c(NA, fisher_results_df$conf_lower),
#   upper = c(NA, fisher_results_df$conf_upper)
# )
# 
# df_forest_ae[2, 1] <- 1000 #Inf not possible => approximate
# df_forest_ae[2, 3] <- 1000 #Inf not possible => approximate
# df_forest_ae[4, 1] <- 1000 #Inf not possible => approximate
# df_forest_ae[4, 3] <- 1000 #Inf not possible => approximate
# df_forest_ae[5, 1] <- 1000 #Inf not possible => approximate
# df_forest_ae[5, 3] <- 1000 #Inf not possible => approximate
# 
# #####Forest Plot Toxicity CF----
# png(filename = "Output/Figures/toxicity_CF12.png", width = 800, height = 500)
# 
# forestplot(
#   tabletext_ae,
#   df_forest_ae,
#   align = c("l"),
#   xlab = "Odds Ratio (OR, 95% CI)",
#   hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
#   xticks = c(0.1, 1, 2, 3),  
#   zero = c(1),  
#   colgap = unit(5, "mm"),
#   ci.vertices = TRUE,
#   boxsize = 0.25,
#   new_page = FALSE,
#   txt_gp = fpTxtGp(
#     label = gpar(fontfamily = "sans", cex = 1.25),
#     ticks = gpar(cex = 1.1),
#     xlab = gpar(cex = 1.2),
#     title = gpar(cex = 1.2)
#   ),
#   graph.pos = 3,
#   col = fpColors(box = "black", lines = "black", zero = "gray70")
# )
# 
# dev.off()
# 
# 
# # Function to apply Wilcoxon rank-sum test between col1 (binary) and col2 (continuous) in data
# apply_wilcox_test <- function(data, col1, col2) {
#   wilcox_test_result <- wilcox.test(data[[col2]] ~ data[[col1]], data = data)
#   median_group1 <- median(data[[col2]][data[[col1]] == "TRUE"], na.rm = TRUE)  # Median for col1 TRUE
#   median_group2 <- median(data[[col2]][data[[col1]] == "FALSE"], na.rm = TRUE) # Median for col1 FALSE
#   list(
#     column1 = col1,
#     column2 = col2,
#     p_value = wilcox_test_result$p.value,
#     median_group1 = median_group1,
#     median_group2 = median_group2
#   )
# }
# 
# wilcox_results <- lapply(columns_to_test, function(col) apply_wilcox_test(pat_safety_CF_12, col, "mean_fitness"))
# wilcox_results_df <- do.call(rbind, lapply(wilcox_results, as.data.frame))
# 
# #####C7D1 to 48MFU and 24MFU to 48MFU ----
# fisher_results <- lapply(columns_to_test, function(col) apply_fisher_test(pat_safety_CF_13, "dyn_pos", col))
# fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))
# 
# fisher_results <- lapply(columns_to_test, function(col) apply_fisher_test(pat_safety_CF_23, "dyn_pos", col))
# fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))

# maxVAF_CH on toxicity  ----
# Linear regression for influence of maxVAF on binary outcomes

# Function to apply logistic regression between a continuous variable and a binary outcome
apply_logistic_regression_continuous <- function(data, outcome_var, predictor_var) {
  data[[outcome_var]] <- as.factor(data[[outcome_var]])
  model <- glm(as.formula(paste(outcome_var, "~", predictor_var)), data = data, family = binomial)
  model_summary <- summary(model)
  coef_table <- model_summary$coefficients # Extract the coefficient for the continuous predictor
  odds_ratio <- exp(coef_table[2, "Estimate"])  # Exponentiated log-odds gives the odds ratio
  ci_lower <- exp(coef_table[2, "Estimate"] - 1.96 * coef_table[2, "Std. Error"])
  ci_upper <- exp(coef_table[2, "Estimate"] + 1.96 * coef_table[2, "Std. Error"])
  p_value <- coef_table[2, "Pr(>|z|)"]
  list(
    predictor = predictor_var,
    outcome = outcome_var,
    p_value = p_value,
    odds_ratio = odds_ratio,
    conf_lower = ci_lower,
    conf_upper = ci_upper
  )
}
#####maxVAF_CH in all patients ----
logistic_results <- lapply(columns_to_test, function(col) apply_logistic_regression_continuous(pat_safety, col, "maxVAF_CH"))
logistic_results_df <- do.call(rbind, lapply(logistic_results, as.data.frame))
logistic_results_df %>%
  kbl() %>%
  kable_styling() %>%
  add_header_above(c("Logistic Regression Results (maxVAF) all" = 6)) 

# Toxicity in treatment arms ----
#loop to list data for forest plots
arms <- unique(pat_safety$Treatment.group)

tabletext_list_ae <- list()
df_forest_list_ae <- list()

for (arm in arms) {
  arm_data <- pat_safety %>% filter(Treatment.group == arm)
  
  fisher_results <- lapply(columns_to_test, function(col) apply_fisher_test(arm_data, "CH", col))
  fisher_results_df <- do.call(rbind, lapply(fisher_results, as.data.frame))
  
  fisher_results_df <- fisher_results_df %>%
    rename(Outcome = column2) %>%
    mutate(
      Outcome = case_when(
        Outcome == "any_cytopenia" ~ "Any Cytopenia",
        Outcome == "anemia" ~ "Anemia",
        Outcome == "neutropenia" ~ "Neutropenia",
        Outcome == "thrombocytopenia" ~ "Thrombocytopenia",
        Outcome == "cardiac_arrhythmias" ~ "Cardiac Arrhythmias",
        Outcome == "atr_fib" ~ "Atrial Fibrillation",
        Outcome == "hypertens_disorders" ~ "Hypertensive Disorders",
        Outcome == "hemorrhages" ~ "Hemorrhages"
      )
    ) %>%
    mutate(Outcome = factor(
      Outcome,
      levels = rev(c(
        "Any Cytopenia", "Anemia", "Neutropenia", "Thrombocytopenia",
        "Cardiac Arrhythmias", "Atrial Fibrillation", "Hypertensive Disorders",
        "Hemorrhages"
      ))
    )) %>%
    arrange(Outcome)
  
  tabletext_ae <- cbind(
    c("Outcome", as.character(fisher_results_df$Outcome)),  
    c("OR", sprintf("%.2f", fisher_results_df$odds_ratio)),  
    c("95% CI", sprintf("[%.2f - %.2f]", fisher_results_df$conf_lower, fisher_results_df$conf_upper)),  
    c("p-value", sprintf("%.3f", fisher_results_df$p_value))  
  )
  
  df_forest_ae <- data.frame(
    mean = c(NA, fisher_results_df$odds_ratio),
    lower = c(NA, fisher_results_df$conf_lower),
    upper = c(NA, fisher_results_df$conf_upper)
  )
  
  tabletext_name <- paste0("tabletext_AE_", arm)
  forest_name <- paste0("df_forest_AE_", arm)
  
  tabletext_list_ae[[tabletext_name]] <- tabletext_ae
  df_forest_list_ae[[forest_name]] <- df_forest_ae
}

#####SUPP FIGURE: Forest Plot Toxicity in Placebo arm ----
df_forest_list_ae[["df_forest_AE_Placebo"]][6, 1] <- 1000 #Inf not possible => approximate
df_forest_list_ae[["df_forest_AE_Placebo"]][6, 3] <- 1000 #Inf not possible
df_forest_list_ae[["df_forest_AE_Placebo"]][8, 1] <- 1000 #Inf not possible
df_forest_list_ae[["df_forest_AE_Placebo"]][8, 3] <- 1000 #Inf not possible
df_forest_list_ae[["df_forest_AE_Placebo"]][8, 3] <- 1000 #Inf not possible
df_forest_list_ae[["df_forest_AE_Placebo"]][7, 1] <- 0.001 #0 not possible
df_forest_list_ae[["df_forest_AE_Placebo"]][7, 2] <- 0.001 #0 not possible

png(filename = "Output/Figures/S3_Placebo_AE_binary_CH.png", width = 800, height = 500)
forestplot(
  tabletext_list_ae[["tabletext_AE_Placebo"]],
  df_forest_list_ae[["df_forest_AE_Placebo"]],
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = log(c(0.01, 0.1, 1, 10, 100)),  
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
  xlog = TRUE,  # Log
  col = fpColors(box = "black", lines = "black", zero = "gray70")
)
dev.off()

#####SUPP FIGURE: Forest Plot Toxicity in Ibrutinib arm ----
png(filename = "Output/Figures/S4_Ibrutinib_AE_binary_CH.png", width = 800, height = 500)
forestplot(
  tabletext_list_ae[["tabletext_AE_Ibrutinib"]],
  df_forest_list_ae[["df_forest_AE_Ibrutinib"]],
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = log(c(0.01,0.1, 1, 10, 100)),  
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
  xlog = TRUE,
  col = fpColors(box = "black", lines = "black", zero = "gray70")
)
dev.off()

#####SUPP FIGURE: Forest Plot Toxicity in Clb-Obi arm ----
df_forest_list_ae[["df_forest_AE_Clb-Obi"]][2, 1] <- 1000 #Inf not possible
df_forest_list_ae[["df_forest_AE_Clb-Obi"]][2, 3] <- 1000 #Inf not possible

png(filename = "Output/Figures/S5_Chlorambucil_AE_binary_CH.png", width = 800, height = 500)
forestplot(
  tabletext_list_ae[["tabletext_AE_Clb-Obi"]],
  df_forest_list_ae[["df_forest_AE_Clb-Obi"]],
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = log(c(0.01,0.1, 1, 10, 100)),  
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
  xlog = TRUE,
  col = fpColors(box = "black", lines = "black", zero = "gray70")
)
dev.off()

#####SUPP FIGURE: Forest Plot Toxicity in Ven-Obi arm ----
df_forest_list_ae[["df_forest_AE_Ven-Obi"]][2, 1] <- 1000 #Inf not possible
df_forest_list_ae[["df_forest_AE_Ven-Obi"]][2, 3] <- 1000 #Inf not possible
png(filename = "Output/Figures/S6_Venetoclax_AE_binary_CH.png", width = 800, height = 500)
forestplot(
  tabletext_list_ae[["tabletext_AE_Ven-Obi"]],
  df_forest_list_ae[["df_forest_AE_Ven-Obi"]],
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = log(c(0.01,0.1, 1, 10, 100)),  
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
  xlog = TRUE,
  col = fpColors(box = "black", lines = "black", zero = "gray70")
)
dev.off()

rm(df_forest_ae, df_forest_list_ae, fisher_results_df, fisher_results, tabletext_list_ae, tabletext_ae, arm,
   forest_name, tabletext_name)

##SPMs----

#add pat info to adv_ev_ch data frame
adv_ev_ch <- merge(adv_ev, pat, by = "Patient.ID") 

#get CLL14 Richter pat from separate table
RT_pat_14 <- read_xlsx('Data/CLL14_Update 2022_CHIP_20240516_RT.xlsx')
RT_pat_14 <- RT_pat_14 %>% filter(richter_status == "yes") %>% filter(Patient.ID %in% pat$Patient.ID)

###CLL12 SPMs ----
#for CLL12, MedDRA classification:
spm12 <- adv_ev_ch%>% filter(study == "CLL12") %>% filter (SOC_MedDRA == "Neoplasms benign, malignant and unspecified (incl cysts and polyps)")

#filter out benign neoplasms
spm12 <- spm12%>% filter(!HLGT_MedDRA %in% c("Cutaneous neoplasms benign","Breast neoplasms benign (incl nipple)",
                                         "Gastrointestinal neoplasms benign","Soft tissue neoplasms benign",
                                         "Renal and urinary tract neoplasms benign", "Miscellaneous and site unspecified neoplasms benign"
                                         , "Reproductive neoplasms female benign", "Neoplasm related morbidities", "Endocrine neoplasms benign" ))
#reclassify in spmclass
spm12 <- spm12 %>%
  mutate(spmclass = case_when(
    HLGT_MedDRA %in% c("Lymphomas non-Hodgkin's B-cell", "Leukaemias") ~ "Hematological",
    HLGT_MedDRA %in% c("Endocrine neoplasms malignant and unspecified", "Miscellaneous and site unspecified neoplasms malignant and unspecified",
                       "Respiratory and mediastinal neoplasms malignant and unspecified", "Reproductive neoplasms male malignant and unspecified",
                       "Reproductive neoplasms female malignant and unspecified",
                       "Soft tissue neoplasms malignant and unspecified", "Breast neoplasms malignant and unspecified (incl nipple)",
                       "Gastrointestinal neoplasms malignant and unspecified", "Ocular neoplasms", "Renal and urinary tract neoplasms malignant and unspecified") ~ "Solid",
    HLT_MedDRA %in% c("Skin melanomas (excl ocular)" ) ~ "Melanoma",
    HLT_MedDRA %in% c("Skin neoplasms malignant and unspecified (excl melanoma)") ~ "NMSC",
    TRUE ~ "Other"
  ))

###CLL14 SPMs ----
#for CLL14, use preclassification
spm14 <- adv_ev_ch%>% filter(study == "CLL14")%>% filter(SPM == "yes")

#clean data and rename
spm14[spm14$Term == "MYELOFIBROSIS",]$grouped.PT.spm <- "Haematological"
spm14[spm14$Term %in% c("BLADDER TUMOR", "TUMOR OF BLADDER"),]$grouped.PT.spm <- "Solid organ tumours"
spm14 <- spm14%>%
  mutate(spmclass = case_when(
    grouped.PT.spm == "Haematological" ~ "Hematological",
    grouped.PT.spm == "Solid organ tumours" ~ "Solid",
    grouped.PT.spm == "Melanomas" ~ "Melanoma",
    grouped.PT.spm == "NMSC" ~ "NMSC",
    grouped.PT.spm == "Other" ~ "Other",
  ))

###merge CLL12 and CLL14 ----
spm <- bind_rows(spm12, spm14)

#patients with several SPMs: count as hematological > solid > Melanoma > NMSC for spm_sel plot, so patients are not counted double
spm_sel <- spm[, c("Patient.ID", "Term", "MedDRA_PT", "HLT_MedDRA", "HLGT_MedDRA", "SOC_MedDRA", "CH", "CH_label", "spmclass")]
spm_sel <- spm_sel %>%
  mutate(spmclass = factor(spmclass, levels = c("Other", "NMSC","Melanoma", "Solid", "Hematological"), ordered = TRUE))
spm_sel <- spm_sel %>%
  group_by(Patient.ID) %>%
  filter(spmclass == max(spmclass)) %>%
  slice(1) %>%
  ungroup()

#add CLL14 Richter pats to spm and spm_sel:
for (p in RT_pat_14$Patient.ID) {
  new_row <- data.frame(
    Patient.ID = p,
    spmclass = "Hematological",
    study = "CLL14",
    MedDRA_PT = "Richter's syndrome",
    HLGT_MedDRA = "Lymphomas non-Hodgkin's B-cell",
    HLT_MedDRA = "Diffuse large B-cell lymphomas",
    SOC_MedDRA = "Neoplasms benign, malignant and unspecified (incl cysts and polyps)",
    CH_label = "CH+" #all CH pos! (pat%>%filter(Patient.ID %in% RT_pat_14$Patient.ID)%>%select(CH_label))
   # MedDRA_PT == "Richter's syndrome"
  )
  spm_sel <- bind_rows(spm_sel, new_row)
  spm <- bind_rows(spm, new_row)
}

#pat 1271 has blastoid MCL AND Richter => remove MCL to avoid to count double
spm_sel <- spm_sel%>%filter(!(Patient.ID == "1271" & HLT_MedDRA == "Mantle cell lymphomas"))
spm <- spm%>%filter(!(Patient.ID == "1271" & HLT_MedDRA == "Mantle cell lymphomas"))

#spmclass with Richter as separate category: spmclassric
spm$spmclassric <- spm$spmclass
spm$spmclassric[spm$MedDRA_PT == "Richter's syndrome"] <- "Richter's Syndrome"
spm_sel$spmclassric <- as.character(spm_sel$spmclass)
spm_sel$spmclassric[spm_sel$MedDRA_PT == "Richter's syndrome"] <- "Richter's Syndrome"

###FIGURE: SPM Plot  with Richter separate ----
total_counts <- data.frame( #CH- and CH+ pat in pat_safety
  CH_label = c("CH-", "CH+"),  
  TotalPatients = c(nrow(pat_safety%>%filter(!CH)), nrow(pat_safety%>%filter(CH))) 
)

spm_sel$spmclassric <- factor(spm_sel$spmclassric, levels = c("Richter's Syndrome", "Hematological", "Solid", "Melanoma", "NMSC", "Other"))

spm_sel_plot <- spm_sel %>%
  group_by(CH_label, spmclassric) %>%
  summarise(count = n()) %>%
  left_join(total_counts, by = "CH_label") %>%
  ungroup() %>%
  mutate(proportion = count / TotalPatients)

levels(spm_sel_plot$spmclassric)[levels(spm_sel_plot$spmclassric) == "Richter's Syndrome"] <- 
  "Richter Transformation"

ggplot(data=spm_sel_plot, aes(x=CH_label, y=proportion, fill=spmclassric)) +
  geom_bar(stat="identity") +
  geom_text(aes(label=scales::percent(proportion, accuracy = 0.1)), 
            position=position_stack(vjust=0.5), color="black") +
  scale_fill_manual(values=c("#DA70D6", "#ff7f0e","#0072B9","#BE5E55", "#4CAF50", "#636363"), 
                    name="Secondary Malignancies") +
  scale_y_continuous(labels = scales::percent) + 
  ylab("Proportion of Patients") +
  theme_minimal() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12)) -> spm_plot

spm_plot
png(paste0("Output/Figures/4B_SPMs_percentage_richter.png"),width=7,height=6,units="in",res=250)
print(spm_plot)
dev.off()

### number of SPMs per patient ----
spm_sel <- spm_sel%>%
  left_join(spm%>%count(Patient.ID,name = "nospm"), by="Patient.ID")

no_spm <- bind_rows( #df for 
  spm_sel %>% mutate(Patient.ID = as.character(Patient.ID))%>% select(Patient.ID, CH_label, nospm),
  pat_safety %>%
    filter(!Patient.ID %in% spm_sel$Patient.ID) %>%
    select(Patient.ID, CH_label) %>%
    mutate(nospm = 0)
)

no_spm <- no_spm %>% #nospm categories
  mutate(
    spm_cat = case_when(
      nospm == 0 ~ "0",
      nospm == 1 ~ "1",
      nospm >= 2 ~ "≥2"
    )
  )
no_spm$spm_cat <- factor(no_spm$spm_cat, levels = c("0", "1", "≥2"))

#plot number of SPM distribution
ggplot(no_spm, aes(x = spm_cat, fill = CH_label)) +
  geom_bar() +
  labs(
    x = "SPMs per Patient",
    y = "Number of Patients",
    fill = "CH Status"
  ) +
  theme_minimal(base_size = 14)

#plot percentages
ggplot(no_spm, aes(x = spm_cat, fill = CH_label)) +
  geom_bar(position = "fill") + 
  scale_y_continuous(labels = scales::percent) +
  labs(
    x = "SPMs per Patient",
    y = "Proportion of Patients",
    fill = "CH Status"
  ) +
  theme_minimal(base_size = 14)

#Fisher's test:
table_spm <- table(no_spm$spm_cat, no_spm$CH_label) #0 vs 1 vs ≥2
fisher.test(table_spm)

no_spm_sub <- no_spm%>% #1 vs. ≥2
  filter(spm_cat %in%c("1", "≥2"))
no_spm_sub$spm_cat <- factor(no_spm_sub$spm_cat, levels = c("1", "≥2"))
table_spm <- table(no_spm_sub$spm_cat, no_spm_sub$CH_label)
fisher.test(table_spm)

rm(table_spm, no_spm_sub, no_spm)

### ORs for SPMs ----
combined_data <- pat_safety %>% #combined data can have >1 row per pat (if several SPMs)
  select(Patient.ID, CH_label) %>%
  mutate(Patient.ID = as.character(Patient.ID)) %>%
  left_join(
    spm %>% 
      mutate(Patient.ID = as.character(Patient.ID)) %>%
      select(-CH_label),
    by = "Patient.ID"
  ) 

#define variables needed for plot
all_spmclasses <- unique(spm$spmclass)
all_spmclassesric <- unique(spm$spmclassric)
nopatsafety <- nrow(pat_safety)
nopatsafetyCHpos <- nrow(pat_safety%>%filter(CH_label == "CH+"))
nopatsafetyCHneg <- nrow(pat_safety%>%filter(CH_label == "CH-"))

#All SPMs incl. Richter Fisher Test
CHposwithspm <- spm_sel%>%filter(CH_label == "CH+")%>%nrow()
CHnegwithspm <- spm_sel%>%filter(CH_label == "CH-")%>%nrow()
CHposwospm <- nopatsafetyCHpos-CHposwithspm
CHnegwospm <- nopatsafetyCHneg-CHnegwithspm
contingency_table <- matrix(
  c(CHposwithspm, CHnegwithspm, CHposwospm, CHnegwospm),
  nrow = 2,
  dimnames = list(
    CH_label = c("CH+", "CH-"),
    spm_status = c("SPM Present", "No SPM")
  )
)

fisher_test <- fisher.test(contingency_table, alternative = "two.sided")
print(fisher_test$p.value)

#Loop to list Fisher results for SPM classes
results_list <- list()

for(class in all_spmclassesric){
  CHposwithspmclass <- combined_data%>%filter(spmclassric == class)%>%filter(CH_label == "CH+")%>%.$Patient.ID%>%unique()%>%length()
  CHnegwithspmclass <- combined_data%>%filter(spmclassric == class)%>%filter(CH_label == "CH-")%>%.$Patient.ID%>%unique()%>%length()
  CHposwospmclass <- nopatsafetyCHpos-CHposwithspmclass
  CHnegwospmclass <- nopatsafetyCHneg-CHnegwithspmclass
  contingency_table <- matrix(
    c(CHposwithspmclass, CHnegwithspmclass, CHposwospmclass, CHnegwospmclass),
    nrow = 2,
    dimnames = list(
      CH_label = c("CH+", "CH-"),
      spm_status = c("SPM Present", "No SPM")
    )
  )
  
  fisher_test <- fisher.test(contingency_table, alternative = "two.sided")
  
  results_list[[class]] <- data.frame( #add to list
    spmclassric = class,
    odds_ratio = fisher_test$estimate,
    conf_low = fisher_test$conf.int[1],
    conf_high = fisher_test$conf.int[2],
    p_value = fisher_test$p.value
  )
  
}

results_df <- do.call(rbind, results_list)
print(results_df)

#Prepare Forest Plot
filtered_results_df <- results_df %>%
  filter(spmclassric != "Other")%>% #remove "other" for Forest Plot
  mutate(spmclassric = recode(spmclassric,
                              "Richter's Syndrome" = "Richter Transformation"),
         spmclassric = factor(spmclassric, levels = c("Richter Transformation", "Hematological", "Solid", "Melanoma", "NMSC")))%>%
  arrange(spmclassric)

tabletext_fisher <- cbind( #text table for Forest Plot
  c("SPM Class", as.character(filtered_results_df$spmclassric)),  
  c("OR", sprintf("%.2f", filtered_results_df$odds_ratio)),  
  c("95% CI", sprintf("[%.2f - %.2f]", filtered_results_df$conf_low, filtered_results_df$conf_high)),  
  c("p-Value", sprintf("%.3f", filtered_results_df$p_value))  
)

df_forest_fisher <- data.frame( #numeric table for Forest plot
  mean = c(NA, filtered_results_df$odds_ratio),
  lower = c(NA, filtered_results_df$conf_low),
  upper = c(NA, filtered_results_df$conf_high)
)

df_forest_fisher[2,1] <- 10000 #Inf not possible => approximate
df_forest_fisher[2,3] <- 10000 #Inf not possible 

options(scipen = 999) #remove scientific annotations

####FIGURE: ORs for SPM incl. Richter classes according to CH status----
png(filename = "Output/Figures/4C_SPM_Forest_Plot_OR_Richter.png", width = 600, height = 350)

forestplot(
  tabletext_fisher,
  df_forest_fisher,
  align = c("l"),
  xlab = "Odds Ratio (OR, 95% CI)",
  hrzl_lines = list("2" = gpar(lwd = 2, col = "black")),
  xticks = log(c(0.1, 1, 10, 100, 1000)),  
  zero = c(1),  
  colgap = unit(5, "mm"),
  ci.vertices = TRUE,
  boxsize = 0.25,
  new_page = FALSE,
  txt_gp = fpTxtGp(
    label = gpar(fontfamily = "sans", cex = 1.25),
    ticks = gpar(cex = 1.1, labels = formatC(c(0.1, 1, 10, 100, 1000), format = "f", digits = 7)),
    xlab = gpar(cex = 1.2),
    title = gpar(cex = 1.2)
  ),
  graph.pos = 3,
  xlog = TRUE,  
  col = fpColors(box = "black", lines = "black", zero = "gray70")
)

dev.off()

###Richter Transformation: ----
richter <- spm%>%filter(MedDRA_PT == "Richter's syndrome")
richter_pat <- richter$Patient.ID
richter_pat <- as.character(richter_pat)
# richter_pat %in% (pat%>%filter(CH)%>%.$Patient.ID) #re-check that all richter_pat are CH pos.

#Prepare plot of CH variants in Richter patients:
#get gene colors and modify
load('data/seqdata_filtered12.RData') #for gene colors
rm(df.germline, df.snp, df.somatic, df.somatic.hotspots, df.syn, genes, my_colors)
gene_colors["PTPN11"] <- "#000080"
gene_colors["GNAS"] <- "#6495ED"
gene_colors["PPM1D"] <- "#4682B4"

#get variants and sort according to VAF
mut_CH$Patient.ID <- gsub("^0+", "", mut_CH$Patient.ID) # Remove leading zeros
mut_CH_sorted <- mut_CH %>%
  filter(Patient.ID %in% richter_pat) %>%
  filter(is.na(chclass) | chclass != "unclear")%>%
  group_by(Patient.ID) %>%
  mutate(MaxVAF = max(VAF, na.rm = TRUE)) %>% 
  ungroup() %>%
  arrange(desc(VAF)) %>% 
  arrange(desc(MaxVAF)) %>% 
  mutate(Patient.ID = factor(Patient.ID, levels = unique(Patient.ID)))%>% 
  mutate(Patient_Num = as.numeric(factor(Patient.ID, unique(Patient.ID))))

#add x_pos to arrange variants in plot
mut_CH_expanded <- mut_CH_sorted %>%
  group_by(Patient.ID) %>%
  mutate(Mutation_Index = row_number()) %>%
  ungroup()%>%
  mutate(pos = as.numeric(as.character(paste0(Patient_Num,".", Mutation_Index))))%>%
  mutate(x_pos = rank(pos))%>%
  mutate(x_pos = cumsum(!duplicated(Patient.ID)) + (row_number() - 1))%>%
  mutate(RT = paste0("RT", Patient_Num))

#position
x_pos_labels <- mut_CH_expanded %>%
  group_by(RT) %>%
  summarise(label_pos = mean(x_pos))

#####FIGURE : CH mutations in Richter patients -----
ggplot(mut_CH_expanded, aes(x = x_pos, y = VAF, fill = Gene)) +
  geom_col(width = 0.8) +
  scale_x_continuous("Patient", 
                     breaks = x_pos_labels$label_pos, 
                     labels = x_pos_labels$RT) +
  scale_y_continuous("Variant Allele Frequency (VAF)", labels = scales::percent) +
  scale_fill_manual(values = gene_colors) +
  theme_minimal() +
  theme(
    legend.title = element_blank(),
    legend.text  = element_text(face = "italic"),   # <- NEU
    axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1.5),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  ) -> p.richtermut
p.richtermut

ggsave("output/figures/S2_Richter_Pat_mut.png", plot = p.richtermut, width = 8, height = 5, units = "in", dpi = 250)

#### Richter Swimmer Plot ----
#data preparation
richter <- left_join(richter, RT_pat_14%>%
                       select("Patient.ID", "SPM_months_random"), by = "Patient.ID") #to add CLL14 Richter pat SPM_months_random (months after randomization)
richter <- richter %>% rename(AE_timepoint = `Timepoint_of_AE_(Cycle_or_999_=_after_EOT)`)
richter <- richter %>%
  mutate(Patient.ID = as.character(Patient.ID)) %>%
  left_join(
    pat %>%
      mutate(Patient.ID = as.character(Patient.ID)) %>%
      select("Patient.ID", "PFS.status", "PFS.months", "OS.status", "OS.months"),
    by = "Patient.ID"
  ) %>%
  mutate(
    PFS.status = if_else(is.na(PFS.status.x), PFS.status.y, PFS.status.x),
    PFS.months = if_else(is.na(PFS.months.x), PFS.months.y, PFS.months.x),
    OS.status = if_else(is.na(OS.status.x), OS.status.y, OS.status.x),
    OS.months = if_else(is.na(OS.months.x), OS.months.y, OS.months.x)
  )

richter_swimmer <- richter%>%select("Patient.ID", "PFS.status", "PFS.months", "OS.status", "OS.months",
                                    "AE_timepoint", "Duration", "Date_of_onset", "Randomization.date", "SPM_months_random")

#for CLL12, need to calculate the date difference manually:
library(lubridate)
richter_swimmer <- richter_swimmer %>%
  mutate(
    Date_of_onset = as.Date(Date_of_onset),
    Randomization.date = as.Date(Randomization.date),
    Months_diff = interval(Randomization.date, Date_of_onset) / months(1)
  )

richter_swimmer <- richter_swimmer%>%
  mutate(SPM_months_random = if_else(is.na(SPM_months_random),Months_diff,SPM_months_random))%>%
  select(-Months_diff)

#####SUPP. FIGURE : Richter Swimmer Plot ----
richter_swimmer <- richter_swimmer %>%
  mutate(
    OS_end = ifelse(OS.status == 1, OS.months, NA),
    OS_arrow = ifelse(OS.status == 0, OS.months, NA)
  )
swimmer_plot <- ggplot(richter_swimmer, aes(y = reorder(Patient.ID, OS.months))) +
  geom_segment(aes(x = 0, xend = OS_end, y = Patient.ID, yend = Patient.ID, color = "OS"),
               size = 2.5, na.rm = TRUE) +
  geom_segment(aes(x = 0, xend = OS_arrow, y = Patient.ID, yend = Patient.ID, color = "OS"),
               size = 2.5, na.rm = TRUE) +
  geom_segment(data = richter_swimmer %>% filter(!is.na(OS_arrow)),
               aes(x = OS_arrow+3, xend = OS_arrow + 8, y = Patient.ID, yend = Patient.ID),
               arrow = arrow(type = "closed", length = unit(0.07, "in")),
               size = 0.8, color = "black") +
  geom_point(aes(x = PFS.months, color = "PFS Event"), size = 4, shape = 16, na.rm = TRUE) +
  geom_point(aes(x = SPM_months_random, color = "Richter Transformation"), size = 4, shape = 18, na.rm = TRUE) +
  labs(
    x = "Months after Randomization",
    y = "Patients",
    title = "Swimmer Plot for OS, PFS, and Richter's Syndrome",
    color = NULL
  ) +
  scale_color_manual(values = c("PFS Event" = "#59A14F", "Richter Transformation" = "#F28E2B", "OS" = "#00315A")) +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(size = 15, face = "bold"),
    axis.title.y = element_text(size = 15, face = "bold"),
    plot.title = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 12),
    legend.position = "right",
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  )

print(swimmer_plot)

ggsave(
  filename = "Output/Figures/4D_Richter_SwimmerPlot.png",
  plot = swimmer_plot,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300
)



