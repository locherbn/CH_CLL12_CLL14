# ==============================================================================
# Clonal Fitness CLL14 FU-- CLL CHIP
#
# Author: Benjamin Locher
#
# Description: plots for presentation (adjusted title and legend size)
#
# Input: seqdata.filtered, ids from ids.R, PatientID_CLL14_C7D1_tx.csv
#
# Output: Plots
# ==============================================================================
# Dependencies   #####
library(dplyr)
library(ggplot2)
library(cowplot)
library(ggthemes)
library(ggpubr)
library(rstatix)
library(writexl)
library(readxl)

#  Load preprocessed sequencing data ----

load('data/interim/seqdata_filtered_FU.RData')

mrd <- read_xlsx('data/external/CLL14_Update 2022_CHIP_20250408.xlsx')%>%
  dplyr::select(c("PatientID", "MRDvalueatC7D1inperipheralbloodNGS", "MRD_value_C12D1_NGS", "MRDvalueatfollowupmonth24inperipheralbloodNGS",
                  "MRDvalueatfollowupmonth48inperipheralbloodNGS"))%>%
  dplyr::rename('Patient.ID' = PatientID, MRDC7 = MRDvalueatC7D1inperipheralbloodNGS, MRDC12 = MRD_value_C12D1_NGS,
                MRD24M = MRDvalueatfollowupmonth24inperipheralbloodNGS, MRD48M=MRDvalueatfollowupmonth48inperipheralbloodNGS)

df.somatic.plus <- left_join(df.somatic.plus, mrd, by = "Patient.ID")

df.somatic.plus$MRDvalue <- NA
df.somatic.plus$MRDvalue[df.somatic.plus$Visite == "C7"] <- df.somatic.plus$MRDC7[df.somatic.plus$Visite == "C7"]
df.somatic.plus$MRDvalue[df.somatic.plus$Visite == "C12"] <- df.somatic.plus$MRDC12[df.somatic.plus$Visite == "C12"]
df.somatic.plus$MRDvalue[df.somatic.plus$Visite == "24M"] <- df.somatic.plus$MRD24M[df.somatic.plus$Visite == "24M"]
df.somatic.plus$MRDvalue[df.somatic.plus$Visite == "48M"] <- df.somatic.plus$MRD48M[df.somatic.plus$Visite == "48M"]

#Functions and themes 
source("src/createMAF.R")
source("src/global_functions_themes.R")

#clonal fitness ----
##Preprocessing ----
tchgenes <- c("BAX", "BCL2L1", "BAK1", "BCL2")
mchgenes <- mchgenes$Gene
ch_genes <- c(mchgenes, tchgenes)

df.somatic.plus%>%
  filter(Gene %in% ch_genes)%>%
  filter(Visite %in% c("C7", "C12", "24M", "48M"))%>% #consider time points with available MRD data
  filter(Patient.ID %in% pat$Patient.ID)-> df.serial #contains all serial CH mutations (Timepoints_sum is >1.5 for each of them, n.mut = 1 (only in 1 time point) removed) CLL mut will be removed via MRD below.

df.serial%>%
  select(!AF_raw:AF_sas)%>%
  select(!cosmic92_coding:nci60)-> df.serial

## rescue serial mutations that get lost through filtering
df.serial%>%
  .$Patmut -> Patmut.serial

##some mutations are only called in one timepoint and were beneath the threshold of 0.001 VAF in the other. 
##Here we include them and set their VAF to the detection threshold. 
#Problem: depth (and t2 but this doesnt have an influence) of these! (so far, they're taken from the other time point. Depth has influence on error calculation further down.
#In order to estimate conservatively, we set the depth to 10. percentile of depth in df.somatic.plus (changes are minimal)

df.somatic.plus %>%
  filter(Patmut %in% Patmut.serial) %>%
  group_by(Patmut) %>%
  mutate(n.serial = n())%>%
  data.frame%>%
  filter(Visite %in% c("C12", "24M", "48M") & VAFC7 == 0)%>%
  mutate(Visite = "C7",
         MRDvalue = MRDC7,
         readDepth = quantile(df.somatic.hotspots$readDepth, probs = 0.1, na.rm= TRUE))%>% #set depth to 10. percentile of depth in df.somatic.plus
  dplyr::select(-n.serial) %>%
  distinct(Patmut, .keep_all = TRUE)-> df.missingC7

df.somatic.plus %>%
  filter(Patmut %in% Patmut.serial) %>%
  group_by(Patmut) %>%
  mutate(n.serial = n())%>%
  data.frame%>%
  filter(Visite %in% c("C7", "24M", "48M") & VAFC12 == 0)%>%
  mutate(Visite = "C12",
         MRDvalue = MRDC12,
         readDepth = quantile(df.somatic.hotspots$readDepth, probs = 0.1, na.rm= TRUE))%>% #set depth to 10. percentile of depth in df.somatic.plus
  dplyr::select(-n.serial) %>%
  distinct(Patmut, .keep_all = TRUE)-> df.missingC12

df.somatic.plus %>%
  filter(Patmut %in% Patmut.serial) %>%
  group_by(Patmut) %>%
  mutate(n.serial = n())%>%
  data.frame%>%
  filter(Visite %in% c("C7", "C12", "48M") & VAF24M == 0)%>%
  mutate(Visite = "24M",
         MRDvalue = MRD24M,
         readDepth = quantile(df.somatic.hotspots$readDepth, probs = 0.1, na.rm= TRUE))%>% #set depth to 10. percentile of depth in df.somatic.plus
  dplyr::select(-n.serial) %>%
  distinct(Patmut, .keep_all = TRUE)-> df.missing24M

df.somatic.plus %>%
  filter(Patmut %in% Patmut.serial) %>%
  group_by(Patmut) %>%
  mutate(n.serial = n())%>%
  data.frame%>%
  filter(Visite %in% c("C7", "C12", "24M") & VAF48M == 0)%>%
  mutate(Visite = "48M",
         MRDvalue = MRD48M,
         readDepth = quantile(df.somatic.hotspots$readDepth, probs = 0.1, na.rm= TRUE))%>% #set depth to 10. percentile of depth in df.somatic.plus
  dplyr::select(-n.serial) %>%
  distinct(Patmut, .keep_all = TRUE)-> df.missing48M

df.missing <- full_join(df.missingC7,df.missingC12)%>%
  full_join(., df.missing24M)%>%
  full_join(., df.missing48M)%>%
  select(!AF_raw:AF_sas)%>%
  select(!cosmic92_coding:nci60)

df.serial <- full_join(df.serial,df.missing)

rm(df.missing24M,df.missing48M, df.missingC7, df.missingC12)

#### set VAF 0 to detection limit
#get detection limit
detlimit <- min(c(subset(df.serial$VAFC7,df.serial$VAFC7!=0),
                  subset(df.serial$VAFC12,df.serial$VAFC12!=0),
                  subset(df.serial$VAF24M,df.serial$VAF24M!=0),
                  subset(df.serial$VAF48M,df.serial$VAF48M!=0)))
#set variants not detected to detection limit VAF (to get representative VAFchange)
df.serial$VAFC7[df.serial$VAFC7 == 0] <- detlimit
df.serial$VAFC12[df.serial$VAFC12 == 0] <- detlimit
df.serial$VAF24M[df.serial$VAF24M == 0] <- detlimit
df.serial$VAF48M[df.serial$VAF48M == 0] <- detlimit

# assign serial data frames for clonal fitness analysis
df.serial%>%
  filter(!is.na(VAFC7) & !is.na(VAFC12)) %>% # serial mutations with timepoints C7 and CD12 available
  filter(!(VAFC7 == detlimit & VAFC12 == detlimit))%>% #remove variants with detlimit in both time points
  filter(MRDvalue < 0.01) -> df.serialC7C12 #remove if MRD >1%

df.serial%>%
  filter(!is.na(VAFC12) & !is.na(VAF24M)) %>% # serial mutations with timepoints C7 and CD12
  filter(!(VAFC12 == detlimit & VAF24M == detlimit))%>% #remove variants with detlimit in both time points
  filter(MRDvalue < 0.01) -> df.serialC1224M #remove if MRD >1%

df.serial%>%
  filter(!is.na(VAF24M) & !is.na(VAF48M)) %>% # serial mutations with timepoints C7 and CD12
  filter(!(VAF24M == detlimit & VAF48M == detlimit))%>% #remove variants with detlimit in both time points
  filter(MRDvalue < 0.01) -> df.serial24M48M #remove if MRD >1%

df.serial%>%
  filter(MRDvalue < 0.01) -> df.serial.comb #remove if MRD >1%

##C7 to C12----
df.serialC7C12 %>%
  filter(Visite == "C7") %>% 
  mutate(vaf_t1=VAFC7,
         depth_t1=readDepth,
         vc_t1=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                depth_t1,vc_t1,vaf_t1,Arm)-> df.C7C12.t1

df.serialC7C12 %>% 
  filter(Visite == "C12") %>%
  mutate(vaf_t2=VAFC12,
         depth_t2=readDepth,
         vc_t2=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                depth_t2,vc_t2,vaf_t2, Visite, Arm)-> df.C7C12.t2

#function to calculate fitness error
h <- function(x){
  return(1/x +(2/(1-2*x)))
}

#calculate fitness
df.C7C12_rel_wide <- full_join(df.C7C12.t1,df.C7C12.t2) %>% 
  mutate(relvaf1 = vaf_t1/vaf_t1,
         relvaf2 = vaf_t2/vaf_t1)%>%
  mutate(dt=0.4166,
         sig.x = sqrt((vaf_t1*(1-vaf_t1))/depth_t1), #standard error for VAF1 (binominal distribution: alternative read is success)
         sig.y = sqrt((vaf_t2*(1-vaf_t2))/depth_t2), #standard error for VAF2 (binominal distribution)
         fitness = log(vaf_t2/vaf_t1*(1-2*vaf_t1)/(1-2*vaf_t2))/dt, # Calculates the log ratio of relative fitness changes, adjusted through the 1-2vaf term
         dfitness = 1/dt*sqrt((h(vaf_t1)*sig.x)^2+(h(vaf_t2)*sig.y)^2), #error in the fitness calculation
         dyn = ifelse((fitness-1.96*dfitness)>0,1,ifelse((fitness+1.96*dfitness)<0,-1,0)))
df.C7C12_rel <- df.C7C12_rel_wide%>%melt.data.frame(measure.vars = c("relvaf1","relvaf2")) #long format

df.C7C12_rel_wide <- na.omit(df.C7C12_rel_wide)
df.C7C12_rel <- na.omit(df.C7C12_rel) #NAs occur when the mut were not in both df.C7C12.t1 and df.C7C12.t2 (e.g. if MRD pos. in one tp)

#some statistics
table(df.C7C12_rel_wide$dyn)
table(df.C7C12_rel_wide%>%filter(Gene == "BAX")%>%.$dyn)
table(df.C7C12_rel_wide%>%filter(Gene == "U2AF1")%>%.$dyn)

median(df.C7C12_rel_wide$relvaf2)
median(df.C7C12_rel_wide%>%filter(Gene == "BAX")%>%.$relvaf2)
median(df.C7C12_rel_wide%>%filter(Gene == "U2AF1")%>%.$relvaf2)

mean(df.C7C12_rel_wide$relvaf2) #outliers!
mean(df.C7C12_rel_wide%>%filter(Gene == "BAX")%>%.$relvaf2)
mean(df.C7C12_rel_wide%>%filter(Gene == "U2AF1")%>%.$relvaf2)

quantile(df.C7C12_rel_wide$relvaf2, probs = c(0.05, 0.95))

median(df.C7C12_rel_wide$fitness)
median(df.C7C12_rel_wide%>%filter(Gene == "BAX")%>%.$fitness)
median(df.C7C12_rel_wide%>%filter(Gene == "U2AF1")%>%.$fitness)

##C12 to 24M----
df.serialC1224M %>%
  filter(Visite == "C12") %>% 
  mutate(vaf_t1=VAFC12,
         depth_t1=readDepth,
         vc_t1=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                depth_t1,vc_t1,vaf_t1,Arm)-> df.C1224M.t1

df.serialC1224M %>% 
  filter(Visite == "24M") %>%
  mutate(vaf_t2=VAF24M,
         depth_t2=readDepth,
         vc_t2=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                depth_t2,vc_t2,vaf_t2, Visite, Arm)-> df.C1224M.t2

#calculate fitness
df.C1224M_rel_wide <- full_join(df.C1224M.t1,df.C1224M.t2) %>% 
  mutate(relvaf1 = vaf_t1/vaf_t1,
         relvaf2 = vaf_t2/vaf_t1)%>%
  mutate(dt=2.0833,
         sig.x = sqrt((vaf_t1*(1-vaf_t1))/depth_t1), #standard error for VAF1 (binominal distribution: alternative read is success)
         sig.y = sqrt((vaf_t2*(1-vaf_t2))/depth_t2), #standard error for VAF2 (binominal distribution)
         fitness = log(vaf_t2/vaf_t1*(1-2*vaf_t1)/(1-2*vaf_t2))/dt, # Calculates the log ratio of relative fitness changes, adjusted through the 1-2vaf term
         dfitness = 1/dt*sqrt((h(vaf_t1)*sig.x)^2+(h(vaf_t2)*sig.y)^2), #error in the fitness calculation
         dyn = ifelse((fitness-1.96*dfitness)>0,1,ifelse((fitness+1.96*dfitness)<0,-1,0)))
df.C1224M_rel <- df.C1224M_rel_wide%>%melt.data.frame(measure.vars = c("relvaf1","relvaf2")) #long format

df.C1224M_rel_wide <- na.omit(df.C1224M_rel_wide)
df.C1224M_rel <- na.omit(df.C1224M_rel) #NAs occur when the mut were not in both df.C1224M.t1 and df.C1224M.t2 (e.g. if MRD pos. in one tp)

#some statistics
table(df.C1224M_rel_wide$dyn)
table(df.C1224M_rel_wide%>%filter(Gene == "BAX")%>%.$dyn)
table(df.C1224M_rel_wide%>%filter(Gene == "U2AF1")%>%.$dyn)

median(df.C1224M_rel_wide$relvaf2)
median(df.C1224M_rel_wide%>%filter(Gene == "BAX")%>%.$relvaf2)
median(df.C1224M_rel_wide%>%filter(Gene == "U2AF1")%>%.$relvaf2)

mean(df.C1224M_rel_wide$relvaf2)
mean(df.C1224M_rel_wide%>%filter(Gene == "BAX")%>%.$relvaf2)
mean(df.C1224M_rel_wide%>%filter(Gene == "U2AF1")%>%.$relvaf2)

quantile(df.C1224M_rel_wide$relvaf2, probs = c(0.05, 0.95))

median(df.C1224M_rel_wide$fitness)
median(df.C1224M_rel_wide%>%filter(Gene == "BAX")%>%.$fitness)
median(df.C1224M_rel_wide%>%filter(Gene == "U2AF1")%>%.$fitness)

##24M to 48M----
df.serial24M48M %>%
  filter(Visite == "24M") %>% 
  mutate(vaf_t1=VAF24M,
         depth_t1=readDepth,
         vc_t1=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                depth_t1,vc_t1,vaf_t1,Arm)-> df.24M48M.t1

df.serial24M48M %>% 
  filter(Visite == "48M") %>%
  mutate(vaf_t2=VAF48M,
         depth_t2=readDepth,
         vc_t2=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                depth_t2,vc_t2,vaf_t2, Visite, Arm)-> df.24M48M.t2

#calculate fitness
df.24M48M_rel_wide <- full_join(df.24M48M.t1,df.24M48M.t2) %>% 
  mutate(relvaf1 = vaf_t1/vaf_t1,
         relvaf2 = vaf_t2/vaf_t1)%>%
  mutate(dt=2,
         sig.x = sqrt((vaf_t1*(1-vaf_t1))/depth_t1), #standard error for VAF1 (binominal distribution: alternative read is success)
         sig.y = sqrt((vaf_t2*(1-vaf_t2))/depth_t2), #standard error for VAF2 (binominal distribution)
         fitness = log(vaf_t2/vaf_t1*(1-2*vaf_t1)/(1-2*vaf_t2))/dt, # Calculates the log ratio of relative fitness changes, adjusted through the 1-2vaf term
         dfitness = 1/dt*sqrt((h(vaf_t1)*sig.x)^2+(h(vaf_t2)*sig.y)^2), #error in the fitness calculation
         dyn = ifelse((fitness-1.96*dfitness)>0,1,ifelse((fitness+1.96*dfitness)<0,-1,0)))
df.24M48M_rel <- df.24M48M_rel_wide%>%melt.data.frame(measure.vars = c("relvaf1","relvaf2")) #long format

df.24M48M_rel_wide <- na.omit(df.24M48M_rel_wide)
df.24M48M_rel <- na.omit(df.24M48M_rel) #NAs occur when the mut were not in both df.24M48M.t1 and df.24M48M.t2 (e.g. if MRD pos. in one tp)

#some statistics
table(df.24M48M_rel_wide$dyn)
table(df.24M48M_rel_wide%>%filter(Gene == "BAX")%>%.$dyn)
table(df.24M48M_rel_wide%>%filter(Gene == "U2AF1")%>%.$dyn)

median(df.24M48M_rel_wide$relvaf2)
median(df.24M48M_rel_wide%>%filter(Gene == "BAX")%>%.$relvaf2)
median(df.24M48M_rel_wide%>%filter(Gene == "U2AF1")%>%.$relvaf2)

mean(df.24M48M_rel_wide$relvaf2)
mean(df.24M48M_rel_wide%>%filter(Gene == "BAX")%>%.$relvaf2)
mean(df.24M48M_rel_wide%>%filter(Gene == "U2AF1")%>%.$relvaf2)

quantile(df.24M48M_rel_wide$relvaf2, probs = c(0.05, 0.95))

median(df.24M48M_rel_wide$fitness)
median(df.24M48M_rel_wide%>%filter(Gene == "BAX")%>%.$fitness)
median(df.24M48M_rel_wide%>%filter(Gene == "U2AF1")%>%.$fitness)
