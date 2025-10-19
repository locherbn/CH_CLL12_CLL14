# ==============================================================================
# CLL14 clonal evolution script 
#
# Author: Benjamin Locher
#
# Description: clonal evolution incl. clonal fitness analyses in CLL14
#
# Input: CLL14 Longitudinal sequencing data and patient data
#
# Output: Figures, Tables, Statistics
# ==============================================================================
# Dependencies   #####
library(dplyr) 
library(ggplot2)
library(cowplot)
library(ggthemes)
library(ggpubr)
library(rstatix)
library(writexl)
library(tidyr)
library(base)
library(stringr)
library(reshape)
library(readxl)
library(reshape2)
library(forcats)

#  Load preprocessed sequencing and patient data ----
load('data/seqdata_filtered14.RData')
rm(df.somatic, df.snp, df.germline, df.val, df.syn) #additional data, not used here 

# Get CLL14 Patient ids, remove excluded pat.
source("src/ids.R")
pat <- readRDS("data/pat14.rds")
pat <- pat%>%filter(!is.na(mCH)) #remove excluded pat.

ids <- ids[ids$Patient.ID %in% pat$Patient.ID,]
ids <- ids[ids$Patient.ID.TP != "1402_2",] #remove mismatched sample

df.somatic.hotspots <- df.somatic.hotspots%>%filter(Patient.ID %in% pat$Patient.ID) #remove excluded pat.
df.somatic.plus <- df.somatic.plus%>%filter(Patient.ID %in% pat$Patient.ID) #remove excluded pat.

#load treatment arm
trt <- read.csv("data/PatientID_CLL14_C7D1_tx.csv", sep = ";")

#add trt info to ids
idstrt <- left_join(ids, trt, by = "Patient.ID")

#Functions and themes 
source("src/global_functions_themes.R")

#FIGURE: Evolution of BAX and U2AF1 mutations ----
#df.somatic.plus contains variants of all time points including longitudinal rescue (i.e. variants below 
#filtering threshold (e.g. if VAF <0.5%) in one time point but filtered in another time point)
df.somatic.plus$Patient.ID <- as.factor(df.somatic.plus$Patient.ID)

#BAX
df.somatic.plus%>%
  filter(Gene== "BAX")%>%
  select(-VAF0)%>% #VAF0 is Screening/C1D1. Exclude because VAF comparison is not meaningful because of presence of CLL bulk
  distinct(Patmut, .keep_all = TRUE)-> df.bax #distinct to remove multiplicates from variants filtered at >1 time point

df.plot1 <- df.bax %>% 
  gather(variable, value, VAF1:VAF3) #gather for easier plotting. VAF1:3 are VAFs from C7D1, 24MFU, 48MFU

df.plot1 %>% #create plot
  ggplot() + 
  geom_point(aes(x = variable, y = value,color=Arm,group=Patmut),size=1.5,na.rm=FALSE) + 
  geom_line(aes(x = variable, y = value,color=Arm,group=Patmut),linewidth=0.6,na.rm=FALSE) + 
  scale_y_continuous(limits = c(0,0.085),
                     labels = scales::percent) +
  labs(x="Timepoint",y="VAF",colour="Treatment Arm:") +
  ggtitle("BAX")+
  scale_color_manual(values = c("CLB" = "#ff800e", "VEN" = "#00315A"))+
  theme_minimal()+
  theme(axis.text.x=element_text(size = 12, color = "black"),
        axis.text.y=element_text(size = 12, color = "black"),
        axis.title.y = element_text(size = 14, vjust = 4, face = "bold" ),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        plot.title.position = "plot", 
        plot.title = element_text(hjust = 0.5, size =14, vjust = 4, face="bold"),
        plot.margin = margin(t = 20, l=15),
        legend.position = "bottom",
        legend.spacing.x = unit(0.5, "cm"),
        legend.key.size = unit(1.1, "cm"),
        panel.grid.major = element_line(linetype = "dotted", color = "grey60"),
        panel.grid.minor = element_line(linetype = "dotted", color = "grey60"),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12))+
  scale_x_discrete(labels = c(VAF1 = "C7D1", VAF2 = "2-FU", VAF3 = "4-FU"))-> p.serial.BAX

p.serial.BAX

#U2AF1
df.somatic.plus%>%
  filter(Gene== "U2AF1")%>%
  filter(!Patmut %in% c("1118_chr21_43104346_43104346_G_A","1182_chr21_43094692_43094692_C_T"))%>% #remove variants only found in timepoint 0 
  select(-VAF0)%>% #Exclude because VAF comparison is not meaningful because of presence of CLL bulk
  distinct(Patmut, .keep_all = TRUE)-> df.u2af1 #distinct to remove multiplicates from variants filtered at >1 time point

df.plot2 <- df.u2af1 %>%
  gather(variable, value, VAF1:VAF3)#gather for easier plotting. VAF1:3 are VAFs from C7D1, 24MFU, 48MFU

df.plot2 %>% #create plot
  ggplot() + 
  geom_point(aes(x = variable, y = value,color=Arm,group=Patmut),size=1.5,na.rm=FALSE) + 
  geom_line(aes(x = variable, y = value,color=Arm,group=Patmut),linewidth=0.6,na.rm=FALSE) + 
  scale_y_continuous(limits = c(0,0.085), labels = scales::percent) +
  labs(x="Timepoint",y="VAF",colour="Treatment Arm:") +
  ggtitle(paste0("U2AF1"))+
  scale_color_manual(values = c("CLB" = "#ff800e", "VEN" = "#00315A"))+
  theme_minimal()+
  theme(axis.text.x=element_text(size = 12, color = "black"),
        axis.text.y=element_text(size = 12, color = "black"),
        axis.title.y = element_text(size = 14, vjust = 4, face = "bold"),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        plot.title.position = "plot", 
        plot.title = element_text(hjust = 0.5, size =14, vjust = 4, face="bold"),
        plot.margin = margin(t = 20, l=15),
        legend.position = "bottom",
        legend.spacing.x = unit(0.5, "cm"),
        legend.key.size = unit(1.1, "cm"),
        panel.grid.major = element_line(linetype = "dotted", color = "grey60"),
        panel.grid.minor = element_line(linetype = "dotted", color = "grey60"),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12))+
  scale_x_discrete(labels = c(VAF1 = "C7D1", VAF2 = "2-FU", VAF3 = "4-FU"))-> p.serial.U2AF1

p.serial.U2AF1

#combine BAX and U2AF1 plots
ggarrange(p.serial.BAX, p.serial.U2AF1,
          ncol = 2, common.legend = TRUE,
          legend = "bottom") -> VAFline

png("output/figures/3D_lineplots_BAX_U2AF1.png",width=9, height=5,units="in",res=500)
VAFline
dev.off()

rm(df.bax, df.u2af1, df.plot1, df.plot2, p.serial.BAX, p.serial.U2AF1, VAFline)

#Serial Analysis (mCH, tCH): newly appearing and disappearing mutations at 24MFU and 48MFU ----
#get CLL gene classification, format
cllwes <- read_xlsx('data/CLLgenes_WES.xlsx') #CLL driver genes according to WES (Knisbacher, Robbe)
cllwes <- pivot_wider(cllwes, id_cols = Gene, names_from = Paper, values_from = Paper)
cllwes$Knisbacher <- !is.na(cllwes$Knisbacher)
cllwes$Robbe <- !is.na(cllwes$Robbe)
cllwes$cllwes <- cllwes$Knisbacher | cllwes$Robbe

#Gene classification
cllgenes <- cllwes$Gene
tchgenes <- c("BAX", "BCL2L1", "BAK1", "BCL2")
mchgenes <- mchgenes$Gene

#add MRD, serial VAF and info on hotspot to df.somatic.hotspots (complete somatic variant list (incl. hotspots) without longitudinal rescue)
df.mrd.vaf <- df.somatic.plus%>%
  dplyr::select(Patmut, VAF0, VAF1, VAF2, VAF3, MRDvalue1, MRDvalue2, MRDvalue3)%>%
  distinct()
df.somatic.hotspots <-  left_join(df.somatic.hotspots, df.mrd.vaf, by= "Patmut")
load('data/hotspots.RData')
df.somatic.hotspots <-  left_join(df.somatic.hotspots, mm_hotspots)
df.somatic.hotspots$hp <- df.somatic.hotspots$MM_hotspot | df.somatic.hotspots$ChipPub != "" #hp ist merged hotspot column
df.somatic.plus <-  left_join(df.somatic.plus, mm_hotspots) #also add hotspot info to df.somatic.plus
df.somatic.plus$hp <- df.somatic.plus$MM_hotspot | df.somatic.plus$ChipPub != "" #hp ist merged hotspot column
rm(df.mrd.vaf)

## CH mutations lost C7D1 to 24MFU ----
df.mut1 <- df.somatic.hotspots%>%filter(Visite=="C7D1")%>%filter(chclass %in% c("m-CH", "t-CH")) #df.mut1: df with filtered CH mutations at C7D1
mut1 <- df.mut1$Patmut #mut1: list of CH mutations at C7D1
  
df.somatic.plus%>%
  filter(Patmut %in% mut1)%>%
  filter(Timepoints_sum %in% c(3.0,3.5,6.0,6.5))%>% #Timepoints_sum: sums up available time points of each patient: 0.5 for Screening/C1D1, 1 for C7D1, 2 for 24MFU, 3 for 48MFU
  #e.g. if C7D1 and 48MFU available, Timepoints_sum is 1+3 = 4.0. All patients have C7D1 (=1) available. 
  #c(3.0,3.5,6.0,6.5) are all patients with at least C7D1 and 24MFU available
  distinct(Patmut, .keep_all = TRUE) -> mut_serial12 #CH mutations at C7D1 with 24MFU sample available

sum(!mut_serial12$VAF2 == 0) #number of C7D1 mutations detected at 24MFU (incl. rescued mutations)
sum(mut_serial12$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "24MONTHSFU")%>%.$Patmut)) #number of C7D1 mutations filtered at 24MFU (without rescued mutations)

##CH mutations lost C7D1 to 48MFU ----
df.somatic.plus%>%
  filter(Patmut %in% mut1)%>%
  filter(Timepoints_sum %in% c(4.0,4.5,6.0,6.5))%>%
  distinct(Patmut, .keep_all = TRUE) -> mut_serial13 #CH mutations at C7D1 with 48MFU sample available

sum(!mut_serial13$VAF3 == 0) #number of C7D1 mutations detected at 48MFU (incl. rescued mutations)
sum(mut_serial13$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "48MONTHSFU")%>%.$Patmut)) #number of C7D1 mutations filtered at 48MFU (without rescued mutations)

##new CH mutations at 24MFU ----
df.mut2 <- df.somatic.hotspots%>%
  filter(Visite=="24MONTHSFU")%>%
  filter(Gene %in% c(mchgenes, tchgenes))%>%
  filter(!Gene %in% cllgenes | 1.15*MRDvalue2 < VAF2) #df.mut2: df with filtered CH mutations at 24MFU (mutations in CH/CLL overlap genes in MRD pos. samples excluded)
mut2 <- df.mut2$Patmut #mut2: list of CH mutations at 24MFU

sum(df.mut2$VAF1 == 0) #number of 24MFU mutations not detected at all at C7D1 (incl. rescued mutations)
df.mut2%>%filter(VAF1 ==0)%>%select(Patient.ID)%>%unique()%>%nrow() #number of patients with 24MFU mutations not detected at all at C7D1
sum(!mut2 %in% (df.somatic.hotspots%>%filter(Visite == "C7D1")%>%.$Patmut)) #number of 24MFU mutations not filtered at C7D1 (without rescued mutations)
df.mut2%>%filter(!Patmut %in% (df.somatic.hotspots%>%filter(Visite == "C7D1")%>%.$Patmut))%>%select(Patient.ID)%>%unique()%>%nrow()#number of patients with 24MFU mutations not filtered at C7D1

#add C7D1 detection level to df.mut2
df.mut2$filteredC7D1 <- df.mut2$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "C7D1")%>%.$Patmut)
df.mut2$C7D1_level <- ifelse(df.mut2$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "C7D1")%>%.$Patmut), "filtered",
                             ifelse(df.mut2$VAF1 != 0, "called", "not detected"))
table(df.mut2$C7D1_level)

##CH mutations lost 24MFU to 48MFU ----
df.mut2%>%
  filter(Timepoints_sum %in% c(6.0,6.5))-> mut_serial23

sum(!mut_serial23$VAF3 == 0) #number of 24MFU mutations detected at 48MFU (incl. rescued mutations)
sum(mut_serial23$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "48MONTHSFU")%>%.$Patmut)) #number of 24MFU mutations filtered at 48MFU (without rescued mutations)

##new CH mutations at 48MFU (compared to C7D1) ----
df.mut3 <- df.somatic.hotspots%>%
  filter(Visite=="48MONTHSFU")%>%
  filter(Gene %in% c(mchgenes, tchgenes))%>%
  filter(!Gene %in% cllgenes | 1.15*MRDvalue3 <VAF3) #df.mut3: df with filtered CH mutations at 48MFU (mutations in CH/CLL overlap genes in MRD pos. samples excluded)
mut3 <- df.mut3$Patmut #mut3: list of CH mutations at 48MFU

sum(df.mut3$VAF1 == 0) #number of 48MFU mutations not detected at all at C7D1 (incl. rescued mutations)
sum(!mut3 %in% (df.somatic.hotspots%>%filter(Visite == "C7D1")%>%.$Patmut))  #number of 48MFU mutations not filtered at C7D1 (without rescued mutations)

#add C7D1 detection level to df.mut3
df.mut3$filteredC7D1 <- df.mut3$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "C7D1")%>%.$Patmut)
df.mut3$C7D1_level <- ifelse(df.mut3$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "C7D1")%>%.$Patmut), "filtered",
                             ifelse(df.mut3$VAF1 != 0, "called", "not detected"))
table(df.mut3$C7D1_level)

##new CH mutations at 48MFU (compared to 24MFU) ----
df.mut3_2 <- df.mut3%>%filter(Timepoints_sum %in% c(6.0,6.5)) #df.mut3_2: df with filtered CH mutations at 48MFU with 24MFU sample available
mut3_2 <- df.mut3_2$Patmut #mut3: list of CH mutations at 48MFU with 24MFU sample available

sum(df.mut3_2$VAF2 == 0) #number of 48MFU mutations not detected at all at 24MFU (incl. rescued mutations)
df.mut3_2%>%filter(VAF2 ==0)%>%select(Patient.ID)%>%unique()%>%nrow() #number of patients with 48MFU mutations not detected at all at 24MFU
sum(!mut3_2 %in% (df.somatic.hotspots%>%filter(Visite == "24MONTHSFU")%>%.$Patmut)) #number of 48MFU mutations not filtered at 24MFU (without rescued mutations)
df.mut3_2%>%filter(!Patmut %in% (df.somatic.hotspots%>%filter(Visite == "24MONTHSFU")%>%.$Patmut))%>%select(Patient.ID)%>%unique()%>%nrow()#number of patients with 48MFU mutations not filtered at 24MFU

#add 24MFU detection level to df.mut3_2
df.mut3_2$filtered24MFU <- df.mut3_2$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "24MONTHSFU")%>%.$Patmut)
df.mut3_2$FU2_level <- ifelse(df.mut3_2$Patmut %in% (df.somatic.hotspots%>%filter(Visite == "24MONTHSFU")%>%.$Patmut), "filtered",
                             ifelse(df.mut3_2$VAF2 != 0, "called", "not detected"))
table(df.mut3_2$FU2_level)

##FIGURE: New mutations at 24MFU and 48MFU ----
#Create data frame with new mutation counts
counts1 <- table(df.mut2$C7D1_level) #new mutations C7D1 => 24MFU (=2-FU)
counts2 <- table(df.mut3$C7D1_level) #new mutations C7D1 => 48MFU (=4-FU)
counts3 <- table(df.mut3_2$FU2_level) #new mutations 24MFU (=2-FU)=> 48MFU (=4-FU)

combined_df <- rbind(
  as.data.frame(counts1) %>%
    mutate(Percentage = Freq / sum(Freq) * 100,
           Dataset = "C7D1 → 2-FU"),
  as.data.frame(counts2) %>%
    mutate(Percentage = Freq / sum(Freq) * 100,
           Dataset = "C7D1 → 4-FU"),
  as.data.frame(counts3) %>%
    mutate(Percentage = Freq / sum(Freq) * 100,
           Dataset = "2-FU → 4-FU")
) %>%
  dplyr::rename(Category = Var1, Count = Freq) %>%
  select(-Count) 
combined_df$Dataset <- factor(combined_df$Dataset, #level
                              levels = c("C7D1 → 2-FU", "C7D1 → 4-FU", "2-FU → 4-FU"))
combined_df$Category <- factor(combined_df$Category, #level
                              levels = c("filtered", "called", "not detected"))
#create plot (C7D1=>2FU and 2FU=>4FU only)
library(scales)
ggplot(combined_df%>%filter(Dataset != "C7D1 → 4-FU"), aes(x = Dataset, y = Percentage, fill = Category)) +
  geom_col(color = "black") +  
  scale_fill_manual(values = c("filtered" = "#00315A", "called" = "#ff800e",
                               "not detected" = "#c85200"),
                    labels = c("Preexisting", "Emerging", "New")) +
  labs(title = "",
       x = "",
       y = "Percentage of Mutations",
       fill = "") + 
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 13),
    legend.position = "bottom",  
    legend.text = element_text(size = 11),
    legend.title = element_text(size = 13),
    plot.margin = margin(t = 20, l = 15, b = 15, r = 15),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.ticks.x = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks.y = element_line(color = "black")
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA),
                     labels = percent_format(scale = 1)) ->p

png("output/figures/3A_new_CH_variants_2.png",width=3.8, height=5,units="in",res=500)
p
dev.off()

rm(df.mut1, df.mut2, df.mut3, df.mut3_2, mut1, mut2, mut3, mut3_2, p, combined_df, mut_serial12, mut_serial13, mut_serial23, 
   counts1, counts2, counts3)

#Clonal fitness analysis (according to Robertson et al. 2022, Arends et al 2023, Arends et al 2024) ----
##Preprocessing ----
ch_genes <- c(mchgenes, tchgenes)

#Create df.serial
df.somatic.plus%>%
  filter(Timepoints_sum>1.5)%>%  #remove patients with Screening/C1D1 and/or C7D1 samples only (=> no serial analysis for clonal fitness possible)
  filter(Timepoint != 0.5)%>% #remove because Screening/C1D1 VAF is not meaningful in presence of CLL bulk
  filter(Gene %in% ch_genes)%>%
  filter(Patient.ID %in% pat$Patient.ID)-> df.serial #df.serial contains all serial CH mutations (CLL mutations in overlap genes will be removed via MRD below.)

df.serial%>%
  select(!AF_raw:AF_sas)%>%
  select(!cosmic92_coding:nci60)%>%
  select(!valVAF)%>%
  select(!cVAF:gcVAF)%>%
  select(!cVAF1:MRDvalue3) -> df.serial

#Patmut.serial: serial mutations in each patient
df.serial%>%
  .$Patmut -> Patmut.serial

#Some mutations are only called in one timepoint and were beneath the variant calling threshold of 0.001 VAF in the other. 
#Here we include them and set their VAF to the detection threshold in order to under- rather than overestimate VAF changes.
#Problem: Sequencing depth of these is not known. Depth has influence on error calculation further down, but changes are minimal.
#In order to estimate conservatively, we set the depth to 10. percentile of depth in df.somatic.plus.
#Other parameters (e.g. T2) are taken over from other time points, but they do not influence this analysis.

#Variants filtered in C7D1 or 48MFU but not called in 24MFU (i.e. VAF2 = 0)
df.somatic.plus %>%
  filter(Patmut %in% Patmut.serial) %>%
  group_by(Patmut) %>%
  mutate(n.serial = n())%>% #times a mutation was filtered
  data.frame%>%
  filter((Visite == "C7D1" & VAF2 == 0) |
           Visite == "48MONTHSFU" & VAF2 == 0)%>%
  mutate(Visite = "24MONTHFU",
         MRDvalue = MRDvalue2,
         readDepth = quantile(df.somatic.hotspots$readDepth, probs = 0.1, na.rm= TRUE))%>% #set depth to 10. percentile of depth in df.somatic.plus
  dplyr::select(-n.serial)%>%
  distinct(Patmut, .keep_all = TRUE)-> df.missing24

#Variants filtered in C7D1 or 24MFU but not called in 48MFU (i.e. VAF3 = 0)
df.somatic.plus %>%
  filter(Patmut %in% Patmut.serial) %>%
  group_by(Patmut) %>%
  mutate(n.serial = n())%>% #times a mutation was filtered
  data.frame%>%
  filter((Visite == "C7D1" & VAF3 == 0) |
           Visite == "24MONTHSFU" & VAF3 == 0)%>%
  mutate(Visite = "48MONTHFU",
         MRDvalue = MRDvalue3,
         readDepth = quantile(df.somatic.hotspots$readDepth, probs = 0.1, na.rm= TRUE))%>% #set depth to 10. percentile of depth in df.somatic.plus
  dplyr::select(-n.serial) %>%
  distinct(Patmut, .keep_all = TRUE)-> df.missing48

#Variants filtered in 24MFU or 48MFU but not called in C7D1 (i.e. VAF1 = 0)
df.somatic.plus %>%
  filter(Patmut %in% Patmut.serial) %>%
  group_by(Patmut) %>%
  mutate(n.serial = n())%>%
  data.frame%>%
  filter((Visite == "24MONTHSFU" & VAF1 == 0) |
           Visite == "48MONTHSFU" & VAF1 == 0)%>%
  mutate(Visite = "C7D1",
         MRDvalue = MRDvalue1,
         readDepth = quantile(df.somatic.hotspots$readDepth, probs = 0.1, na.rm= TRUE))%>% #set depth to 10. percentile of depth in df.somatic.plus
  dplyr::select(-n.serial) %>%
  distinct(Patmut, .keep_all = TRUE)-> df.missingC7

#Combine data frames of not called variants of different time points
df.missing <- full_join(df.missing24,df.missing48)%>%
  full_join(., df.missingC7)%>%
  select(!AF_raw:AF_sas)%>%
  select(!cosmic92_coding:nci60)%>%
  select(!valVAF)%>%
  select(!cVAF:gcVAF)%>%
  select(!cVAF1:MRDvalue3)

#Add missing time points to df.serial with modified sequencing depth
df.serial <- full_join(df.serial,df.missing) 

rm(df.missing24,df.missing48, df.missingC7)

## set VAF=0 (=below variant calling threshold) to variant calling threshold in order to estimate VAF changes conservatively
#get detection limit = variant calling threshold
detlimit <- min(c(subset(df.serial$VAF0,df.serial$VAF0!=0),
                  subset(df.serial$VAF1,df.serial$VAF1!=0),
                  subset(df.serial$VAF2,df.serial$VAF2!=0),
                  subset(df.serial$VAF3,df.serial$VAF3!=0)))

df.serial$VAF0[df.serial$VAF0 == 0] <- detlimit
df.serial$VAF1[df.serial$VAF1 == 0] <- detlimit
df.serial$VAF2[df.serial$VAF2 == 0] <- detlimit
df.serial$VAF3[df.serial$VAF3 == 0] <- detlimit

## Assign serial data frames for clonal fitness analysis
# df.serial24: serial mutations with timepoints C7D1 and 24MFU
df.serial%>%
  filter(Timepoints_sum == 3 | Timepoints_sum == 3.5 |Timepoints_sum == 6 | 
           Timepoints_sum == 6.5) %>% 
  filter(MRDvalue < 0.01) -> df.serial24 #remove if MRD >1% (=> potential CLL variant in CH/CLL overlap genes)

# df.serial48: serial mutations with timepoints C7D1 and 48MFU
df.serial%>%
  filter(Timepoints_sum == 4 | Timepoints_sum == 4.5 |Timepoints_sum == 6 | 
           Timepoints_sum == 6.5) %>% 
  filter(MRDvalue < 0.01) -> df.serial48 #remove if MRD >1%

# df.serial.all: serial mutations with timepoints C7D1, 24MFU and 48MFU
df.serial%>%
  filter(Timepoints_sum == 6 | Timepoints_sum == 6.5) %>% 
  filter(MRDvalue < 0.01) -> df.serial.all #remove if MRD >1%

#df.serial.comb: all serial mutations regardless of timepoints
df.serial%>%
  filter(MRDvalue < 0.01) -> df.serial.comb #remove if MRD >1%

##C7D1 to 24MFU ----

#data frame nomenclature: df.[analysis interval].[time point in analysis interval]
#e.g.: df.FU24C7.t1 = Variants of t1 = C7D1 in the FU24C7 analysis (C7D1 => 24MFU)

df.serial24 %>%
  filter(Visite == "C7D1") %>% 
  mutate(vaf_t1=VAF1,
         depth_t1=readDepth, #read depth
         vc_t1=TR2) %>% #TR2 = "tumor reads" = ch variant reads
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                depth_t1,vc_t1,vaf_t1,Arm)-> df.FU24C7.t1

df.serial24 %>% 
  filter(Visite == "24MONTHSFU") %>%
  mutate(vaf_t2=VAF2,
         depth_t2=readDepth,
         vc_t2=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                depth_t2,vc_t2,vaf_t2, Timepoint, Arm)-> df.FU24C7.t2

#function to calculate fitness error
h <- function(x){
  return(1/x +(2/(1-2*x)))
}

#calculate fitness
df.24FU_rel_wide <- full_join(df.FU24C7.t1,df.FU24C7.t2) %>% #joined data frame
  mutate(relvaf1 = vaf_t1/vaf_t1, #(=1)
         relvaf2 = vaf_t2/vaf_t1)%>% #relative VAF compared to vaf_t1
  mutate(dt=2.5, #2.5 years interval
         sig.x = sqrt((vaf_t1*(1-vaf_t1))/depth_t1), #standard error for VAF1 (binominal distribution: alternative read is success)
         sig.y = sqrt((vaf_t2*(1-vaf_t2))/depth_t2), #standard error for VAF2 (binominal distribution)
         fitness = log(vaf_t2/vaf_t1*(1-2*vaf_t1)/(1-2*vaf_t2))/dt, # Calculates the log ratio of relative fitness changes, adjusted through the 1-2vaf term
         dfitness = 1/dt*sqrt((h(vaf_t1)*sig.x)^2+(h(vaf_t2)*sig.y)^2), #error in the fitness calculation
         dyn = ifelse((fitness-1.96*dfitness)>0,1,ifelse((fitness+1.96*dfitness)<0,-1,0))) # clonal dynamics (-1 = decreasing, 0=stable, 1 = increasing)
df.24FU_rel <- df.24FU_rel_wide%>%melt.data.frame(measure.vars = c("relvaf1","relvaf2")) #long format

df.24FU_rel_wide <- na.omit(df.24FU_rel_wide)
df.24FU_rel <- na.omit(df.24FU_rel) #NAs occur if the mutation is not in both df.FU24C7.t1 and df.FU24C7.t2 (e.g. if MRD pos. in one time point) => exclude

### statistics ----
#clonal dynamics (dyn)
table(df.24FU_rel_wide$dyn)
table(df.24FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn)
table(df.24FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn)

clb_table24 <- table(df.24FU_rel_wide %>% filter(Arm == "CLB") %>% pull(dyn)%>%factor(levels = c(-1,0,1)))
ven_table24 <- table(df.24FU_rel_wide %>% filter(Arm == "VEN") %>% pull(dyn)%>%factor(levels = c(-1,0,1)))
contingency_table24 <- cbind(clb_table24, ven_table24) #table for clonal dynamics
colnames(contingency_table24) <- c("CLB", "VEN")
fisher_test_result24 <- fisher.test(contingency_table24) #2x3 Fisher's exact test
print(fisher_test_result24)

#relative VAF changes
median(df.24FU_rel_wide$relvaf2)
median(df.24FU_rel_wide%>%filter(Arm == "CLB")%>%.$relvaf2)
median(df.24FU_rel_wide%>%filter(Arm == "VEN")%>%.$relvaf2)

clb_relvaf2_24 <- df.24FU_rel_wide %>% filter(Arm == "CLB") %>% pull(relvaf2)
ven_relvaf2_24 <- df.24FU_rel_wide %>% filter(Arm == "VEN") %>% pull(relvaf2)
wilcox_test_result_24 <- wilcox.test(clb_relvaf2_24, ven_relvaf2_24, alternative = "two.sided") #Wilcoxon rank sum test for VAF changes between Clb and Ven arm
print(wilcox_test_result_24)

quantile(df.24FU_rel_wide$relvaf2, probs = c(0.05, 0.95))

#clonal fitness
median(df.24FU_rel_wide$fitness)
median(df.24FU_rel_wide%>%filter(Arm == "CLB")%>%.$fitness)
median(df.24FU_rel_wide%>%filter(Arm == "VEN")%>%.$fitness)

clb_relvaf2_24_fit <- df.24FU_rel_wide %>% filter(Arm == "CLB") %>% pull(fitness)
ven_relvaf2_24_fit <- df.24FU_rel_wide %>% filter(Arm == "VEN") %>% pull(fitness)
wilcox_test_result_24_fit <- wilcox.test(clb_relvaf2_24_fit, ven_relvaf2_24_fit, alternative = "two.sided") #Wilcoxon rank sum test for clonal fitness between Clb and Ven arm
print(wilcox_test_result_24_fit)

###FIGURE: Violin plot clonal fitness C7D1 => 24MFU, DTA and U2AF1 (with testing) ----
df.plot <- df.24FU_rel %>% #data frame for plot
  filter(variable == "relvaf2") %>%
  group_by(Gene) %>%
  mutate(medfit = median(fitness)) %>% #median fitness by gene
  mutate(n.gene = n()) %>%
  ungroup() %>% 
  mutate(label = paste("n = ", n.gene, sep = "")) %>%
  filter(Gene %in% c("DNMT3A", "TET2", "ASXL1", "U2AF1")) %>%
  mutate(genegroup = ifelse(Gene %in% c("DNMT3A", "TET2", "ASXL1"), "DTA", "splicing")) #group according to DTA vs. splicing

p_values <- df.plot %>% #p-values from Wilcoxon rank sum test
  wilcox_test(fitness ~ Gene) %>%
  adjust_pvalue(method = "BH") %>% #Benjamini-Hochberg correction for multiple testing
  add_significance()%>%
  filter(group2 == "U2AF1")%>%
  arrange(factor(group1, levels = rev(c("DNMT3A", "TET2", "ASXL1"))))

#plot parameters
max_y <- max(df.plot$fitness, na.rm = TRUE) 
num_comparisons <- nrow(p_values)
step <- 0.5
p_values <- p_values %>%
  mutate(y.position = seq(max_y + 1, max_y + 1 + step * (num_comparisons - 1), by = step)) %>%
  mutate(label = paste0("q = ", signif(p.adj, 3))) 

#create plot
p.fitness_violin.DTA <- ggplot(df.plot, aes(x = reorder(Gene, medfit), y = fitness, fill = as.factor(genegroup))) +
  geom_violin(trim = FALSE, bw = 0.2, width = 0.8) +
  geom_point(aes(color = as.factor(genegroup)), size = 1) +
  labs(title = "", x = "", y = "Clonal Fitness") +
  scale_y_continuous(limits = c(-2, 4), breaks = c(-2, -1, 0, 1, 2, 3, 4), expand = c(0, 0)) +
  scale_fill_manual(values = c("#00315A", "#ff800e"), labels = c("DTA", "splicing")) +
  scale_color_manual(values = c("grey", "black"), labels = c("DTA", "splicing")) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.7, color = "black") +
  theme_classic() +
  stat_pvalue_manual(p_values, label = "label", y.position = p_values$y.position, inherit.aes = FALSE)+
  theme(
    legend.position = "none",
    plot.margin = margin(t = 20, l = 20, b = 15),
    axis.text.x = element_text(face = "italic", color = "black", size = 12),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.title.x = element_blank(),
    plot.title = element_text(hjust = 0, face = "plain"),
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank()
  )
p.fitness_violin.DTA

png("output/figures/3C_violin_clonalfitness_DTA_test.png",width=6, height=5,units="in",res=500)
p.fitness_violin.DTA
dev.off()

###FIGURE Alternative: Violin plot clonal fitness C7D1 => 24MFU, all genes, DTA and U2AF1 (with testing) ----
#take df.plot and p_values from above (testing only genes against each other)
df.all <- df.24FU_rel %>%
  filter(variable == "relvaf2") %>%
  mutate(Gene = "All") %>%
  group_by(Gene) %>%
  mutate(
    medfit  = median(fitness),
    n.gene  = n(),
    label   = paste0("n = ", n.gene),
    genegroup = "All"
  ) %>%
  ungroup()

df.plot.extended <- bind_rows(df.plot, df.all)

gene.levels <- c("All", "DNMT3A", "TET2", "ASXL1", "U2AF1")
df.plot.extended$Gene <- factor(df.plot.extended$Gene, levels = gene.levels)

gene.labels <- c(
  All     = "plain('All Genes')",
  DNMT3A  = "italic('DNMT3A')",
  TET2    = "italic('TET2')",
  ASXL1   = "italic('ASXL1')",
  U2AF1   = "italic('U2AF1')"
)

p.fitness_violin.all <- ggplot(df.plot.extended,
                               aes(x = Gene, y = fitness,
                                   fill = genegroup, colour = genegroup)) +
  geom_violin(trim = FALSE, bw = 0.2, width = 0.8) +
  geom_point(size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.7) +
  labs(y = "Clonal Fitness", x = "") +
  scale_y_continuous(limits = c(-2, 4),
                     breaks  = seq(-2, 4, 1),
                     expand  = c(0, 0)) +
  scale_fill_manual(values = c(DTA = "#00315A",
                               splicing = "#ff800e",
                               All = "grey80")) +
  scale_color_manual(values = c(DTA = "grey40",
                                splicing = "black",
                                All = "black")) +
  scale_x_discrete(
    labels = function(x) parse(text = gene.labels[x])
  )+ 
  stat_pvalue_manual(p_values,
                     label      = "label",
                     y.position = p_values$y.position,
                     inherit.aes = FALSE) +
  theme_classic() +
  theme(legend.position = "none",
        axis.text.x  = element_text(size = 12), 
        axis.title.x = element_blank()
  )

p.fitness_violin.all

png("output/figures/3C_violin_clonalfitness_allgenes_test.png",width=7, height=5,units="in",res=500)
p.fitness_violin.all
dev.off()

library(svglite)
ggsave("output/figures/3C_violin_clonalfitness_allgenes_test.svg",
       plot   = p.fitness_violin.all,
       width  = 6, height = 5, units = "in")

#patients included in C7D1 => 24MFU clonal fitness analysis
cfpat12 <- unique(df.24FU_rel$Patient.ID)

#clonal behaviour per patient
clonalpat12 <- df.24FU_rel_wide %>%
  group_by(Patient.ID) %>%
  summarise(
    dyn_neg = any(dyn == -1),
    dyn_stable = any(dyn == 0),
    dyn_pos = any(dyn == 1),
    dyn_summary = paste(sort(unique(dyn)), collapse = ", "),
    mean_fitness = mean(fitness, na.rm = TRUE),
    .groups = "drop"
  )

##C7D1 to 48MFU----
#analogous to C7D1 to 24MFU
df.serial48 %>%
  filter(Visite == "C7D1") %>%
  mutate(vaf_t1=VAF1,
         depth_t1=readDepth,
         vc_t1=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,depth_t1,vc_t1,vaf_t1, Arm)-> df.FU48C7.t1

df.serial48 %>% 
  filter(Visite == "48MONTHSFU") %>%
  mutate(vaf_t2=VAF2,
         depth_t2=readDepth,
         vc_t2=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,depth_t2,vc_t2,vaf_t2, Timepoint, Arm)-> df.FU48C7.t2

#calculate fitness
df.48FU_rel_wide <- full_join(df.FU48C7.t1,df.FU48C7.t2) %>% #joined data frame
  mutate(relvaf1 = vaf_t1/vaf_t1, #(=1)
         relvaf2 = vaf_t2/vaf_t1)%>% #relative VAF compared to t1
  mutate(dt=4.5, #4.5 years interval
         sig.x = sqrt((vaf_t1*(1-vaf_t1))/depth_t1), #standard error for VAF1 (binominal distribution: alternative read is success)
         sig.y = sqrt((vaf_t2*(1-vaf_t2))/depth_t2), #standard error for VAF2 (binominal distribution)
         fitness = log(vaf_t2/vaf_t1*(1-2*vaf_t1)/(1-2*vaf_t2))/dt, # Calculates the log ratio of relative fitness changes, adjusted through the 1-2vaf term
         dfitness = 1/dt*sqrt((h(vaf_t1)*sig.x)^2+(h(vaf_t2)*sig.y)^2), #error in the fitness calculation
         dyn = ifelse((fitness-1.96*dfitness)>0,1,ifelse((fitness+1.96*dfitness)<0,-1,0))) # clonal dynamics (-1 = decreasing, 0=stable, 1 = increasing)
df.48FU_rel <- df.48FU_rel_wide%>%melt.data.frame(measure.vars = c("relvaf1","relvaf2")) #long format

df.48FU_rel_wide <- na.omit(df.48FU_rel_wide)
df.48FU_rel <- na.omit(df.48FU_rel) #NAs occur if the mutation is not in both df (e.g. if MRD pos. in one time point) => exclude

##some statistics
#clonal dynamics (dyn)
table(df.48FU_rel_wide$dyn)
table(df.48FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn)
table(df.48FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn)

clb_table48 <- table(df.48FU_rel_wide %>% filter(Arm == "CLB") %>% pull(dyn)%>%factor(levels = c(-1,0,1)))
ven_table48 <- table(df.48FU_rel_wide %>% filter(Arm == "VEN") %>% pull(dyn)%>%factor(levels = c(-1,0,1)))
contingency_table48 <- cbind(clb_table48, ven_table48) #table for clonal dynamics
colnames(contingency_table48) <- c("CLB", "VEN")
fisher_test_result48 <- fisher.test(contingency_table48) #2x3 Fisher's exact test
print(fisher_test_result48)

#relative VAF changes
median(df.48FU_rel_wide$relvaf2)
median(df.48FU_rel_wide%>%filter(Arm == "CLB")%>%.$relvaf2)
median(df.48FU_rel_wide%>%filter(Arm == "VEN")%>%.$relvaf2)

clb_relvaf2_48 <- df.48FU_rel_wide %>% filter(Arm == "CLB") %>% pull(relvaf2)
ven_relvaf2_48 <- df.48FU_rel_wide %>% filter(Arm == "VEN") %>% pull(relvaf2)
wilcox_test_result_48 <- wilcox.test(clb_relvaf2_48, ven_relvaf2_48, alternative = "two.sided") #Wilcoxon rank sum test for VAF changes between Clb and Ven arm
print(wilcox_test_result_48)

quantile(df.48FU_rel_wide$relvaf2, probs = c(0.05, 0.95))

#clonal fitness
median(df.48FU_rel_wide$fitness)
median(df.48FU_rel_wide%>%filter(Arm == "CLB")%>%.$fitness)
median(df.48FU_rel_wide%>%filter(Arm == "VEN")%>%.$fitness)

clb_relvaf2_48_fit <- df.48FU_rel_wide %>% filter(Arm == "CLB") %>% pull(fitness)
ven_relvaf2_48_fit <- df.48FU_rel_wide %>% filter(Arm == "VEN") %>% pull(fitness)
wilcox_test_result_48_fit <- wilcox.test(clb_relvaf2_48_fit, ven_relvaf2_48_fit, alternative = "two.sided") #Wilcoxon rank sum test for clonal fitness between Clb and Ven arm
print(wilcox_test_result_48_fit)

#patients included in C7D1 => 48MFU clonal fitness analysis
cfpat13 <- unique(df.48FU_rel$Patient.ID)

#clonal behaviour per patient
clonalpat13 <- df.48FU_rel_wide %>%
  group_by(Patient.ID) %>%
  summarise(
    dyn_neg = any(dyn == -1),
    dyn_stable = any(dyn == 0),
    dyn_pos = any(dyn == 1),
    dyn_summary = paste(sort(unique(dyn)), collapse = ", "),
    mean_fitness = mean(fitness, na.rm = TRUE),
    .groups = "drop"
  )

##24MFU to 48MFU----
#analogous to C7D1 to 24MFU
df.serial.all %>% #24MFU to 48MFU is only available in samples with all timepoints
  filter(Visite == "24MONTHSFU") %>%
  mutate(vaf_t1=VAF2,
         depth_t1=readDepth,
         vc_t1=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,depth_t1,vc_t1,vaf_t1, Arm)-> df.FU4824.t1

df.serial.all %>% 
  filter(Visite == "48MONTHSFU") %>%
  mutate(vaf_t2=VAF3,
         depth_t2=readDepth,
         vc_t2=TR2) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,depth_t2,vc_t2,vaf_t2, Timepoint, Arm)-> df.FU4824.t2

#calculate fitness
df.4824FU_rel_wide <- full_join(df.FU4824.t1,df.FU4824.t2) %>% #joined data frame
  mutate(relvaf1 = vaf_t1/vaf_t1, #(=1)
         relvaf2 = vaf_t2/vaf_t1)%>% #relative VAF compared to t1
  mutate(dt=2,#2 years interval
         sig.x = sqrt((vaf_t1*(1-vaf_t1))/depth_t1), #standard error for VAF1 (binominal distribution: alternative read is success)
         sig.y = sqrt((vaf_t2*(1-vaf_t2))/depth_t2), #standard error for VAF2 (binominal distribution)
         fitness = log(vaf_t2/vaf_t1*(1-2*vaf_t1)/(1-2*vaf_t2))/dt, # Calculates the log ratio of relative fitness changes, adjusted through the 1-2vaf term
         dfitness = 1/dt*sqrt((h(vaf_t1)*sig.x)^2+(h(vaf_t2)*sig.y)^2), #error in the fitness calculation
         dyn = ifelse((fitness-1.96*dfitness)>0,1,ifelse((fitness+1.96*dfitness)<0,-1,0))) #clonal dynamics (-1 = decreasing, 0=stable, 1 = increasing)
df.4824FU_rel <- df.4824FU_rel_wide%>%melt.data.frame(measure.vars = c("relvaf1","relvaf2"))#long format

df.4824FU_rel_wide <- na.omit(df.4824FU_rel_wide)
df.4824FU_rel <- na.omit(df.4824FU_rel) #NAs occur if the mutation is not in both df (e.g. if MRD pos. in one time point) => exclude
  
#some statistics
#clonal dynamics (dyn)
table(df.4824FU_rel_wide$dyn)
table(df.4824FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn)
table(df.4824FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn)

clb_table4824 <- table(df.4824FU_rel_wide %>% filter(Arm == "CLB") %>% pull(dyn))
ven_table4824 <- table(df.4824FU_rel_wide %>% filter(Arm == "VEN") %>% pull(dyn))
contingency_table4824 <- cbind(clb_table4824, ven_table4824) #table for clonal dynamics
colnames(contingency_table4824) <- c("CLB", "VEN")
fisher_test_result4824 <- fisher.test(contingency_table4824) #2x3 Fisher's exact test
print(fisher_test_result4824)

#relative VAF changes
median(df.4824FU_rel_wide$relvaf2)
median(df.4824FU_rel_wide%>%filter(Arm == "CLB")%>%.$relvaf2)
median(df.4824FU_rel_wide%>%filter(Arm == "VEN")%>%.$relvaf2)

clb_relvaf2_4824 <- df.4824FU_rel_wide %>%filter(Arm == "CLB") %>%pull(relvaf2)
ven_relvaf2_4824 <- df.4824FU_rel_wide %>%filter(Arm == "VEN") %>%pull(relvaf2)
wilcox_test_result_4824 <- wilcox.test(clb_relvaf2_4824, ven_relvaf2_4824, alternative = "two.sided") #Wilcoxon rank sum test for VAF changes between Clb and Ven arm
print(wilcox_test_result_4824)

quantile(df.4824FU_rel_wide$relvaf2, probs = c(0.05, 0.95))

#clonal fitness
median(df.4824FU_rel_wide$fitness)
median(df.4824FU_rel_wide%>%filter(Arm == "CLB")%>%.$fitness)
median(df.4824FU_rel_wide%>%filter(Arm == "VEN")%>%.$fitness)

clb_relvaf2_4824_fit <- df.4824FU_rel_wide %>%filter(Arm == "CLB") %>%pull(fitness)
ven_relvaf2_4824_fit <- df.4824FU_rel_wide %>%filter(Arm == "VEN") %>%pull(fitness)
wilcox_test_result_4824_fit <- wilcox.test(clb_relvaf2_4824_fit, ven_relvaf2_4824_fit, alternative = "two.sided") #Wilcoxon rank sum test for clonal fitness between Clb and Ven arm
print(wilcox_test_result_4824_fit)

#patients included in 24MFU => 48MFU clonal fitness analysis
cfpat23 <- unique(df.4824FU_rel$Patient.ID)
save(cfpat12, cfpat13, cfpat23, file = "Data/cfpat.RData")

#clonal behaviour per patient
clonalpat23 <- df.4824FU_rel_wide %>%
  group_by(Patient.ID) %>%
  summarise(
    dyn_neg = any(dyn == -1),
    dyn_stable = any(dyn == 0),
    dyn_pos = any(dyn == 1),
    dyn_summary = paste(sort(unique(dyn)), collapse = ", "),
    mean_fitness = mean(fitness, na.rm = TRUE),
    .groups = "drop"
  )
save(clonalpat12, clonalpat13, clonalpat23, file = "Data/clonalpat.RData")

##FIGURE: Clonal fitness C7D1 => 24MFU vs. 24MFU => 48MFU ----
#library(ggbeeswarm)
df.plot <- bind_rows(
  df.24FU_rel_wide %>% mutate(Group = "C7D1 → 2-FU"),
  df.4824FU_rel_wide %>% mutate(Group = "2-FU → 4-FU")
) %>%
  filter(!is.na(fitness))

df.plot$Group <- factor(df.plot$Group, levels = c("C7D1 → 2-FU", "2-FU → 4-FU"))

p_value <- wilcox.test(fitness ~ Group, data = df.plot)$p.value
p_label <- "p < 0.001"
y_pos <- 1.3
y_bracket <- 1.2

p.fitness_boxplot_2groups <- ggplot(df.plot, aes(x = Group, y = fitness, fill = Group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.9) +
  #geom_quasirandom(size = 1, color = "black", groupOnX = TRUE, width = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.7, color = "black") +
  geom_segment(aes(x = 1, xend = 2, y = y_bracket, yend = y_bracket), size = 0.4) +
  geom_segment(aes(x = 1, xend = 1, y = y_bracket - 0.03, yend = y_bracket+0.003), size = 0.4) +
  geom_segment(aes(x = 2, xend = 2, y = y_bracket - 0.03, yend = y_bracket+0.003), size = 0.4) +
  annotate("text", x = 1.5, y = y_pos, label = p_label, size = 4) +
  scale_y_continuous(limits = c(-1, 1.5), breaks = seq(-1, 2, by = 1), expand = c(0, 0)) +
  scale_fill_manual(values = c("#00315A", "#00315A")) +
  labs(title = "", x = "", y = "Clonal Fitness") +
  theme_classic() +
  theme(
    legend.position = "none",
    plot.margin = margin(t = 20, l = 20, b = 15),
    axis.text.x = element_text(color = "black", size = 12),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.title.x = element_blank(),
    plot.title = element_text(hjust = 0, face = "plain"),
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank()
  )

png("output/figures/3B_Boxplot_Fitness.png", width = 5, height = 5, units = "in", res = 500)
p.fitness_boxplot_2groups
dev.off()


##SUPPLEMENTARY TABLE: Clonal fitness Table ----
#save previously calculated statistics as table
cf_table <- data.frame(
  Interval = c("C7D1 to 2-FU", "C7D1 to 4-FU", "2-FU to 4-FU"),
  No_Increasing_Clones = c(sum(df.24FU_rel_wide$dyn == 1), sum(df.48FU_rel_wide$dyn == 1), sum(df.4824FU_rel_wide$dyn == 1)),
  No_Stable_Clones = c(sum(df.24FU_rel_wide$dyn == 0), sum(df.48FU_rel_wide$dyn == 0), sum(df.4824FU_rel_wide$dyn == 0)),
  No_Decreasing_Clones = c(sum(df.24FU_rel_wide$dyn == -1), sum(df.48FU_rel_wide$dyn == -1), sum(df.4824FU_rel_wide$dyn == -1)),
  No_Increasing_Clones_Clb = c(sum(df.24FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == 1),sum(df.48FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == 1), sum(df.4824FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == 1)),
  No_Stable_Clones_Clb = c(sum(df.24FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == 0),sum(df.48FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == 0), sum(df.4824FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == 0)),
  No_Decreasing_Clones_Clb = c(sum(df.24FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == -1),sum(df.48FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == -1), sum(df.4824FU_rel_wide%>%filter(Arm == "CLB")%>%.$dyn == -1)),
  No_Increasing_Clones_Ven = c(sum(df.24FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == 1),sum(df.48FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == 1), sum(df.4824FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == 1)),
  No_Stable_Clones_Ven = c(sum(df.24FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == 0),sum(df.48FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == 0), sum(df.4824FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == 0)),
  No_Decreasing_Clones_Ven = c(sum(df.24FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == -1),sum(df.48FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == -1), sum(df.4824FU_rel_wide%>%filter(Arm == "VEN")%>%.$dyn == -1)),
  p_Fisher_Clb_Ven = c(fisher_test_result24$p.value,fisher_test_result48$p.value,fisher_test_result4824$p.value),
  Med_VAFChange = c(median(df.24FU_rel_wide$relvaf2), median(df.48FU_rel_wide$relvaf2), median(df.4824FU_rel_wide$relvaf2)),
  Med_VAFChange_Clb = c(median(df.24FU_rel_wide%>%filter(Arm == "CLB")%>%.$relvaf2),median(df.48FU_rel_wide%>%filter(Arm == "CLB")%>%.$relvaf2),median(df.4824FU_rel_wide%>%filter(Arm == "CLB")%>%.$relvaf2)),
  Med_VAFChange_Ven = c(median(df.24FU_rel_wide%>%filter(Arm == "VEN")%>%.$relvaf2),median(df.48FU_rel_wide%>%filter(Arm == "VEN")%>%.$relvaf2),median(df.4824FU_rel_wide%>%filter(Arm == "VEN")%>%.$relvaf2)),
  p_Wilcox_Clb_Ven_VAF = c(wilcox_test_result_24$p.value,wilcox_test_result_48$p.value,wilcox_test_result_4824$p.value),
  Med_Fitness = c(median(df.24FU_rel_wide$fitness), median(df.48FU_rel_wide$fitness), median(df.4824FU_rel_wide$fitness)),
  Med_Fitness_Clb = c(median(df.24FU_rel_wide %>% filter(Arm == "CLB") %>% pull(fitness)),
                      median(df.48FU_rel_wide %>% filter(Arm == "CLB") %>% pull(fitness)),
                      median(df.4824FU_rel_wide %>% filter(Arm == "CLB") %>% pull(fitness))),
  Med_Fitness_Ven = c(median(df.24FU_rel_wide %>% filter(Arm == "VEN") %>% pull(fitness)),
                      median(df.48FU_rel_wide %>% filter(Arm == "VEN") %>% pull(fitness)),
                      median(df.4824FU_rel_wide %>% filter(Arm == "VEN") %>% pull(fitness))),
  p_Wilcox_Clb_Ven_Fit = c(wilcox_test_result_24_fit$p.value, wilcox_test_result_48_fit$p.value, wilcox_test_result_4824_fit$p.value)
)

write_xlsx(cf_table, path = "Output/R_Tables/STab4_Clonalfitness_Table.xlsx")

rm(df.FU24C7.t1, df.FU24C7.t2, df.FU4824.t1, df.FU4824.t2, df.FU48C7.t1, df.FU48C7.t2, df.plot, df.missing, fisher_test_result24,
   fisher_test_result48, fisher_test_result4824, p_values, p.fitness_violin.DTA, wilcox_test_result_24, wilcox_test_result_24_fit,
   wilcox_test_result_48, wilcox_test_result_48_fit, wilcox_test_result_4824, wilcox_test_result_4824_fit, clb_relvaf2_24, clb_relvaf2_24_fit,
   clb_relvaf2_48, clb_relvaf2_48_fit, clb_relvaf2_4824, clb_relvaf2_4824_fit, clb_table24, clb_table48, clb_table4824,
   max_y, num_comparisons, step, ven_relvaf2_24, ven_relvaf2_24_fit, ven_relvaf2_48, ven_relvaf2_48_fit, ven_relvaf2_4824, ven_relvaf2_4824_fit,
   ven_table24, ven_table48, ven_table4824)

## Longitudinal Comparison Statistics ----
#Direct VAFchange comparisons don't make sense because of different time intervals

#Clonal dynamics (dyn) C7D1 => 2-FU vs. 2-FU => 4-FU (pooled, Clb, Ven)
table24 <- table(df.24FU_rel_wide%>% pull(dyn)) #pooled
table4824 <- table(df.4824FU_rel_wide %>% pull(dyn))
contingency_table24_4824 <- cbind(table24, table4824)
colnames(contingency_table24_4824) <- c("C7D1_to_2FU","2FU_to_4FU")
fisher_test_result24_4824 <- fisher.test(contingency_table24_4824) #2x3 Fisher's exact test
print(fisher_test_result24_4824)

table24_clb <- table(df.24FU_rel_wide%>%filter(Arm == "CLB") %>% pull(dyn)%>%factor(levels = c(-1,0,1))) #clb arm
table4824_clb <- table(df.4824FU_rel_wide %>%filter(Arm == "CLB") %>% pull(dyn)%>%factor(levels = c(-1,0,1)))
contingency_table24_4824_clb <- cbind(table24_clb, table4824_clb)
colnames(contingency_table24_4824_clb) <- c("C7D1_to_2FU","2FU_to_4FU")
fisher_test_result24_4824_clb <- fisher.test(contingency_table24_4824_clb) #2x3 Fisher's exact test
print(fisher_test_result24_4824_clb)

table24_ven <- table(df.24FU_rel_wide%>%filter(Arm == "VEN") %>% pull(dyn)%>%factor(levels = c(-1,0,1))) #ven arm
table4824_ven <- table(df.4824FU_rel_wide %>%filter(Arm == "VEN") %>% pull(dyn)%>%factor(levels = c(-1,0,1)))
contingency_table24_4824_ven <- cbind(table24_ven, table4824_ven)
colnames(contingency_table24_4824_ven) <- c("C7D1_to_2FU","2FU_to_4FU")
fisher_test_result24_4824_ven <- fisher.test(contingency_table24_4824_ven) #2x3 Fisher's exact test
print(fisher_test_result24_4824_ven)

#Clonal fitness C7D1 => 2-FU vs. 2-FU => 4-FU (pooled, Clb, Ven)
fitness_24 <- df.24FU_rel_wide%>%pull(fitness) #pooled
fitness_4824 <- df.4824FU_rel_wide %>%pull(fitness)
wilcox_test_result_24_4824_fit <- wilcox.test(fitness_24, fitness_4824, alternative = "two.sided") #Wilcoxon rank sum test to compare fitness between time intervals
print(wilcox_test_result_24_4824_fit)

fitness_24_clb <- df.24FU_rel_wide %>% filter(Arm == "CLB") %>% pull(fitness) #clb
fitness_4824_clb <- df.4824FU_rel_wide %>% filter(Arm == "CLB") %>% pull(fitness)
wilcox_test_result_24_4824_clb_fit <- wilcox.test(fitness_24_clb, fitness_4824_clb, alternative = "two.sided") #Wilcoxon rank sum test to compare fitness between time intervals
print(wilcox_test_result_24_4824_clb_fit)

fitness_24_ven <- df.24FU_rel_wide %>% filter(Arm == "VEN") %>% pull(fitness) #ven
fitness_4824_ven <- df.4824FU_rel_wide %>% filter(Arm == "VEN") %>% pull(fitness)
wilcox_test_result_24_4824_ven_fit <- wilcox.test(fitness_24_ven, fitness_4824_ven, alternative = "two.sided") #Wilcoxon rank sum test to compare fitness between time intervals
print(wilcox_test_result_24_4824_ven_fit)

## Gene Comparison Statistic ----
genes <- c("DNMT3A", "TET2", "ASXL1", "BAX", "TP53", "PPM1D", "ATM", "SF3B1", "U2AF1") #most frequently mutated genes

calculate_median <- function(data, gene, column) { #function to calculate median
  data %>%
    filter(Gene == gene) %>%
    pull({{column}}) %>%
    median(na.rm = TRUE)
}
###Clonal fitness genes Table ----
results <- data.frame(Gene = genes) #initialize table

#loop to fill table
for (gene in genes) { 
  results[results$Gene == gene, "Med_VAFChange_C7D1_2FU"] <- calculate_median(df.24FU_rel_wide, gene, relvaf2)
  results[results$Gene == gene, "Med_Fitness_C7D1_2FU"] <- calculate_median(df.24FU_rel_wide, gene, fitness)
  results[results$Gene == gene, "Med_VAFChange_C7D1_4FU"] <- calculate_median(df.48FU_rel_wide, gene, relvaf2)
  results[results$Gene == gene, "Med_Fitness_C7D1_4FU"] <- calculate_median(df.48FU_rel_wide, gene, fitness)
  results[results$Gene == gene, "Med_VAFChange_2FU_4FU"] <- calculate_median(df.4824FU_rel_wide, gene, relvaf2)
  results[results$Gene == gene, "Med_Fitness_2FU_4FU"] <- calculate_median(df.4824FU_rel_wide, gene, fitness)
}

ordered_results <- results %>% #rearrange according to median fitness
  arrange(desc(Med_Fitness_C7D1_2FU))

write_xlsx(ordered_results, path = "Output/R_Tables/Clonalfitness_Genes_Table.xlsx")

rm(fisher_test_result24_4824, fisher_test_result24_4824_clb, fisher_test_result24_4824_ven, ordered_results, results, wilcox_test_result_24_4824_fit,
   wilcox_test_result_24_4824_clb_fit, wilcox_test_result_24_4824_ven_fit, table24, table24_clb, table24_ven,
   table4824, table4824_clb, table4824_ven)

##combined C7D1 to 24MFU and 48MFU----
#for some mutations, not all time points are available
df.serial.comb %>%
  filter(Visite == "C7D1") %>%
  mutate(vaf_t1=VAF1,
         depth_t1=readDepth) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position, 
                Timepoints_sum,depth_t1,vaf_t1)-> df.comb.t1

df.serial.comb %>% 
  filter(Visite == "24MONTHSFU") %>%
  mutate(vaf_t2=VAF2,
         depth_t2=readDepth) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                Timepoints_sum,depth_t2,vaf_t2)-> df.comb.t2

df.serial.comb %>% 
  filter(Visite == "48MONTHSFU") %>%
  mutate(vaf_t3=VAF3,
         depth_t3=readDepth) %>%
  dplyr::select(Patient.ID,Gene,AAChange,ExonicFunc,position,
                Timepoints_sum,depth_t3,vaf_t3)-> df.comb.t3

#calculate fitness for C7D1 to 24MFU and 48MFU, from 24MFU to 48MFU
#segment1: C7D1 => 24MFU, segment2: 24MFU => 48MFU, segment12: C7D1 => 48MFU
df.comb_rel <- full_join(df.comb.t1,df.comb.t2) %>% #data frame combining all 3 time points
  full_join(df.comb.t3)%>%
  mutate(relvaf1 = vaf_t1/vaf_t1,
         relvaf2 = ifelse(!is.na(vaf_t1),vaf_t2/vaf_t1,1), #relvaf2 is = 1 if there is no vaf_t1
         relvaf3 = ifelse(!is.na(vaf_t1),vaf_t3/vaf_t1,vaf_t3/vaf_t2))%>% #used vaf_t2 if there is no vaf_t1
  filter(rowSums(is.na(select(., relvaf1, relvaf2, relvaf3))) < 2)%>% #filter out non-serial variants (or where other timepoint e.g. has pos. MRD)
  mutate(dt1=2.5, dt2=2, dt12=4.5,
         sig.x1 = sqrt((vaf_t1*(1-vaf_t1))/depth_t1), #standard error for VAF1 (binominal distribution: alternative read is success)
         sig.y1 = sqrt((vaf_t2*(1-vaf_t2))/depth_t2), #standard error for VAF2 (binominal distribution)
         fitness1 = log(vaf_t2/vaf_t1*(1-2*vaf_t1)/(1-2*vaf_t2))/dt1, # Calculates the log ratio of relative fitness changes, adjusted through the 1-2vaf term
         dfitness1 = 1/dt1*sqrt((h(vaf_t1)*sig.x1)^2+(h(vaf_t2)*sig.y1)^2), #error in the fitness calculation
         dyn1 = ifelse((fitness1-1.96*dfitness1)>0,1,ifelse((fitness1+1.96*dfitness1)<0,-1,0)), #clonal dynamics (-1 = decreasing, 0=stable, 1 = increasing)
         sig.x2 = sqrt((vaf_t2*(1-vaf_t2))/depth_t2), #standard error for VAF2 (binominal distribution: alternative read is success)
         sig.y2 = sqrt((vaf_t3*(1-vaf_t3))/depth_t3), #standard error for VAF3 (binominal distribution)
         fitness2 = log(vaf_t3/vaf_t2*(1-2*vaf_t2)/(1-2*vaf_t3))/dt2, # Calculates the log ratio of relative fitness changes, adjusted through the 2-3vaf term
         dfitness2 = 1/dt2*sqrt((h(vaf_t2)*sig.x2)^2+(h(vaf_t3)*sig.y2)^2), #error in the fitness calculation
         dyn2 = ifelse((fitness2-1.96*dfitness2)>0,1,ifelse((fitness2+1.96*dfitness2)<0,-1,0)), #clonal dynamics (-1 = decreasing, 0=stable, 1 = increasing)
         sig.x12 = sqrt((vaf_t1*(1-vaf_t1))/depth_t1), #standard error for VAF1 (binominal distribution: alternative read is success)
         sig.y12 = sqrt((vaf_t3*(1-vaf_t3))/depth_t3), #standard error for VAF2 (binominal distribution)
         fitness12 = log(vaf_t3/vaf_t1*(1-2*vaf_t1)/(1-2*vaf_t3))/dt12, # Calculates the log ratio of relative fitness changes, adjusted through the 1-3vaf term
         dfitness12 = 1/dt12*sqrt((h(vaf_t1)*sig.x12)^2+(h(vaf_t3)*sig.y12)^2), #error in the fitness calculation
         dyn12 = ifelse((fitness12-1.96*dfitness12)>0,1,ifelse((fitness12+1.96*dfitness2)<0,-1,0)))%>% #clonal dynamics (-1 = decreasing, 0=stable, 1 = increasing)
  melt.data.frame(measure.vars = c("relvaf1","relvaf2", "relvaf3"))%>%
  mutate(Timepoint = ifelse(variable=="relvaf1",0,NA))%>%
  mutate(Timepoint = ifelse(variable=="relvaf2",2.5,Timepoint))%>%
  mutate(Timepoint = ifelse(variable=="relvaf3",4.5,Timepoint))

#rearrange df.comb_rel, add dyn_label
df.comb_rel %>% 
  group_by(Gene)%>%
  mutate(n.gene=n())%>%
  data.frame%>%
  mutate(Patmut = paste(Patient.ID,position,sep="_"))%>%
  mutate(dyn_label1 = dyn1)%>%
  mutate(dyn_label1 = case_when(
    dyn_label1 == 1 ~ "increasing",
    dyn_label1 == 0 ~ "stable",
    dyn_label1 == -1 ~ "decreasing",
    TRUE ~ as.character(dyn_label1)))%>%
  mutate(dyn_label2 = dyn2)%>%
  mutate(dyn_label2 = case_when(
    dyn_label2 == 1 ~ "increasing",
    dyn_label2 == 0 ~ "stable",
    dyn_label2 == -1 ~ "decreasing",
    TRUE ~ as.character(dyn_label2)))%>%
  mutate(dyn_label12 = dyn12)%>%
  mutate(dyn_label12 = case_when(
    dyn_label12 == 1 ~ "increasing",
    dyn_label12 == 0 ~ "stable",
    dyn_label12 == -1 ~ "decreasing",
    TRUE ~ as.character(dyn_label12))) -> df.comb_rel 

###FIGURE: Clonal evolution gene-wise ----
df.comb_rel_sel <- df.comb_rel%>%filter(is.element(Gene,c("DNMT3A","TET2", "BAX","TP53", "PPM1D", "SF3B1", "ATM", 
                                                          "ASXL1", "U2AF1"))) #most commonly mutated genes

#split into sub dfs (needed for plot):
segment1 <- df.comb_rel_sel%>% filter(Timepoint <= 2.5) %>% filter(!is.na(dyn_label1))
segment2 <- df.comb_rel_sel%>% filter(Timepoint >= 2.5) %>% filter(!is.na(dyn_label2))
segment12 <- df.comb_rel_sel%>% filter(is.na(dyn1))%>% filter(!is.na(dyn12))%>% filter(variable!="relvaf2") #only consider if doesnt have a timepoint 2.5

ggplot() +
  geom_line(data = segment1, aes(x = Timepoint, y = value, group = Patmut, color = dyn_label1)) +
  geom_line(data = segment2, aes(x = Timepoint, y = value, group = Patmut, color = dyn_label2)) +
  geom_line(data = segment12, aes(x = Timepoint, y = value, group = Patmut, color = dyn_label12)) +
  geom_point(data = df.comb_rel_sel, aes(x=Timepoint, y=value), size = 1.5, na.rm = FALSE) + 
  scale_y_log10() +
  scale_color_manual(values=c("#4DBBD5FF","#E64B35FF","orange"))+
  labs(x = "Time (years)", y = "VAF Fold Change", color = "Fitness") +
  my_theme() +
  theme(
    strip.text = element_text(face = "italic", size = 14),   
    legend.title = element_text(size = 15, face = "bold"),          
    legend.text = element_text(size = 14),                
    axis.title.x = element_text(size = 14, face = "bold"),                
    axis.title.y = element_text(size = 14, face = "bold")                  
  )+ 
  facet_wrap(~reorder(Gene,-n.gene),ncol=3) -> p.growth
p.growth

png("output/figures/3B_clonalfitness_genes_sel.png",width=8, height=7,units="in",res=500)
p.growth
dev.off()

###FIGURE: Clonal evolution gene-wise, version with start at C1D1 and adjusted labels ----
df.comb_rel_sel$Timepoint <- df.comb_rel_sel$Timepoint+0.5

segment1 <- df.comb_rel_sel%>% filter(Timepoint <= 3) %>% filter(!is.na(dyn_label1))
segment2 <- df.comb_rel_sel%>% filter(Timepoint >= 3) %>% filter(!is.na(dyn_label2))
segment12 <- df.comb_rel_sel%>% filter(is.na(dyn1))%>% filter(!is.na(dyn12))%>% filter(variable!="relvaf2") #only consider if doesnt have a timepoint 2.5

ggplot() +
  geom_line(data = segment1, aes(x = Timepoint, y = value, group = Patmut, color = dyn_label1)) +
  geom_line(data = segment2, aes(x = Timepoint, y = value, group = Patmut, color = dyn_label2)) +
  geom_line(data = segment12, aes(x = Timepoint, y = value, group = Patmut, color = dyn_label12)) +
  geom_point(data = df.comb_rel_sel, aes(x=Timepoint, y=value), size = 1.5, na.rm = FALSE) + 
  scale_y_log10() +
  scale_x_continuous(
    breaks = c(0.5, 3, 5),
    labels = c("C7D1", "2-FU", "4-FU"),
    limits = c(0, NA)
  )+
  scale_color_manual(values=c("#4DBBD5FF","#E64B35FF","orange"))+
  labs(x = "Time after C1D1 (years)", y = "VAF Fold Change", color = "Fitness") +
  my_theme() +
  theme(
    strip.text = element_text(face = "italic", size = 14),   
    legend.title = element_text(size = 15, face = "bold"),          
    legend.text = element_text(size = 14),                
    axis.title.x = element_blank(),                
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(size = 12)  
  )+ 
  facet_wrap(~reorder(Gene,-n.gene),ncol=3) -> p.growth
p.growth

png("output/figures/3B_clonalfitness_genes_sel_mod.png",width=8, height=7,units="in",res=500)
p.growth
dev.off()

rm(df.comb_rel, df.comb_rel_sel, df.comb.t1, df.comb.t2, df.comb.t3, p.growth, segment1, segment12, segment2, fitness_24, fitness_24_clb,
   fitness_24_ven, fitness_4824, fitness_4824_clb, fitness_4824_ven)

#CLL and CH competition ----
#add relative VAFs to df.somatic.plus
df.somatic.plus$relvaf1 <- 1
df.somatic.plus$relvaf2 <- df.somatic.plus$VAF2/df.somatic.plus$VAF1 #relative VAF 24MFU compared to C7D1
df.somatic.plus$relvaf3 <- df.somatic.plus$VAF3/df.somatic.plus$VAF1 #relative VAF 48MFU compared to C7D1

#compare median relvaf2 between low (<1%) and high (>1%) MRD2 variants
#all variants
df.somatic.plus%>%
  filter(Patient.ID %in% pat$Patient.ID)%>%
  filter(mutID %in% df.somatic.hotspots$mutID)%>% #only consider filtered variants, not rescued ones
  filter(chclass %in% c("m-CH", "t-CH"))%>%
  filter(!is.na(relvaf2))%>%
  .$relvaf2%>%median()

#high MRD2 variants
high_MRD_relvaf2 <- df.somatic.plus %>%
  filter(Patient.ID %in% pat$Patient.ID) %>%
  filter(mutID %in% df.somatic.hotspots$mutID) %>%
  filter(chclass %in% c("m-CH", "t-CH")) %>%
  filter(MRDvalue2 > 0.01) %>%
  filter(!is.na(relvaf2)) %>%
  pull(relvaf2)

median(high_MRD_relvaf2)

#low MRD2 variants
low_MRD_relvaf2 <- df.somatic.plus %>%
  filter(Patient.ID %in% pat$Patient.ID) %>%
  filter(mutID %in% df.somatic.hotspots$mutID) %>%
  filter(chclass %in% c("m-CH", "t-CH")) %>%
  filter(MRDvalue2 < 0.01) %>%
  filter(!is.na(relvaf2)) %>%
  pull(relvaf2)

median(low_MRD_relvaf2)

# Perform the Wilcoxon rank-sum test
wilcox_test_result <- wilcox.test(high_MRD_relvaf2, low_MRD_relvaf2)
print(wilcox_test_result)

#compare median relvaf3 between low and high MRD3 variants
#all variants
df.somatic.plus%>%
  filter(Patient.ID %in% pat$Patient.ID)%>%
  filter(mutID %in% df.somatic.hotspots$mutID)%>%
  filter(chclass %in% c("m-CH", "t-CH"))%>%
  filter(!is.na(relvaf3))%>%
  .$relvaf3%>%median()

# high MRD3 variants
high_MRD_relvaf3 <- df.somatic.plus %>%
  filter(Patient.ID %in% pat$Patient.ID) %>%
  filter(mutID %in% df.somatic.hotspots$mutID) %>%
  filter(chclass %in% c("m-CH", "t-CH")) %>%
  filter(MRDvalue3 > 0.01) %>%
  filter(!is.na(relvaf3)) %>%
  pull(relvaf3)

median(high_MRD_relvaf3)

# low MRD3 variants
low_MRD_relvaf3 <- df.somatic.plus %>%
  filter(Patient.ID %in% pat$Patient.ID) %>%
  filter(mutID %in% df.somatic.hotspots$mutID) %>%
  filter(chclass %in% c("m-CH", "t-CH")) %>%
  filter(MRDvalue3 < 0.01) %>%
  filter(!is.na(relvaf3)) %>%
  pull(relvaf3)

median(low_MRD_relvaf3)

# Perform the Wilcoxon rank-sum test
wilcox_test_result <- wilcox.test(high_MRD_relvaf3, low_MRD_relvaf3)
print(wilcox_test_result)
