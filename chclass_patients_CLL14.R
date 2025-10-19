# ==============================================================================
# CH classification patients script -- CLL14 CHIP
#
# Author: Benjamin
#
# Description: classification of patients in CH and CHIP (≥2% VAF) +/-
#
# Input: patients.rdata, seqdata_filtered.Data
#
# Output: patient CH classification table, C7D1 variants table
# ==============================================================================
# Dependencies   #####
library(dplyr)
library(writexl)
library(readxl)
library(ggalluvial)
library(ggplot2)
library(tableone)
library(openxlsx)

# Loading and preprocessing Data ----
load('data/interim/seqdata_filtered.RData')
load('data/interim/patients.RData')

#mchpat1: pat with m-CH at C7D1 according to chclass
df.somatic.hotspots%>%
  filter(Timepoint == 1)%>%
  filter(chclass == "m-CH")%>%
  .$Patient.ID%>%
  unique()-> mchpat1

#tchpat1: pat with t-CH at C7D1 according to chclass
df.somatic.hotspots%>%
  filter(Timepoint == 1)%>%
  filter(chclass == "t-CH")%>%
  .$Patient.ID%>%
  unique()-> tchpat1

#unclpat1: pat with unclear variants that have no clear m-CH variants (there is no t-CH in these pat)
df.somatic.hotspots%>%
  filter(Timepoint == 1)%>%
  filter(chclass == "unclear")%>%
  .$Patient.ID%>%
  unique()-> unclpat1
unclpat1 <- unclpat1[!unclpat1 %in% mchpat1]


#add information to pat
pat$mCH <- pat$Patient.ID %in% mchpat1
pat$tCH <- pat$Patient.ID %in% tchpat1

#remove unused columns:
pat <- pat[,-c(2,3)]

#add variables of interest to pat 
breaks <- c(0.005,0.02,0.05,0.1,1) #needed for VAFgroup
labels <- c("0.005-0.02", "0.02-0.05", "0.05-0.1", "0.1-1") #needed for VAFgroup

xchrom <- c("BRCC3", "ZRSR2", "BCOR", "MED12", "STAG2", "PHF6", "BCORL1") #genes on Chr X
dta <-  c("DNMT3A", "TET2", "ASXL1") #DTA genes
ddr <- c("TP53", "PPM1D", "CHEK2", "ATM", "RAD21") #DNA damage response genes
splice <- c("SF3B1", "SRSF2", "U2AF1") #spliceosome genes

for (p in pat$Patient.ID){
  df.pat <- df.somatic.hotspots %>% #df with all mutations of this pat
    filter(Visite == "C7D1")%>%
    filter(Patient.ID == p)
  df.pat.ch <- df.pat%>%
    filter(chclass %in% c("m-CH","t-CH"))
  df.pat.chip <- df.pat%>% #df with all CHIP mutations of this pat >= 2% VAF (without unclear)
    filter(TVAF>=0.02)%>%
    filter(chclass %in% c("m-CH","t-CH"))
  df.pat.mch <- df.pat%>% #df with only M-CH mutations
    filter(chclass == "m-CH")
  df.pat.mchip <- df.pat.mch%>% #df with only M-CHIP mutations
    filter(TVAF>=0.02)
  pat[["mCHIP"]][pat$Patient.ID == p] <- ifelse(pat[["mCH"]][pat$Patient.ID == p],max(df.pat.mch$TVAF)>=0.02,pat[["mCH"]][pat$Patient.ID == p])
  pat[["nomut_mCH"]][pat$Patient.ID == p] <- nrow(df.pat.mch) #number of M-CH mutations
  pat[["nomut_mCHIP"]][pat$Patient.ID == p] <- nrow(df.pat.mchip) #number of M-CHIP mutations
  ifelse (pat[["nomut_mCH"]][pat$Patient.ID == p] != 0, 
          pat[["maxVAF_mCH"]][pat$Patient.ID == p] <- max(df.pat.mch$TVAF), #highest M-CH VAF
          pat[["maxVAF_mCH"]][pat$Patient.ID == p] <- NA)
  ifelse (pat[["nomut_mCH"]][pat$Patient.ID == p] != 0, 
          pat[["Gene_maxVAF_mCH"]][pat$Patient.ID == p] <- (df.pat.mch%>% #Gene of highest VAF
                                                            filter(TVAF == pat[["maxVAF_mCH"]][pat$Patient.ID == p])%>%
                                                            .$Gene)[1],
          pat[["ChrX_maxVAF_mCH"]][pat$Patient.ID == p] <- NA)
  ifelse (pat[["nomut_mCH"]][pat$Patient.ID == p] != 0,
          pat[["ChrX_maxVAF_mCH"]][pat$Patient.ID == p] <- any(df.pat.mch%>% #is highest M-CH VAF in an ChrX gene? "any" because 2 pat with 2 mut with same highest VAF
            filter(TVAF == pat[["maxVAF_mCH"]][pat$Patient.ID == p])%>%
            .$Gene %in% xchrom),
          pat[["ChrX_maxVAF_mCH"]][pat$Patient.ID == p] <- NA)
  pat[["VAFgroup_mCH"]][pat$Patient.ID == p] <- as.character(cut(pat[["maxVAF_mCH"]][pat$Patient.ID == p], #highest M-CH VAF group
                                                                  breaks = breaks, labels = labels))
  for (g in unique(df.somatic.hotspots%>%filter(Visite == "C7D1")%>%filter(chclass == "m-CH"|chclass =="t-CH")%>%.$Gene)){
    pat[[paste0(g,"_CH")]][pat$Patient.ID == p] <- g %in% df.pat.ch$Gene #has CH mutation in gene g
    pat[[paste0(g,"_CHIP")]][pat$Patient.ID == p] <- g %in% df.pat.chip$Gene #has CHIP mutation in gene g
  }
  pat[["nomut_tCH"]][pat$Patient.ID == p] <- sum(df.pat$chclass == "t-CH") #number of T-CH mutations
  ifelse (pat[["nomut_tCH"]][pat$Patient.ID == p] != 0, 
          pat[["maxVAF_tCH"]][pat$Patient.ID == p] <- max(df.pat%>% #highest T-CH VAF
                                                     filter(chclass == "t-CH")%>%
                                                     .$TVAF),
          pat[["maxVAF_tCH"]][pat$Patient.ID == p] <- NA)
  pat[["DTA_CH"]][pat$Patient.ID == p] <- any(df.pat.mch$Gene %in% dta) #has M-CH mutation in DTA?
  pat[["DTA_CHIP"]][pat$Patient.ID == p] <- any(df.pat.mchip$Gene %in% dta) #has M-CHIP mutation in DTA?
  pat[["DDR_CH"]][pat$Patient.ID == p] <- any(df.pat.mch$Gene %in% ddr) #has M-CH mutation in DDR?
  pat[["DDR_CHIP"]][pat$Patient.ID == p] <- any(df.pat.mchip$Gene %in% ddr) #has M-CHIP mutation in DDR?
  pat[["Spliceosome_CH"]][pat$Patient.ID == p] <- any(df.pat.mch$Gene %in% splice) #has M-CH mutation in Spliceosome?
  pat[["Spliceosome_CHIP"]][pat$Patient.ID == p] <- any(df.pat.mchip$Gene %in% splice) #has M-CHIP mutation in Spliceosome?
  pat[["nonDNMT3A_CH"]][pat$Patient.ID == p] <- any(df.pat.mch$Gene != "DNMT3A") #has M-CH mutation in non-DNMT3A gene?
  pat[["nonDNMT3A_CHIP"]][pat$Patient.ID == p] <- any(df.pat.mchip$Gene != "DNMT3A") #has M-CHIP mutation in non-DNMT3A gene?
}
#put NA for unclear patients
pat[pat$Patient.ID %in% unclpat1, c(2:ncol(pat))] <- NA

#add patients with sequencing failed and put NAs
new_rows <- data.frame(matrix(NA, nrow = 2, ncol = ncol(pat)))
names(new_rows) <- names(pat)
pat <- rbind(pat, new_rows)
pat$Patient.ID[(nrow(pat) - 1):nrow(pat)] <- c(1140, 1146)

#reordering columns
pat <- pat[, c(1:2,4:80,3,81:ncol(pat))]

#reordering rows
pat <- pat[order(pat$Patient.ID), ]
row.names(pat) <- NULL

#Output
pat_char <- data.frame(lapply(pat, function(x) ifelse(is.na(x), "NA", as.character(x))))
openxlsx::write.xlsx(pat_char, file = "output/forCologne/mCHIP/CLL14_patients_chclass_mchip.xlsx")

#save as .rds in interim data folder
saveRDS(pat, paste("data/interim/pat.rds"))

#List of Mutations
df.somatic.hotspots%>%
  filter(Visite == "C7D1")%>%
  filter(chclass %in% c("m-CH", "t-CH", "unclear")) -> df.mut.cologne
df.mut.cologne <- select(df.mut.cologne, "Patient.ID", "Gene", "TVAF", "chclass" )
df.mut.cologne$ChrX <- df.mut.cologne$Gene %in% xchrom
names(df.mut.cologne)[which(names(df.mut.cologne) == "TVAF")] <- "VAF"
write.csv(df.mut.cologne, file = "output/forCologne/variants_chclass.csv")

#save as .rds in interim data folder
saveRDS(df.mut.cologne, paste("data/interim/df.mut.cologne.rds"))
qu