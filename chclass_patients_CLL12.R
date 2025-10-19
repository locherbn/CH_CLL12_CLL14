# ==============================================================================
# CH classification patients script -- CLL12 CHIP
#
# Author: Benjamin
#
# Description: classification of patients in CH and CHIP (≥2% VAF) +/-
#
# Input: patients.rdata, seqdata_filtered.Data
#
# Output: patient CH classification table, variants table
# ==============================================================================
# Dependencies   #####
library(dplyr)
library(writexl)
library(readxl)
library(ggalluvial)
library(ggplot2)
library(tableone)

# Loading and preprocessing Data ----
load('data/interim/seqdata_filtered.RData')
patients <- read_excel("data/external/Sample-Run-Assignment.xlsx")

mchgenes <- read_xlsx('/Data/External/CHGenes_Belove.xlsx')
mchgenes <- rbind(mchgenes, data.frame(Gene = "ZRSR2")) 
tchgenes <- c("BAX", "BCL2L1", "BAK1", "BCL2")

df.somatic.hotspots$mchgenes <- df.somatic.hotspots$Gene %in% mchgenes$Gene
df.somatic.hotspots$tchgenes <- df.somatic.hotspots$Gene %in% tchgenes

#mutpat: pat with mutation
df.somatic.hotspots%>%
  .$Patient.ID%>%
  unique()-> mutpat

#mchpat: pat with m-CH 
df.somatic.hotspots%>%
  filter(mchgenes)%>%
  .$Patient.ID%>%
  unique()-> mchpat

#tchpat: pat with t-CH 
df.somatic.hotspots%>%
  filter(tchgenes)%>%
  .$Patient.ID%>%
  unique()-> tchpat

#othermutpat: pat with mutations other than mch and tch
df.somatic.hotspots%>%
  filter(!mchgenes)%>%
  filter(!tchgenes)%>%
  .$Patient.ID%>%
  unique()-> othermutpat

#onlyothermutpat: pat with ONLY mutations other than mch/tch (tch pat has also mch)
onlyothermutpat <- setdiff(mutpat, mchpat)

#create pat
pat <- patients[,-c(2,3)]
names(pat)[names(pat) == "Sample"] <- "Patient.ID"

#add information to pat
pat$mCH <- pat$Patient.ID %in% mchpat
pat$tch <- pat$Patient.ID %in% tchpat

#mCH and tCH variants only
df.mut.cologne <- df.somatic.hotspots%>%
  filter(mchgenes|tchgenes)

#add variables of interest to pat 
breaks <- c(0.005,0.02,0.05,0.1,1) #needed for VAFgroup
labels <- c("0.005-0.02", "0.02-0.05", "0.05-0.1", "0.1-1") #needed for VAFgroup

xchrom <- c("BRCC3", "ZRSR2", "BCOR", "MED12", "STAG2", "PHF6", "BCORL1") #genes on Chr X
dta <-  c("DNMT3A", "TET2", "ASXL1") #DTA genes
ddr <- c("TP53", "PPM1D", "CHEK2", "ATM", "RAD21") #DNA damage response genes
splice <- c("SF3B1", "SRSF2", "U2AF1") #spliceosome genes

for (p in pat$Patient.ID){
  df.pat <- df.somatic.hotspots %>% #df with all mutations of this pat
    filter(Sample == p)
  df.pat.chip <- df.pat%>% #df with all mutations of this pat >= 2% VAF
    filter(TVAF>=0.02)
  df.pat.mch <- df.pat%>% #df with only M-CH mutations
    filter(mchgenes)
  df.pat.mchip <- df.pat.mch%>% #df with only M-CHIP mutations (>= 2% VAF)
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
          pat[["Gene_maxVAF_mCH"]][pat$Patient.ID == p] <- NA)
  ifelse (pat[["nomut_mCH"]][pat$Patient.ID == p] != 0,
          pat[["ChrX_maxVAF_mCH"]][pat$Patient.ID == p] <- any(df.pat.mch%>% #is highest M-CH VAF in an ChrX gene? "any" because 2 pat with 2 mut with same highest VAF
            filter(TVAF == pat[["maxVAF_mCH"]][pat$Patient.ID == p])%>%
            .$Gene %in% xchrom),
          pat[["ChrX_maxVAF_mCH"]][pat$Patient.ID == p] <- NA)
  pat[["VAFgroup_mCH"]][pat$Patient.ID == p] <- as.character(cut(pat[["maxVAF_mCH"]][pat$Patient.ID == p], #highest M-CH VAF group
                                                                  breaks = breaks, labels = labels))
  for (g in unique(df.mut.cologne$Gene)){
    pat[[paste0(g,"_CH")]][pat$Patient.ID == p] <- g %in% df.pat$Gene #has CH mutation in gene g
    pat[[paste0(g,"_CHIP")]][pat$Patient.ID == p] <- g %in% df.pat.chip$Gene #has CHIP mutation in gene g
  }
  pat[["nomut_tCH"]][pat$Patient.ID == p] <- sum(df.pat$tchgenes) #number of T-CH mutations
  ifelse (pat[["nomut_tCH"]][pat$Patient.ID == p] != 0, 
          pat[["maxVAF_tCH"]][pat$Patient.ID == p] <- max(df.pat%>% #highest T-CH VAF
                                                            filter(tchgenes)%>%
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

#reordering columns
pat <- pat[, c(1:2,4:64,3,65:ncol(pat))]

#reordering rows
pat <- pat[order(pat$Patient.ID), ]
row.names(pat) <- NULL

#Output
pat_char <- data.frame(lapply(pat, function(x) ifelse(is.na(x), "NA", as.character(x))))
openxlsx::write.xlsx(pat_char, file = "output/forCologne/mCHIP/CLL12_patients_chclass_mchip.xlsx")

#save as .rds in interim data folder
saveRDS(pat, paste("data/interim/pat.rds"))

#List of Mutations
df.mut.cologne <- select(df.mut.cologne, "Patient.ID", "Gene", "TVAF", "mchgenes", "tchgenes")
df.mut.cologne$ChrX <- df.mut.cologne$Gene %in% xchrom
names(df.mut.cologne)[which(names(df.mut.cologne) == "TVAF")] <- "VAF"
names(df.mut.cologne)[which(names(df.mut.cologne) == "mchgenes")] <- "M-CH_Gene"
names(df.mut.cologne)[which(names(df.mut.cologne) == "tchgenes")] <- "T-CH_Gene"
write.csv(df.mut.cologne, file = "output/forCologne/variants_chclass.csv")

#save as .rds in interim data folder
saveRDS(df.mut.cologne, paste("data/interim/df.mut.cologne.rds"))
