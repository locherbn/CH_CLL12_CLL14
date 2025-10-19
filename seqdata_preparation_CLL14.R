# ==============================================================================
# Variant filtering Script -- CLL14 CHIP
#
# Author: Max & Klara, modifed: Rike, Benjamin
#
# Description: Variant call preprocessing
#
# Input: variantcalls as csv file, ids from ids.R
#
# Output: prepreprocessed variant list saved as either .csv or .RData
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

########   Data preparation:load variant calling table, Patient IDs and tags-----------------------------------------------------------------
data1 <- read.table('data/raw/Run1/P3007/variantcalls_P3007.csv',
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE)

data2 <- read.table('data/raw/Run2/P3090/variantcalls_P3090.csv',
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE)

data3 <- read.table('data/raw/Run3/calls/variantcalls_cll.csv',
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE)

data4 <- read.table('data/raw/Run3/calls/variantcalls_NHL.csv', #was used in a different project (sequenced together)
                     header = TRUE, sep = "\t", stringsAsFactors = FALSE)
data4$NHL <- TRUE

#correct annotation error
data2$Sample[data2$Sample == "CLL_1412-2"] <- "CLL_1412_2"

#remove patients 1140 and 1146 (sequencing errors)
data1 <- data1[data1$Sample != "CLL_1140_1",]
data2 <- data2[data2$Sample != "CLL_1146_1",]

#remove sample 1402_2 (unmatched)
data2 <- data2[data2$Sample != "CLL_1402_2",]

#load run and lane data
lanes <- read_excel("data/external/Sample-Run-Assignment.xlsx")%>%
  mutate(lane = paste(Run,Lane,sep="_"))

# load validation tags
tags <- read.table('data/external/Runs1_2_Tags_val.csv',
                   header = TRUE, sep = ";", stringsAsFactors = FALSE)

#load treatment arm
trt <- read.csv("data/external/PatientID_CLL14_C7D1_tx.csv", sep = ";")

##Patient ID table that identifies Sample IDs with Patient ID and timepoints
source("src/ids.R")
colnames(ids) <- trimws(colnames(ids))
ids$`Time Point`[ids$`Time Point` == 0] <- 0.5 #necessary for Timepoint_sum

########   Data Preparation: Restructure data for filtering---------------------------------------------------------------------
##relevant variables
variables <- c("Sample", "Patient.ID", "Chr", "Start", "End", "Ref", "Alt", "Gene", "Func", "GeneDetail", 
               "ExonicFunc", "AAChange", "cytoBand","readDepth", "TR1", "TR1_plus", "TR1_minus", "TR2", 
               "TR2_plus", "TR2_minus", "TVAF", "AF", "avsnp150", "cosmic92_coding")
discard_variables <- c("CLNALLELEID", "CLNDN", "CLNDISDB", "CLNREVSTAT", "CLNSIG", 
                       "SIFT_score", "SIFT_converted_rankscore", "SIFT_pred", 
                       "LRT_score", "LRT_converted_rankscore", "LRT_pred", 
                       "MutationTaster_score", "MutationTaster_converted_rankscore", 
                       "MutationTaster_pred", "MutationAssessor_score", "MutationAssessor_score_rankscore", 
                       "MutationAssessor_pred", "FATHMM_score", "FATHMM_converted_rankscore", "FATHMM_pred", 
                       "PROVEAN_score", "PROVEAN_converted_rankscore", "PROVEAN_pred", "MetaSVM_score", 
                       "MetaSVM_rankscore", "MetaSVM_pred", "MetaLR_score", "MetaLR_rankscore", "MetaLR_pred", 
                       "M.CAP_score", "M.CAP_rankscore", "M.CAP_pred", "MutPred_score", "MutPred_rankscore", 
                       "fathmm.MKL_coding_score", "fathmm.MKL_coding_rankscore", "fathmm.MKL_coding_pred", 
                       "Eigen_coding_or_noncoding", "Eigen.raw", "Eigen.PC.raw", "GenoCanyon_score", 
                       "GenoCanyon_score_rankscore", "integrated_fitCons_score", "integrated_fitCons_score_rankscore", 
                       "integrated_confidence_value", "GERPpp_RS", "GERP.._RS_rankscore", 
                       "phyloP100way_vertebrate", "phyloP100way_vertebrate_rankscore", "phyloP20way_mammalian", 
                       "phyloP20way_mammalian_rankscore", "phastCons100way_vertebrate", 
                       "phastCons100way_vertebrate_rankscore", "phastCons20way_mammalian", 
                       "phastCons20way_mammalian_rankscore", "SiPhy_29way_logOdds", 
                       "SiPhy_29way_logOdds_rankscore", "Interpro_domain", "GTEx_V6p_gene", 
                       "GTEx_V6p_tissue", "fwd.Primer", "rev_Primer", "Status", "Note", 
                       "AmpliconRange", "AmpliconSize", "InsertRange", "InsertSize", "InsertSeq", "offsetL", "offsetR")

#hotspots
hotspots <- c("chr2_25234374_25234374",     #DNMT3A R882C
              "chr2_25234373_25234373",     #DNMT3A R882H
              "chr2_208248389_208248389",   #IDH1 R132
              "chr1_1815790_1815790",       #GNB1 K57
              "chr1_1815789_1815789",       #GNB1 K57
              "chr12_25245350_25245350",    #KRAS G12D
              "chr2_197402636_197402636",   #SF3B1 K666
              "chr2_197402635_197402635",   #SF3B1 K666
              "chr2_197402110_197402110",   #SF3B1 K700
              "chr17_76736877_76736877",    #SRSF2 P95
              "chr9_5073770_5073770",       #JAK2 V617
              "chr20_58909366_58909366"     #GNAS R844
)

#fuse inputdata and join with run and lane info
data <- full_join(data1%>%dplyr::select(-discard_variables),
                  data2%>%dplyr::select(-discard_variables))%>%
        full_join(., data3%>%dplyr::select(-discard_variables))%>%
        full_join(., data4%>%dplyr::select(-discard_variables))%>%
        full_join(.,lanes) %>%
        left_join(., ids, by = "Sample")

#rematch mismatched sample correctly
data[data$Sample == "CLL_1405_1", c("Sample","Patient.ID","Patient.ID.TP")] <- 12345678 #Patient.ID needs to remain numeric

data[data$Sample == "CLL_1389_1", "Sample"] <- "CLL_1405_1"
data[data$Sample == "CLL_1405_1", "Patient.ID"] <- 1405
data[data$Sample == "CLL_1405_1", "Patient.ID.TP"] <- "1405_1"

data[data$Sample == 12345678, "Sample"] <- "CLL_1389_1"
data[data$Sample == "CLL_1389_1", "Patient.ID"] <- 1389
data[data$Sample == "CLL_1389_1", "Patient.ID.TP"] <- "1389_1"

#add treatment arm 
data <- left_join(data, trt, by = "Patient.ID") 

##calculate mutation frequencies lane-wise
print(Sys.time())
data %>%
  mutate(AF = replace(AF, AF == ".", 0)) %>%  #replace cells with dots by zeros
  mutate(AF = as.numeric(AF)) %>%    #transform into numeric
  mutate(position = paste(Chr,Start,End,Ref,Alt,sep="_"))%>% #mutation position with basechange
  mutate(position2 = paste(Chr,Start,End,sep="_"))%>%  #mutation position without basechange
  mutate(mutID = paste(Sample,position,sep="_")) %>% #mutation id (here we use Sample_orig, because it is unique)
  mutate(freqID = paste(position,AAChange,sep=":")) %>% #id to calculate mutation frequency
  mutate(mutFreq = as.vector(table(freqID)[freqID]))%>% # calculate mutation frequency
  mutate(snp = ((TVAF > 0.4 & TVAF < 0.6)|(TVAF > 0.9))&(AF>=0.001))%>% #SNP classification
  mutate(germline = ((TVAF > 0.4 & TVAF < 0.6)|(TVAF > 0.9))&(AF<0.001)) %>%# germline classification
group_by(lane)%>%
  mutate(mutFreq = as.vector(table(freqID)[freqID])) %>% #mutation frequency lane-wise
  data.frame -> tmp
print(Sys.time())

#clear memory space
rm(data, data1, data2, data3, data4)

#modify/add columns needed for filtering
print(Sys.time())
df <- data.frame(tmp) %>% 
  unique %>%
  group_by(Patient.ID,position) %>% 
  mutate(n.mut = n()) %>% #add column stating whether mutation is present in several samples from the same Patient.ID
  mutate(Variant_Type = ifelse(nchar(Alt)>nchar(Ref),"INS",
                        ifelse(nchar(Alt)<nchar(Ref),"DEL","SNP")))%>%  ##include whether insertion or deletion
  data.frame %>%
  group_by(Patient.ID,position,Material) %>%
  mutate(n.material = n())%>% #to see number of times this mutation occurs within the same material (= at different timepoints)
  data.frame
print(Sys.time())

print(Sys.time())
df <- as.data.frame(df %>% 
                group_by(freqID) %>% 
                dplyr::reframe(mutID,n(),TVAF,median(TVAF),mean(TVAF),sd(TVAF))) %>% #for every mutation position (as determined by freqID), calculate median VAF, mean VAF and standard deviation. This will be relevant for positions with high mutation frequency
  dplyr::select(mutID,TVAF,'median(TVAF)','sd(TVAF)','mean(TVAF)') %>% 
  dplyr::rename(med.vaf = 'median(TVAF)',sd.vaf = 'sd(TVAF)',mean.vaf = 'mean(TVAF)') %>%
  left_join(df,.) %>% 
  mutate(dev.med = (TVAF-med.vaf)/sd.vaf) %>% #tells us by how many standard deviations the VAF at the current position deviates from the median
  mutate(p.binom = ifelse(mutFreq > 9,log10(1-pbinom(TR2,readDepth,med.vaf)),-Inf))%>%   #p.binom is a measure for the likelihood to get these number of variant reads TR2 (or more), assuming a Bernoulli experiment with p=med.vaf
  filter(!is.na(TR2),!is.na(readDepth))%>% 
  group_by(Patient.ID,position) %>% 
  mutate(serial.mut = n()) %>%
  data.frame %>%
  mutate(hotspot = is.element(position2,hotspots)) %>% #hotspots (defined above)
  mutate(igv = paste(Chr,Start,sep=":"))%>%
  mutate(Patmut=paste(Patient.ID,position,sep="_"))# mutation found in several time points
print(Sys.time())

#correct gene labels
df$Gene[df$Gene == "U2AF1;U2AF1L5"] <- "U2AF1"
df$Gene[df$Gene == "BAX;BAX"] <- "BAX"
df$Gene[df$Gene == "DNMT3A;DNMT3A"] <- "DNMT3A"

#add tags to df
df <- left_join(df, tags, by = "mutID")

#annotate the time points for each patient
colnames(ids) <- trimws(colnames(ids))
ids$Timepoints_sum <- 0
#ids$Timepoints_sum has information on which timepoints we have (1 = only 1 (C7D1), 3 = 1 & 2 (C7D1 and 24MFU),
# 4 = 1 & 3 (C7D1 and 48MFU), 6 = all three, .5 means 0 (pretreatment) available)
for (i in ids$Patient.ID.TP) {
  filter(ids, Patient.ID == substr(i, 1, nchar(i) - 2)) %>%
    arrange ('Time Point')  -> tmp
  ids$Timepoints_sum[ids$Patient.ID.TP == i] <- sum(tmp$'Time Point')
}
rm(tmp,i)

#integrate this information into df
df <- left_join(df, ids %>% distinct(Patient.ID, Timepoints_sum),
                                by = "Patient.ID")

df[na.omit(df$Patient.ID) == 1402, ]$Timepoints_sum <- 4.5


#save as .rds in interim data folder
saveRDS(df%>%filter(!is.na(Patient.ID)), paste("data/interim/mutationcalls_", Sys.Date(), ".rds"))

##Save RData for further use
  tempdata <-ls()
  rm(list=tempdata[tempdata != "df"])
  rm(tempdata)
  
save.image('data/interim/seqdata.RData')
  
