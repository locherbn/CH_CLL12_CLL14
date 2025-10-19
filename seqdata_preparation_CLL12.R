# ==============================================================================
# Variant filtering Script -- CLL12 CHIP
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

########   Data preparation:load variant calling table, Patient IDs-----------------------------------------------------------------
data <- read.table('data/raw/variantcalls_P3542.csv',
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE)

data <- data%>%
  mutate(Sample_run = Sample)%>%
  mutate(Sample = substr(data$Sample, nchar(data$Sample) - 5, nchar(data$Sample)))%>%
  mutate(Patient.ID = Sample)

#load run and lane data
lanes <- read_excel("data/external/Sample-Run-Assignment.xlsx")%>%
  mutate(lane = paste(Run,Lane,sep="_"))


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
                       "GTEx_V6p_tissue")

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
data <- left_join(data%>%dplyr::select(-discard_variables),
                  lanes)

##calculate mutation frequencies lane-wise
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
#clear memory space
rm(data)

#modify/add columns needed for filtering
df <- data.frame(tmp) %>% 
  unique %>%
  group_by(Patient.ID,position) %>% 
 #mutate(n.mut = n()) %>% #add column stating whether mutation is present in several samples from the same Patient.ID
  mutate(Variant_Type = ifelse(nchar(Alt)>nchar(Ref),"INS",
                        ifelse(nchar(Alt)<nchar(Ref),"DEL","SNP")))%>%  ##include whether insertion or deletion
  data.frame 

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
  mutate(Patmut=paste(Patient.ID,position,sep="_"))
print(Sys.time())

#save as .rds in interim data folder
saveRDS(df%>%filter(!is.na(Patient.ID)), paste("data/interim/mutationcalls_", Sys.Date(), ".rds"))

##Save RData for further use
  tempdata <-ls()
  rm(list=tempdata[tempdata != "df"])
  rm(tempdata)
  
save.image('data/interim/seqdata.RData')
  
