# ==============================================================================
# Patient script -- CLL14 CHIP
#
# Author: Benjamin
#
# Description: overview on all CLL14 patients incl. unmutated
#
# Input: seqdata.filtered, ids from ids.R, PatientID_CLL14_C7D1_tx.csv
#
# Output: patients.rdata
# ==============================================================================
# Dependencies   #####
library(dplyr)
library(writexl)
library(ggalluvial)
library(ggplot2)

# Loading and preprocessing Data ----
load('data/interim/seqdata_filtered.RData')
source("src/ids.R")
trt <- read.csv("data/external/PatientID_CLL14_C7D1_tx.csv", sep = ";")

#remove data not used
rm(df.germline,df.snp, df.syn, genes, gene_colors,my_colors)

#annote the time points for each patient
colnames(ids) <- trimws(colnames(ids))
ids$Timepoints_sum <- 0
ids[ids$`Time Point` == 0, 'Time Point'] <- 0.5
#ids$Timepoints_sum has information on which timepoints we have (1 = only 1, 3 = 1 & 2,
# 4 = 1 & 3, 6 = all three, .5 means 0 available)
for (i in ids$Patient.ID.TP) {
  filter(ids, Patient.ID == substr(i, 1, nchar(i) - 2)) %>%
    arrange ('Time Point')  -> tmp
  ids$Timepoints_sum[ids$Patient.ID.TP == i] <- sum(tmp$'Time Point')
}
ids[ids$Patient.ID == 1402,10] <- 4.5
rm(tmp,i)

# Creating and editing list of all patients----
pat <- unique(left_join(trt, ids%>%select(Patient.ID, Timepoints_sum) , by = 'Patient.ID' ))

#remove excluded samples with failed sequencing (1140,1146)
pat <- pat[!(pat$Patient.ID %in% c(1140,1146)),]

save.image(("data/interim/patients.RData"))


