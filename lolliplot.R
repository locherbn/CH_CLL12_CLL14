# ______________________________________________________________________________
# CH in DELCODE
#
# Author: Klara, modified: Rike, Benjamin
#
# Description: Lolliplot BAX
#
# Input: df.filtered and df.filtered_FU
#
# Output: Lolliplot BAX
# 
# ______________________________________________________________________________
# Load necessary libraries
library(tidyr)
library(dplyr)
library(stringr)
library(maftools)

# ______________________________________________________________________________
##### Preparation ####

########  Load workingdata
load('data/interim/seqdata_filtered.RData')
df.somatic.plus.old <- df.somatic.plus
load('data/interim/seqdata_filtered_FU.RData')
df.somatic.plus      <- df.somatic.plus      %>% mutate(Patient.ID = as.character(Patient.ID))
df.somatic.plus.old  <- df.somatic.plus.old  %>% mutate(Patient.ID = as.character(Patient.ID))
df.somatic.plus  <- df.somatic.plus  %>% mutate(Lane = as.character(Lane))
df.somatic.plus.old  <- df.somatic.plus.old  %>% mutate(Lane = as.character(Lane))
df.somatic.plus <- bind_rows(df.somatic.plus, df.somatic.plus.old)

df.somatic.plus%>%
  filter(Gene == "BAX")%>%
  distinct(Patmut, .keep_all = TRUE)%>%
  select(mutID,Sample, ExonicFunc,Chr,Start,End,Ref,Alt,AAChange, Variant_Type)%>%
  separate(.,AAChange,
           sep=",",
           into = c("transcript1", "transcript2", "transcript3", "transcript4", 
                    "transcript5","transcript6", "transcript7", "transcript8"),
           remove=FALSE,
           convert=FALSE,
           extra = "merge",
           fill = "right") -> AAchange


AAchange %>%
  rowwise() %>%
  mutate(NM_138761 = first(na.omit(c_across(starts_with("transcript")
                                            )[str_detect(c_across(starts_with("transcript")), 
                                                                                "^BAX:NM_138761")]))) %>%
  mutate(NM_004324 = first(na.omit(c_across(starts_with("transcript")
                                            )[str_detect(c_across(starts_with("transcript")), 
                                                                                  "^BAX:NM_004324")]))) %>%
  ungroup()%>%
  mutate(NM_138761 = ifelse(is.na(NM_138761), NM_004324, NM_138761))%>%
  separate(.,NM_138761,
           into=c("gene","transcript_name","exon","cDNAchange","amino_acid_change"),
           sep = ":",
           remove = TRUE,
           convert = FALSE)%>%
  mutate(AA_pos = as.character(amino_acid_change))%>%
  separate(.,AA_pos,
           into=c("p","AA_pos1"),
           sep = "p.",
           remove = TRUE,
           convert = FALSE)%>%
  separate(.,AA_pos1,
           into=c("AA_pos2","rest"),
           sep = "fs",
           remove = TRUE,
           convert = FALSE)%>%
  mutate(AA_position = extract_numeric(AA_pos2))%>%
  dplyr::select(gene,amino_acid_change,AA_position,Sample,ExonicFunc,
                Chr,Start,End,Ref,Alt, Variant_Type)->df.lolli

###### with MAFtools ####

names(df.lolli) <- c(
  "Hugo_Symbol",
  "Protein_Change",
  "AA_Position",
  "Tumor_Sample_Barcode",
  "Variant_Classification",
  "Chromosome",
  "Start_Position",
  "End_Position",
  "Reference_Allele",
  "Tumor_Seq_Allele2",
  "Variant_Type"
)

maf <- read.maf(maf = df.lolli)

pdf("BAXlolli_maftools_2.pdf", width = 10, height = 6)
lollipopPlot(
  maf = maf,
  gene = 'BAX',
  refSeqID = "NM_138761",
  AACol = 'Protein_Change',
  showMutationRate = FALSE,
  cBioPortal = FALSE,
  showDomainLabel = FALSE,
  labelPos = c(61, 69, 89,115, 134, 159, 164, 184, 187),
  repel = TRUE,
  defaultYaxis = TRUE,
  collapsePosLabel = FALSE,
  legendTxtSize = 1.2,
  pointSize = 2,
  axisTextSize = c(1.2,1.2),
  colors = c("Frame_Shift_Ins"="#009E73", 
             "Frame_Shift_Del"="#CC79A7", 
             "Missense_Mutation" = "#0072B2", 
              "Nonsense_Mutation"="#D55E00")
)
dev.off()

