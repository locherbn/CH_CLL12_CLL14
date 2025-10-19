# ==============================================================================
# Patient script -- CLL14 CHIP
#
# Author: Benjamin
#
# Description: CH variant at C7D1 detection in Screening MRD/C1D1 samples
#
# Input: seqdata_filtered.Data, patients.RData, Bam files
#
# Output: Table with detection level of C7D1 variants at C1D1 ch_detection.xlsx
# ==============================================================================
# Dependencies   #####
library(dplyr)
library(writexl)
library(readxl)
library(ggalluvial)
library(ggplot2)
library(Rsamtools)
library(GenomicRanges)

# Loading Data ----
load('data/interim/patients.RData')
load('data/interim/seqdata_filtered.RData')

#assign data frames----
pat%>%
  filter(Timepoints_sum %in% c(1.5, 3.5, 4.5, 6.5))%>%
  .$Patient.ID-> pat0 #patients with timepoint 0 available

df.somatic.hotspots %>%
  filter(Timepoint == 1)%>%
  filter(chclass == "m-CH")%>%
  filter(Patient.ID %in% pat0)-> df.somatic.ch.0_1 #filtered m-CH variants in timepoint 1 of patients with timepoint 0 available

unique(df.somatic.ch.0_1$Patmut) -> patmut0.1 #Patmut of these variants

df.somatic.hotspots %>%
  filter(Timepoint == 0.5)%>%
  filter(Patmut %in% patmut0.1) -> df.somatic.ch.0_0 #filtered CH variants in timepoint 0 of patients with timepoint 0 available

df.somatic.plus %>%
  filter(Timepoint == 0.5)%>%
  filter(Patmut %in% patmut0.1) -> df.somatic.plus.0_0 #called CH variants in timepoint 0 of patients with timepoint 0 available

#df.somatic.ch.0_1$det: highest detection level in timepoint 0 of CH variants found in timepoint 1
df.somatic.ch.0_1$det <- NA
df.somatic.ch.0_1[df.somatic.ch.0_1$Patmut %in% df.somatic.ch.0_0$Patmut, 'det'] <-  "filtered"
df.somatic.ch.0_1[is.na(df.somatic.ch.0_1$det) & df.somatic.ch.0_1$Patmut %in% df.somatic.plus.0_0$Patmut, 'det'] <-  "called"

#check number of reads in bam files for non-called SNVs: ----
df.somatic.ch.0_1%>%
  filter(is.na(det))%>%
  filter(nchar(Ref)==nchar(Alt))-> df.bam.snv #df.bam.snv: not called SNVs => check BAMs

for (mut in df.bam.snv$mutID) {

tmp <- df.somatic.ch.0_1%>%
  filter(mutID == mut)
print(mut)
bamFile <- Rsamtools::BamFile(paste0("/BAM files/Run3_bams/CLL_",tmp$Patient.ID[1],"_0.realigned.bam"))
params_pileup <- Rsamtools::PileupParam(max_depth= 1E6,
                                        include_deletions = TRUE,
                                        include_insertions = TRUE)
gr <-  GRanges(seqnames = tmp$Chr[1],
               ranges = IRanges(start =c(tmp$Start[1]), end = c(tmp$End[1])))
params_scan <- ScanBamParam(which = gr, what = scanBamWhat())
tmp_info <- pileup(bamFile, scanBamParam = params_scan, pileupParam = params_pileup)

#put depth into df.somatic.ch.0_1
df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'depth'] <- sum(tmp_info$count)

#put reads into df.somatic.ch.0_1
df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Ref+'] <- tmp_info[tmp_info$strand == "+" & tmp_info$nucleotide == tmp$Ref[1], 'count']
df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Ref-'] <- tmp_info[tmp_info$strand == "-" & tmp_info$nucleotide == tmp$Ref[1], 'count']

if (any (tmp_info$strand == "+" & tmp_info$nucleotide == tmp$Alt[1])) {
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt+'] <- tmp_info[tmp_info$strand == "+" & tmp_info$nucleotide == tmp$Alt[1], 'count']
}
else
{
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt+'] <- 0
}
if (any (tmp_info$strand == "-" & tmp_info$nucleotide == tmp$Alt[1])) {
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt-'] <- tmp_info[tmp_info$strand == "-" & tmp_info$nucleotide == tmp$Alt[1], 'count']
}
else
{
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt-'] <- 0
}
}
rm(df.bam.snv)
#check number of reads in bam files for non-called insertions: ----
df.somatic.ch.0_1%>%
  filter(is.na(det))%>%
  filter(nchar(Ref)<nchar(Alt))-> df.bam.ins #df.bam.ins: not called insertions => check BAMs

for (mut in df.bam.ins$mutID) {

  tmp <- df.somatic.ch.0_1%>%
    filter(mutID == mut)
  print(mut)
  bamFile <- Rsamtools::BamFile(paste0("/BAM files/Run3_bams/CLL_",tmp$Patient.ID[1],"_0.realigned.bam"))
  params_pileup <- Rsamtools::PileupParam(max_depth= 1E6,
                                          include_deletions = TRUE,
                                          include_insertions = TRUE)
  gr <-  GRanges(seqnames = tmp$Chr[1],
                 ranges = IRanges(start =c(tmp$Start[1]), end = c(tmp$End[1])))
  params_scan <- ScanBamParam(which = gr, what = scanBamWhat())
  tmp_info <- pileup(bamFile, scanBamParam = params_scan, pileupParam = params_pileup)

  #put depth into df.somatic.ch.0_1
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'depth'] <- sum(tmp_info$count)

  #put reads into df.somatic.ch.0_1
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Ref+'] <- tmp_info[tmp_info$strand == "+" & tmp_info$nucleotide == tmp$Ref[1], 'count']
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Ref-'] <- tmp_info[tmp_info$strand == "-" & tmp_info$nucleotide == tmp$Ref[1], 'count']

  if (any (tmp_info$strand == "+" & tmp_info$nucleotide == "+")) {
    df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt+'] <- tmp_info[tmp_info$strand == "+" & tmp_info$nucleotide == "+", 'count']
  }
  else
  {
    df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt+'] <- 0
  }
  if (any (tmp_info$strand == "-" & tmp_info$nucleotide == "+")) {
    df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt-'] <- tmp_info[tmp_info$strand == "-" & tmp_info$nucleotide == "+", 'count']
  }
  else
  {
    df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt-'] <- 0
  }
}

rm(df.bam.ins)

#check number of reads in bam files for non-called deletions: ----
df.somatic.ch.0_1%>%
  filter(is.na(det))%>%
  filter(nchar(Ref)>nchar(Alt))-> df.bam.del #df.bam.del: not called insertions => check BAMs

for (mut in df.bam.del$mutID) {
  
  tmp <- df.somatic.ch.0_1%>%
    filter(mutID == mut)
  print(mut)
  bamFile <- Rsamtools::BamFile(paste0("/BAM files/Run3_bams/CLL_",tmp$Patient.ID[1],"_0.realigned.bam"))
  params_pileup <- Rsamtools::PileupParam(max_depth= 1E6,
                                          include_deletions = TRUE,
                                          include_insertions = TRUE)
  gr <-  GRanges(seqnames = tmp$Chr[1],
                 ranges = IRanges(start =c(tmp$Start[1]+1), end = c(tmp$Start[1])+1)) #we look at Start+1 (not taking into account the small differences in depth btwn the positions next to each other)
  params_scan <- ScanBamParam(which = gr, what = scanBamWhat())
  tmp_info <- pileup(bamFile, scanBamParam = params_scan, pileupParam = params_pileup)
  
  #put depth into df.somatic.ch.0_1
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'depth'] <- sum(tmp_info$count)
  
  #put reads into df.somatic.ch.0_1
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Ref+'] <- tmp_info[tmp_info$strand == "+" & tmp_info$nucleotide == substr(tmp$Ref[1],2,2), 'count'] #use substr here to get Start+1 base
  df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Ref-'] <- tmp_info[tmp_info$strand == "-" & tmp_info$nucleotide == substr(tmp$Ref[1],2,2), 'count']
  
  if (any (tmp_info$strand == "+" & tmp_info$nucleotide == "-")) {
    df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt+'] <- tmp_info[tmp_info$strand == "+" & tmp_info$nucleotide == "-", 'count']
  }
  else
  {
    df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt+'] <- 0
  }
  if (any (tmp_info$strand == "-" & tmp_info$nucleotide == "-")) {
    df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt-'] <- tmp_info[tmp_info$strand == "-" & tmp_info$nucleotide == "-", 'count']
  }
  else
  {
    df.somatic.ch.0_1[df.somatic.ch.0_1$mutID == mut, 'Alt-'] <- 0
  }
}

rm(tmp, tmp_info,params_pileup,params_scan, df.bam.del,gr,bamFile, mut, pat0, patmut0.1)

#VAF and det info completion ----
#calculate VAF from BAM data
df.somatic.ch.0_1$bamVAF <- (df.somatic.ch.0_1$`Alt+` + df.somatic.ch.0_1$`Alt-`)/df.somatic.ch.0_1$depth

#add det info
df.somatic.ch.0_1[!is.na(df.somatic.ch.0_1$bamVAF) &
                df.somatic.ch.0_1$bamVAF == 0 , 'det'] <- "not detected"
df.somatic.ch.0_1[!is.na(df.somatic.ch.0_1$bamVAF) &
                    df.somatic.ch.0_1$bamVAF != 0 , 'det'] <- "consensus reads"

table(df.somatic.ch.0_1$det)

#create barplot for df.somatic.ch.0_1$det ----

df.plot <- data.frame(
  detlevel = c("filtered", "called", "consensus reads", "not detected"),
  count = c(
    sum(df.somatic.ch.0_1$det == "filtered"),
    sum(df.somatic.ch.0_1$det == "called"),
    sum(df.somatic.ch.0_1$det == "consensus reads"),
    sum(df.somatic.ch.0_1$det == "not detected")
  )
) 

df.plot$detlevel <- factor(df.plot$detlevel, levels = c("filtered", "called", "consensus reads", "not detected"))

ggplot(data = df.plot, aes(x = "", y = count, fill = detlevel)) +
  geom_col() +
  geom_text(aes(label = scales::percent(count / sum(count), accuracy = 1)), 
            position = position_stack(vjust = 0.5), color = "black") +
  scale_fill_manual(values = c("filtered" = "#1f78b4", "called" = "#4EB84E", "consensus reads" = "#FFB366", "not detected" = "#FF9999"),
                                        labels = c("Filtered", "Called", "Consensus Reads", "Not Detected")) +
  labs(title = "Detection of C7D1 mCH Variants
at Screening/C1D1 (n=180)", x = "", y = "Count", fill = "Detection Level") +
  theme_minimal()+
  theme(axis.title.x = element_blank(),
                 axis.title.y = element_blank(),
                 plot.title = element_text(face = "bold", margin = margin(b = 20), size = 17),
                 legend.title = element_text(face = "bold", size = 15),
                 legend.text = element_text(size=13))->CHdet

png(paste0("output/figures/CHdetection/CHdet.png"),width=5,height=8,units="in",res=250)
print(CHdet)
dev.off()

#all variants
write_xlsx(df.somatic.ch.0_1,paste("output/ch_detection.xlsx"))

  