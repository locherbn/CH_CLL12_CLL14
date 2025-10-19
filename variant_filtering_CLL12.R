# ==============================================================================
# Variant filtering Script CLL CHIP -- CLL12 CHIP
#
# Author: Max & Klara, modified: Rike, Benjamin
#
# Description: from variantcalls to excel list of filtered results
#
# Input: seqdata, hotspots
#
# Output: Excel list of filtered, annotated results
#
# ==============================================================================
########   Dependencies   #####
library(dplyr)
library(stringr)
library(reshape)
library(tidyr)
library(readxl)
library(writexl)
library(reshape2)

########  Load preprocessed sequencing data
load('data/interim/seqdata.RData')

df.unfiltered <- df

##load hotspot data (same as in CLL14)
load('data/interim/hotspots.RData')

########   FILTERING CH calls------------------------------------------------------------
# filter criteria
#functional criteria
df %>%
  filter(ExonicFunc != "synonymous SNV") %>%
  filter(Func == "exonic"|Func == "splicing"|Func == "exonic;splicing") %>%
  dplyr::select(mutID) %>% mutate(mutID = as.character(mutID)) -> mutID.func

## read count criteria
df %>%
  filter(readDepth >= 50, TR2 >= 30, TVAF >= 0.01) %>%      #min 50 reads, min 30 tumor reads, min VAF 1%
  dplyr::select(mutID) -> mutID.count

## quality criteria
df %>%
  filter(FisherScore < 20) %>%
  filter(StrandBalance1 != 1 & StrandBalance1 != 0) %>% 
  filter(StrandBalance2 != 1 & StrandBalance2 != 0) %>%     #filter out mutations only seen on one strand
  dplyr::select(mutID)-> mutID.qual 

## mutation call frequency criteria (lane-wise!)
#initialize mutID.freq
mutID.freq <- data.frame(mutID = character(0), stringsAsFactors = FALSE)

#positions that are true (manually checked) if TVAF>0.02 and TVAF > med.vaf+(2*sd.vaf) and StrandBalance2>0.3 & StrandBalance2<0.7
# despite mutFreq>0.2 (artifacts at low VAF):
rescuepos <- c("chr11_108325416_108325416_C_T", "chr2_25240315_25240315_G_A", "chr2_25240439_25240439_G_A", "chr2_25240692_25240693_GC_G",
               "chr20_32434638_32434638_A_AG", "chr22_28694073_28694073_G_A", "chr4_105234621_105234621_G_GA", "chr6_44265001_44265005_TGTAA_T",
               "chr9_136496196_136496198_CAG_C", "chrX_15823107_15823113_CAGCCGG_C")

for (i in unique(df$lane)) {
  print(i)
  temp <- filter(df, lane == i)
  print(0.2*length(unique(temp$Sample)))
  temp %>% 
  filter(AF<0.01) %>%  #removes variants frequently listed in data bases (seq errors)
  filter(mutFreq < 0.2*length(unique(temp$Sample)) | #either low mutfreq
           (TVAF > med.vaf+(2*sd.vaf) & TVAF>0.02 & StrandBalance2>0.3 & StrandBalance2<0.7 & position %in%rescuepos)) %>% #or all of these criteria (manually checked)
  dplyr::select(mutID) -> mutID.freqtemp
  mutID.freq <- full_join(mutID.freq,mutID.freqtemp)
}
rm(temp,i, rescuepos)

## rescue hotspots
df %>%
  left_join(.,mm_hotspots)%>%
  filter(FisherScore < 20) %>%
  filter(StrandBalance1 != 1 & StrandBalance1 != 0) %>%
  filter(StrandBalance2 != 1 & StrandBalance2 != 0) %>%     #filter out mutations only seen on one strand
  filter(TR2 > 9) %>%
  filter(TVAF >0.005) %>%
  filter(MM_hotspot)%>%
  filter(!snp)%>%
  dplyr::select(mutID)-> mutID.hotspots


## rescue known CHIP mutations with weakened quality criteria
df %>% filter(ChipPub != "") -> mutID.CHIP
df %>%
  filter(FisherScore < 20) %>%
  filter(StrandBalance1 != 1 & StrandBalance1 != 0) %>%
  filter(StrandBalance2 != 1 & StrandBalance2 != 0) %>%     #filter out mutations only seen on one strand
  filter(TR2 > 9) %>%
  filter(TVAF > 0.005) %>%
  dplyr::select(mutID)-> mutID.CHIP.qual

#filtering
##somatic variants
inner_join(mutID.func,mutID.count) %>% 
  inner_join(.,mutID.freq) %>%
  inner_join(.,mutID.qual) %>% 
  inner_join(.,df)%>%
  full_join(.,inner_join(df,inner_join(mutID.CHIP,mutID.CHIP.qual))) %>%
  full_join(.,inner_join(df,mutID.hotspots))%>%
  filter(ExonicFunc != "synonymous SNV") %>%
  filter(snp == FALSE) %>%
  filter(germline == FALSE) -> df.somatic.hotspots #%>%

inner_join(mutID.func,mutID.count) %>% 
  inner_join(.,mutID.freq) %>% 
  inner_join(.,mutID.qual) %>% 
  inner_join(.,df) %>% 
  filter(ExonicFunc != "synonymous SNV") %>%
  filter(snp == FALSE) %>%
  filter(germline == FALSE)-> df.somatic #%>%

##SNPs
inner_join(mutID.count,mutID.qual) %>% 
  inner_join(.,df) %>% 
  filter(snp == TRUE) -> df.snp

## our germline
inner_join(mutID.count, mutID.qual) %>% 
  inner_join(., df) %>%
  filter(germline == TRUE) -> df.germline

##Synonymous somatic SNV
inner_join(mutID.count,mutID.freq) %>% 
  inner_join(.,mutID.qual) %>% 
  inner_join(.,df) %>% 
  full_join(.,inner_join(df,mutID.CHIP)) %>% 
  filter(snp == FALSE) %>%
  filter(germline == FALSE) %>%
  filter(ExonicFunc == "synonymous SNV") -> df.syn

rm(mutID.CHIP)+
rm(mutID.CHIP.qual)+
rm(mutID.freq)+
rm(mutID.func)+
rm(mutID.hotspots)+
rm(mutID.freqtemp)

########   Annotate Mutations that are called as two #####
#read depth etc. taken from the deletion
  
df.corr <- df.somatic.hotspots%>%
  filter(Patient.ID == 119698)

DNMT3A.new <- df.corr%>%
  filter(mutID == "119698_chr2_25244277_25244296_TAATGGCTGCCTGGGCAGCC_T")%>%
  mutate(mutID = "119698_chr2_25244277_25244296_TAATGGCTGCCTGGGCAGCCC_TT")%>%
  mutate(End = 25244297)%>%
  mutate(Ref = "TAATGGCTGCCTGGGCAGCCC")%>%
  mutate(Alt = "TT")%>%
  mutate(AAChange = "DNMT3A:NM_001320893:exon10:c.1253_1273delinsAA:p.G418Efs, #do not agree with length of reading frame openness (74* in wrong annotation), so for now, removed this number for the correct annotation
         DNMT3A:NM_153759:exon11:c.1142_1162delinsAA:p.G381Efs,
         DNMT3A:NM_022552:exon15:c.1709_1729delinsAA:p.G570Efs,
         DNMT3A:NM_175629:exon15:c.1709_1729delinsAA:p.G570Efs") %>%
  mutate(position = paste(Chr,Start,End,Ref,Alt,sep="_"))%>%
  mutate(position2 = paste(Chr,Start,End,sep="_"))%>%
  mutate(mutID = paste(Sample,position,sep="_")) %>%
  mutate(freqID = paste(position,AAChange,sep=":"))%>%
  mutate(igv = paste(Chr,Start,sep=":"))%>%
  mutate(Patmut=paste(Patient.ID,position,sep="_"))  
           
df.select <- df.somatic%>%
  filter(mutID != "119698_chr2_25244277_25244296_TAATGGCTGCCTGGGCAGCC_T")%>%
  filter(mutID != "119698_chr2_25244297_25244297_C_T")

df.select.hs <- df.somatic.hotspots%>%
  filter(mutID != "119698_chr2_25244277_25244296_TAATGGCTGCCTGGGCAGCC_T")%>%
  filter(mutID != "119698_chr2_25244297_25244297_C_T")

df.somatic <- data.frame(rbind(df.select, DNMT3A.new))
df.somatic.hotspots <- data.frame(rbind(df.select.hs, DNMT3A.new))

#### Removal of germline called as variant ----

#####    Annotate Mutation Types #####
frames <- (list("somatic" = df.somatic,
                "somatic.hotspot" = df.somatic.hotspots,
                "germline" = df.germline,
                "SNP" = df.snp,
                "synonymous" = df.syn))

frames_2 <- lapply(frames, function(df){
  df$ExonicFunc[df$Func == "splicing"] <- "Splice_Site"
  df$ExonicFunc[df$ExonicFunc == "frameshift substitution" &
                  df$Variant_Type == "DEL"] <- "Frame_Shift_Del"
  df$ExonicFunc[df$ExonicFunc == "nonframeshift substitution" &
                  df$Variant_Type == "DEL"] <- "In_Frame_Del"
  
  df$ExonicFunc[df$ExonicFunc == "frameshift substitution" &
                  df$Variant_Type == "INS"] <- "Frame_Shift_Ins"
  df$ExonicFunc[df$ExonicFunc == "nonframeshift substitution" &
                  df$Variant_Type == "INS"] <- "In_Frame_Ins"
  df$ExonicFunc[df$ExonicFunc == "synonymous SNV"] <- "Silent"
  df$ExonicFunc[df$ExonicFunc == "nonsynonymous SNV"] <- "Missense_Mutation"
  df$ExonicFunc[df$ExonicFunc == "stopgain"] <- "Nonsense_Mutation"
  data.frame(df)
  }
)

df.snp <- frames_2[["SNP"]]
df.somatic <- frames_2[["somatic"]]
df.somatic.hotspots <- frames_2[["somatic.hotspot"]]
df.syn <- frames_2[["synonymous"]]
df.germline <- frames_2[["germline"]]
  
rm(frames)

filename <- paste("output/filtered_results_",Sys.Date(),".xlsx",sep="")
write_xlsx(frames_2,filename)
rm(df.corr, DNMT3A.new, chgenes, cllwes, df.gene, df.plot, geneclass, mutID.count, mutID.qual,frames_2, filename, CLL1223.SF3B1, CLL1413.TET2, SF3B1.new, TET2.new, 
   TET2.2.new, df.unfiltered, Patmut_all, p.serial.gene, pretrt, tags, gene, Patmut_CH, color_mapping, misclass,
   mm_hotspots, df.select, df.select.hs, df, mutID.count.NHL, NHL_list, NHL.germline, NHL.snp, NHL.somatic, NHL.synonymous, val, valtags)


#Color management: (aim: every Gene has the same color throughout all of the plots)

#55 genes => 55 colors
my_colors <- c("#ff6347","#ff7f0e" ,"#1f77b4", "#2ca99c", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#a1dab4", "#fdae61", "#2b83ba", "#abd1f4", "#d7191c", "#005a80", "#662506", "#f1b6da", "#fde0ef", "#005a32", "#636363", "#6baed6", "#fb6a4a", "#662506", "#fb9a99", "#cccccc", "#969696", "#b2df8a", "#f03b20", "#dfc27d", "#fb9a70", "#addd8e", "#31a354", "#6a51e9", "#fdc086", "#6a51a3", "#7fcdbb", "#c6dbef", "#9ecae1", "#de2d26", "orange", "#525252", "#fcbba1","#525225", "#ae017e", "#252525", "#00008B", "#cab2d6", "#a5bcb9", "#bdbdbd", "#636363", "#9e9ac8", "#e78ac3")
genes <- unique(df.somatic.hotspots$Gene)

gene_colors <- setNames(my_colors, genes) #named vector


save.image("data/interim/seqdata_filtered.RData")

