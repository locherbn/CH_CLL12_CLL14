# ==============================================================================
# Variant filtering Script CLL CHIP (additional timepoints for BAX, U2AF1)
#
# Author: Benjamin Locher
#
# Description: from variantcalls to excel list of filtered results
#
# Input: seqdata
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

########   set working directory #####

#Sample table:
#reg_dir <- "..."
Samples <- read_xlsx(paste0(reg_dir,"Registry_FUsamples.xlsx"),skip=1)%>%
  filter(!is.na(`DNA Tube Nr`))%>%
  dplyr::rename(Patient_ID = `Patient ID`)%>%.[,1:20]

#Pat table:
pat <- readRDS("data/interim/patients_BAX_U2AF1.rds")

########  Load preprocessed sequencing data
load('data/interim/seqdata_BAX_U2AF1.RData')

df.unfiltered <- df

##load hotspot data
load('data/interim/hotspots.RData')

#get previous variants in these patients (because of high number of same patient samples, some might get lost in the mutFreq filtering)
load('data/interim/seqdata_filtered.RData')
rm(df.germline,df.snp,df.somatic,df.somatic.plus,df.syn,df.val,mchgenes,genes,gene_colors,my_colors)
Patmut.rescue <- df.somatic.hotspots%>%
  filter(Patient.ID %in% pat$Patient.ID)%>%
  select(Patmut)%>%
  unique()

df.somatic.hotspots.prev <- df.somatic.hotspots%>%
  filter(Patient.ID %in% pat$Patient.ID) #previous mutations in these pat. used for df.somatic.plus below
rm(df.somatic.hotspots)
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

for (i in unique(df$Lane)) {
  print(i)
  temp <- filter(df, Lane == i)
  print(0.2*length(unique(temp$Sample)))
  temp %>% 
  filter(AF<0.01) %>%  #removes variants frequently listed in data bases (seq errors)
  filter(mutFreq_lane < 0.2*length(unique(temp$Sample)) | #either low mutfreq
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

##rescue Patmuts identified in other timepoints
df %>%
  filter(Patmut %in% Patmut.rescue$Patmut)%>%
  filter(FisherScore < 20) %>%
  filter(StrandBalance1 != 1 & StrandBalance1 != 0) %>%
  filter(StrandBalance2 != 1 & StrandBalance2 != 0) %>%     #filter out mutations only seen on one strand
  filter(TR2 > 9) %>%
  filter(TVAF > 0.005) %>%
  dplyr::select(mutID)-> mutID.Patmut

#filtering
##somatic variants
inner_join(mutID.func,mutID.count) %>% 
  inner_join(.,mutID.freq) %>% 
  inner_join(.,mutID.qual) %>% 
  inner_join(.,df)%>%
  full_join(.,inner_join(df,inner_join(mutID.CHIP,mutID.CHIP.qual))) %>%
  full_join(.,inner_join(df,mutID.hotspots))%>%
  full_join(.,inner_join(df,mutID.Patmut))%>%
  filter(ExonicFunc != "synonymous SNV") %>%
  filter(position != "chr19_48955713_48955713_T_TG")%>% #exclude previously in validation excluded false positive variant
  filter(snp == FALSE) %>%
  filter(germline == FALSE) -> df.somatic.hotspots

inner_join(mutID.func,mutID.count) %>% 
  inner_join(.,mutID.freq) %>% 
  inner_join(.,mutID.qual) %>% 
  inner_join(.,df) %>% 
  filter(ExonicFunc != "synonymous SNV") %>%
  filter(position != "chr19_48955713_48955713_T_TG")%>% #exclude previously in validation excluded false positive variant
  filter(snp == FALSE) %>%
  filter(germline == FALSE) -> df.somatic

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
rm(mutID.freqtemp)+
rm(Patmut.rescue)

########   Annotate Mutations that are called as two #####
#load mutation annotation
source("src/complex_mutation_annotaion.R")

TET2.new <- df.somatic%>%
  filter(Start == CLL1413.TET2$POS)%>%
  mutate(Ref = "TAC")%>%
  mutate(Alt = "TT")%>%
  mutate(End = Start -1 + nchar(Ref))%>%
  mutate(AAChange = "TET2:NM_001127208:exon3:c.3138_3140delinsTT:p.T1047Ffs*8,TET2:NM_017628:exon3:c.3138_3140delinsTT:p.T1047Ffs*8")%>%
  mutate(position = paste(Chr,Start,End,Ref,Alt,sep="_"))%>%  #mutation position with basechange
  mutate(position2 = paste(Chr,Start,End,sep="_"))%>%         #mutation position without basechange
  mutate(mutID = paste(Sample,position,sep="_")) %>%          #mutation id (here we use Sample_orig, because it is unique)
  mutate(freqID = paste(position,AAChange,sep=":"))%>%
  mutate(igv = paste(Chr,Start,sep=":"))%>%
  mutate(Patmut=paste(Patient.ID,position,sep="_"))


df.select <- df.somatic%>%
  filter(Start != "105237080")%>%
  filter(Start != "105237082")

df.select.hs <- df.somatic.hotspots%>%
  filter(Start != "105237080")%>%
  filter(Start != "105237082")

df.somatic <- data.frame(rbind(df.select, TET2.new))
df.somatic.hotspots <- data.frame(rbind(df.select.hs, TET2.new))

##### Rescue of serial df.somatic.hotspots mutations in df.somatic.plus, including tp from previous runs #####
df.somatic.hotspots.prev$Lane <- as.character(df.somatic.hotspots.prev$Lane)
df.somatic.hotspots.merged <- bind_rows(df.somatic.hotspots, df.somatic.hotspots.prev)
df.somatic.hotspots.merged%>%
  .$Patmut%>%
  unique() -> Patmut_all

#need to load previous variant calls to rescue
df.new <- df
load('data/interim/seqdata.RData')
df$Lane <- as.character(df$Lane)
df <- left_join(df,pat, by = "Patient.ID")
df.merged <- bind_rows(df.new,df)

TET2.prev <- df%>%
  filter(position == "chr4_105237080_105237081_TA_T")%>%
  mutate(Ref = "TAC")%>%
  mutate(Alt = "TT")%>%
  mutate(End = Start -1 + nchar(Ref))%>%
  mutate(AAChange = "TET2:NM_001127208:exon3:c.3138_3140delinsTT:p.T1047Ffs*8,TET2:NM_017628:exon3:c.3138_3140delinsTT:p.T1047Ffs*8")%>%
  mutate(position = paste(Chr,Start,End,Ref,Alt,sep="_"))%>%  #mutation position with basechange
  mutate(position2 = paste(Chr,Start,End,sep="_"))%>%         #mutation position without basechange
  mutate(mutID = paste(Sample,position,sep="_")) %>%          #mutation id (here we use Sample_orig, because it is unique)
  mutate(freqID = paste(position,AAChange,sep=":"))%>%
  mutate(igv = paste(Chr,Start,sep=":"))%>%
  mutate(Patmut=paste(Patient.ID,position,sep="_"))

df.merged%>%
  filter(Patmut %in% Patmut_all) -> df.somatic.plus #rescue: contains all mutations that at least at one time point got through the filtering

df.somatic.plus <- data.frame(bind_rows(TET2.new, TET2.prev, df.somatic.plus)) # this is necessary because they are still wrongly annotated in df.somatic.plus. no rescue needed because these mutations are not present at <0.5% VAF
names(df.somatic.plus) <- gsub("^X+", "", names(df.somatic.plus))#previous step introduces Xs in col names

##remove library prep info
df.somatic.plus <- df.somatic.plus%>%
  dplyr::select(!(Quantus.Qubit.concentration..ng.µl.:Library.ID....plate.number_well.))%>%
  dplyr::select(!(Index:Library.concentration.before.pooling..ng.ul..Quantus.Qubit))

df.somatic.hotspots.merged <- df.somatic.hotspots.merged%>%
  dplyr::select(!(Quantus.Qubit.concentration..ng.µl.:Library.ID....plate.number_well.))%>%
  dplyr::select(!(Index:Library.concentration.before.pooling..ng.ul..Quantus.Qubit))

rm(TET2.new, TET2.prev)
#### Annotate VAFs of all timepoints in df.somatic.plus ####

#Preparation
df.somatic.plus$Visite[is.na(df.somatic.plus$Visite)] <- df.somatic.plus$Visit[is.na(df.somatic.plus$Visite)]
df.somatic.plus$Visite[df.somatic.plus$Visite == "24MONTHSFU"] <- "24M"
df.somatic.plus$Visite[df.somatic.plus$Visite == "48MONTHSFU"] <- "48M"
df.somatic.plus$Visite[df.somatic.plus$Visite == "C7D1"] <- "C7"
df.somatic.plus$Visite[df.somatic.plus$Visite == "Screening_MRD"] <- "C1"

df.somatic.plus$VAF84M <- NA
df.somatic.plus$VAF78M <- NA
df.somatic.plus$VAF72M <- NA
df.somatic.plus$VAF66M <- NA
df.somatic.plus$VAF60M <- NA
df.somatic.plus$VAF54M <- NA
df.somatic.plus$VAF48M <- NA
df.somatic.plus$VAF42M <- NA
df.somatic.plus$VAF36M <- NA
df.somatic.plus$VAF30M <- NA
df.somatic.plus$VAF24M <- NA
df.somatic.plus$VAF18M <- NA
df.somatic.plus$VAF15M <- NA
df.somatic.plus$VAF12M <- NA
df.somatic.plus$VAF09M <- NA
df.somatic.plus$VAF06M <- NA
df.somatic.plus$VAFC12 <- NA
df.somatic.plus$VAFC7 <- NA
df.somatic.plus$VAFC1 <- NA

visits <- c("84M", "78M", "72M", "66M", "60M", "54M", "48M", "42M", "36M", 
            "30M", "24M", "18M", "15M", "12M", "09M", "06M", "C12", "C7", "C1")

for (mut in unique(df.somatic.plus$Patmut)){
  df.somatic.plus%>%
    filter(Patmut == mut) -> df.mut
  
  for (visit in visits) {
    if (is.element(visit, df.mut$Visite)) {
      df.somatic.plus[df.somatic.plus$Patmut == mut, paste("VAF", visit, sep = "")] <- df.mut[df.mut$Visite == visit, "TVAF"]
    }
    if(df.mut[[1,visit]] & !is.element(visit,df.mut$Visite)){
      df.somatic.plus[df.somatic.plus$Patmut == mut, paste("VAF", visit, sep = "")] <- 0} 
    }
}
rm(mut, df.mut)
rm(CLL1223.SF3B1,CLL1413.TET2, df, df.merged, df.new, df.unfiltered)

#add CLL driver genes to df.somatic.plus (Knisbacher, Robbe Nat Genetics)
cllwes <- read_xlsx('data/external/CLLgenes_WES.xlsx')
cllwes <- pivot_wider(cllwes, id_cols = Gene, names_from = Paper, values_from = Paper)
cllwes$Knisbacher <- !is.na(cllwes$Knisbacher)
cllwes$Robbe <- !is.na(cllwes$Robbe)
cllwes$cllwes <- cllwes$Knisbacher | cllwes$Robbe
df.somatic.plus <- left_join(df.somatic.plus, cllwes, by="Gene")
df.somatic.plus$cllwes <- !is.na(df.somatic.plus$cllwes)

#add M-CH genes to df.somatic.plus
mchgenes <- read_xlsx('data/external/CHGenes_Belove.xlsx')
mchgenes <- rbind(mchgenes, data.frame(Gene = "ZRSR2")) #without L-CH and T-CH
mchgenes$mchgenes <- TRUE
df.somatic.plus <- left_join(df.somatic.plus, mchgenes, by="Gene")
df.somatic.plus$mchgenes <- !is.na(df.somatic.plus$mchgenes)

names(df.somatic.plus)[names(df.somatic.plus) == 'Time.Point'] <- 'Timepoint'

#remove Xs from column names:
names(df.somatic) <- gsub("^X+", "", names(df.somatic))
names(df.somatic.hotspots) <- gsub("^X+", "", names(df.somatic.hotspots))

#####    Annotate Mutation Types #####
frames <- (list("somatic" = df.somatic,
                "somatic.hotspot" = df.somatic.hotspots,
                "germline" = df.germline,
                "SNP" = df.snp,
                "synonymous" = df.syn,
                "somatic.plus" = df.somatic.plus))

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
df.somatic.plus <- frames_2[["somatic.plus"]]
  
rm(frames)

filename <- paste("output/filtered_results_FU_",Sys.Date(),".xlsx",sep="")
write_xlsx(frames_2,filename)
rm(cllwes, mutID.count, mutID.qual,frames_2, filename, Patmut_all,
   mm_hotspots, df.select, df.select.hs, visit, visits, reg_dir,mutID.Patmut)

#remove Xs from column names:
names(df.somatic) <- gsub("^X+", "", names(df.somatic))
names(df.somatic.hotspots) <- gsub("^X+", "", names(df.somatic.hotspots))
names(df.somatic.plus) <- gsub("^X+", "", names(df.somatic.plus))

#Color management: (aim: every Gene has the same color throughout all of the plots)

#55 genes => 55 colors
my_colors <- c("#ff6347","#ff7f0e" ,"#1f77b4", "#2ca99c", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#a1dab4", "#fdae61", "#2b83ba", "#abd1f4", "#d7191c", "#005a80", "#662506", "#f1b6da", "#fde0ef", "#005a32", "#636363", "#6baed6", "#fb6a4a", "#662506", "#fb9a99", "#cccccc", "#969696", "#b2df8a", "#f03b20", "#dfc27d", "#fb9a70", "#addd8e", "#31a354", "#6a51e9", "#fdc086", "#6a51a3", "#7fcdbb", "#c6dbef", "#9ecae1", "#de2d26", "orange", "#525252", "#fcbba1","#525225", "#ae017e", "#252525", "#00008B", "#cab2d6", "#a5bcb9", "#bdbdbd", "#636363", "#9e9ac8", "#e78ac3")
genes <- unique(df.somatic.hotspots$Gene)

gene_colors <- setNames(my_colors, genes) #named vector

save.image("data/interim/seqdata_filtered_FU.RData")

