# ==============================================================================
# Variant filtering Script CLL14 CHIP
#
# Author: Max & Klara, modified: Rike, Benjamin
#
# Description: Variant filter script
#
# Input: seqdata, hotspots, validation data, MRD data
#
# Output: Excel list of filtered, annotated variants, NHL results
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

names(df)[names(df) == 'Time.Point'] <- 'Timepoint'
df.unfiltered <- df

##load hotspot data
load('data/interim/hotspots.RData')

#load validation data and add valvaf
load('data/interim/validation_data.RData')

df <- left_join(df, select(df.val, mutID, valVAF), by = "mutID")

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

#TVAF cutoff of 0.005 for NHL samples (other project)
df %>%
  filter(readDepth >= 50, TR2 >= 30, TVAF >= 0.005) %>%      #min 50 reads, min 30 tumor reads, min VAF 0.5%
  dplyr::select(mutID) -> mutID.count.NHL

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

#rescue mutations previously tagged true (validated)
df %>%
  filter(tag=="true")%>%
  dplyr::select(mutID)-> mutID.tag.true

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
  filter(germline == FALSE) %>%
  full_join(inner_join(df, mutID.tag.true))%>% #include mutations tagged true
  filter(tag == "true" | is.na(tag))-> df.somatic.hotspots

inner_join(mutID.func,mutID.count) %>% 
  inner_join(.,mutID.freq) %>% 
  inner_join(.,mutID.qual) %>% 
  inner_join(.,df) %>% 
  filter(ExonicFunc != "synonymous SNV") %>%
  filter(snp == FALSE) %>%
  filter(germline == FALSE)%>%
  full_join(filter(inner_join(df, mutID.tag.true), TVAF > 0.01))%>% #include mutations tagged true if above 1%
  filter(tag == "true" | is.na(tag)) -> df.somatic

#somatic variants NHL project
inner_join(mutID.func,mutID.count.NHL) %>% 
  inner_join(.,mutID.freq) %>% 
  inner_join(.,mutID.qual) %>% 
  inner_join(.,df) %>% 
  filter(ExonicFunc != "synonymous SNV") %>%
  filter(snp == FALSE) %>%
  filter(germline == FALSE)%>%
  filter(NHL)-> NHL.somatic

#no need for hotspot rescue for NHL (doesn't add variants)

##SNPs
inner_join(mutID.count,mutID.qual) %>% 
  inner_join(.,df) %>% 
  filter(snp == TRUE) -> df.snp

##germlines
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
rm(mutID.tag.true)

# Annotate Mutations that are called as two ----
#load mutation annotation
source("src/complex_mutation_annotaion.R")

SF3B1.new <- df.somatic%>%
  filter(Start == CLL1223.SF3B1$POS)%>%
  mutate(Ref = CLL1223.SF3B1$REF)%>%
  mutate(Alt = CLL1223.SF3B1$ALT)%>%
  mutate(End = Start -1 + nchar(Ref))%>%
  mutate(AAChange = "SF3B1:NM_012433:exon15:c.GGAC2105_2108CGAA:p.RT703_704PN")%>%
  mutate(position = paste(Chr,Start,End,Ref,Alt,sep="_"))%>%  #mutation position with basechange
  mutate(position2 = paste(Chr,Start,End,sep="_"))%>%         #mutation position without basechange
  mutate(mutID = paste(Sample,position,sep="_")) %>%          #mutation id (here we use Sample_orig, because it is unique)
  mutate(freqID = paste(position,AAChange,sep=":"))%>%
  mutate(igv = paste(Chr,Start,sep=":"))%>%
  mutate(Patmut=paste(Patient.ID,position,sep="_"))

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

TET2.2.new <- df.somatic%>%
  filter(Start == 105235250)%>%
  mutate(Ref = "CTAC")%>%
  mutate(Alt = "CAA")%>%
  mutate(End = Start -1 + nchar(Ref))%>%
  mutate(AAChange = "TET2:NM_001127208:exon3:c.1308_1311delinsCAA:p.Y437Nfs*10,TET2:NM_017628:exon3:c.1308_1311delinsCAA:p.Y437Nfs*10")%>%
  mutate(position = paste(Chr,Start,End,Ref,Alt,sep="_"))%>%  #mutation position with basechange
  mutate(position2 = paste(Chr,Start,End,sep="_"))%>%         #mutation position without basechange
  mutate(mutID = paste(Sample,position,sep="_")) %>%          #mutation id (here we use Sample_orig, because it is unique)
  mutate(freqID = paste(position,AAChange,sep=":"))%>%
  mutate(igv = paste(Chr,Start,sep=":"))%>%
  mutate(Patmut=paste(Patient.ID,position,sep="_"))

df.select <- df.somatic%>%
  filter(Start != "197402100")%>%
  filter(Start != "197402103")%>%
  filter(Start != "105237080")%>%
  filter(Start != "105237082")%>%
  filter(Start != "105235250")%>%
  filter(Start != "105235253")

df.select.hs <- df.somatic.hotspots%>%
  filter(Start != "197402100")%>%
  filter(Start != "197402103")%>%
  filter(Start != "105237080")%>%
  filter(Start != "105237082")%>%
  filter(Start != "105235250")%>%
  filter(Start != "105235253")

df.somatic <- data.frame(rbind(df.select, SF3B1.new, TET2.new, TET2.2.new))
df.somatic.hotspots <- data.frame(rbind(df.select.hs, SF3B1.new, TET2.new, TET2.2.new))
  
#Removal of germlines called as variants in one timepoint ----

df.somatic <- df.somatic[!(df.somatic$mutID %in% c("CLL_1054_3_chr11_108315883_108315883_G_A", 
                                                   "CLL_1173_3_chr11_108304736_108304736_A_T",
                                                   "CLL_1150_1_chr12_11869562_11869562_T_C",
                                                   "CLL_1400_1_chr19_12943835_12943844_TGAGGATGAG_T",
                                                   "CLL_1314_1_chr16_81912673_81912673_A_G",
                                                   "CLL_1178_0_chr12_11869562_11869562_T_C")), ]

df.somatic.hotspots <- df.somatic.hotspots[!(df.somatic.hotspots$mutID %in% c("CLL_1054_3_chr11_108315883_108315883_G_A", 
                                                            "CLL_1173_3_chr11_108304736_108304736_A_T",
                                                            "CLL_1150_1_chr12_11869562_11869562_T_C",
                                                            "CLL_1400_1_chr19_12943835_12943844_TGAGGATGAG_T",
                                                            "CLL_1314_1_chr16_81912673_81912673_A_G",
                                                            "CLL_1178_0_chr12_11869562_11869562_T_C")), ]

#Rescue falsely annotated germlines that at a different timepoint aren't a germline ----
df.germline%>%
  filter(ExonicFunc != "synonymous SNV") %>%
  filter(Func == "exonic"|Func == "splicing"|Func == "exonic;splicing") %>%
  filter(is.na(NHL))%>% #otherwise there will be errors when looking at the time points below
  select(Patmut)%>%
  unique -> patmut.germ
y <- data.frame()
ytemp <- data.frame()

for (mut in unique(patmut.germ$Patmut)){
  df.germline%>%
    filter(Patmut == mut) -> mut.tmp
  x <- sum(mut.tmp$Timepoint) != mut.tmp$Timepoints_sum
  if(x[1] == TRUE){
    ytemp <- mut.tmp
  }  
  y <- bind_rows(y, ytemp)
  y <- distinct(y)
}

df.somatic <- rbind(df.somatic, y)
df.somatic <- distinct(df.somatic)

df.somatic.hotspots <- rbind(df.somatic.hotspots, y)
df.somatic.hotspots <- distinct(df.somatic.hotspots)

rm(y, ytemp, mut.tmp, x, patmut.germ)

#Rescue of serial df.somatic.hotspots mutations in df.somatic.plus ----
df.somatic.hotspots%>%
  filter(is.na(tag) | tag == "true") %>%
  .$Patmut%>%
  unique() -> Patmut_all #list of all untagged or true Patmuts that got through the filtering at least at one time point

df%>%
  filter(Patmut %in% Patmut_all) -> df.somatic.plus #rescue: contains all mutations that at least at one time point got through the filtering

df.somatic.plus <- data.frame(rbind(df.somatic.plus, SF3B1.new, TET2.new, TET2.2.new)) 
# this is necessary because they are still wrongly annotated in df.unfiltered. no rescue needed because these mutations are not present at <0.05% VAF

#Load and add MRD data ----
mrd <- read_xlsx("data/external/cll14_mutation_MRD_status.xlsx")

#Restucturing mrd
colnames(mrd) <- c("Patient.ID","MRDvalue1", "MRDstatus1","MRDvalue2",
                      "MRDstatus2","MRDvalue3", "MRDstatus3")

#add to df.somatic.plus
df.somatic.plus <- merge(df.somatic.plus, mrd, by = c("Patient.ID"), all.x = TRUE)

# Annotate VAFs of all timepoints (VAF0, VAF1, VAF2, VAF3) in df.somatic.plus---- 
df.somatic.plus$VAF0 <- NA
df.somatic.plus$VAF1 <- NA
df.somatic.plus$VAF2 <- NA
df.somatic.plus$VAF3 <- NA

for (mut in unique(df.somatic.plus$Patmut)){
  df.somatic.plus%>%
    filter(Patmut == mut) -> df.mut
  
  if (is.element(0.5,df.mut$Timepoint)){
    df.somatic.plus[df.somatic.plus$Patmut == mut,]$VAF0 <- df.mut[df.mut$Timepoint == 0.5, "TVAF"]}
  if (is.element(1,df.mut$Timepoint)){
    df.somatic.plus[df.somatic.plus$Patmut == mut,]$VAF1 <- df.mut[df.mut$Timepoint == 1, "TVAF"]}
  if (is.element(2,df.mut$Timepoint)){
    df.somatic.plus[df.somatic.plus$Patmut == mut,]$VAF2 <- df.mut[df.mut$Timepoint == 2, "TVAF"]}
  if (is.element(3,df.mut$Timepoint)){
    df.somatic.plus[df.somatic.plus$Patmut == mut,]$VAF3 <- df.mut[df.mut$Timepoint == 3, "TVAF"]}
  
  if (df.mut[1,'Timepoints_sum'] %in% c(1.5,3.5,4.5,6.5) & !is.element(0.5,df.mut$Timepoint)){ #1 not necessary because if it's the only tp and no mut is there, it wouldn't appear in df.somatic.plus
    df.somatic.plus[df.somatic.plus$Patmut == mut,]$VAF0 <- 0}  
  if (df.mut[1,'Timepoints_sum'] %in% c(3,4,6,3.5,4.5,6.5,1.5) & !is.element(1,df.mut$Timepoint)){
    df.somatic.plus[df.somatic.plus$Patmut == mut,]$VAF1 <- 0}
  if (df.mut[1,'Timepoints_sum'] %in% c(3,6,3.5,6.5) & !is.element(2,df.mut$Timepoint)){
    df.somatic.plus[df.somatic.plus$Patmut == mut,]$VAF2 <- 0}
  if (df.mut[1,'Timepoints_sum'] %in% c(4,6,4.5,6.5) & !is.element(3,df.mut$Timepoint)){
    df.somatic.plus[df.somatic.plus$Patmut == mut,]$VAF3 <- 0}
  
}
rm(mut, df.mut)

#assign NHL samples and create xlsx (other project)
NHL.germline <- filter(df.germline, NHL)
NHL.snp <- filter(df.snp, NHL)
NHL.synonymous <- filter(df.syn, NHL)

NHL_list <- (list("somatic" = NHL.somatic,
                "germline" = NHL.germline,
                "SNP" = NHL.snp,
                "synonymous" = NHL.synonymous))

write_xlsx(NHL_list, paste("output/filtered_results_NHL_",Sys.Date(),".xlsx",sep=""))


df.somatic <- filter(df.somatic,is.na(NHL))
df.somatic.hotspots <- filter(df.somatic.hotspots,is.na(NHL))
df.snp <- filter(df.snp,is.na(NHL))
df.syn <- filter(df.syn,is.na(NHL))
df.somatic.plus <- filter(df.somatic.plus,is.na(NHL))

#Classify variants into non-CLL(CH) and CLL  ----
# (done with df.somatic.plus and added to df.somatic and df.somatic hotspots) => mutclass

#add CLL driver genes to df.somatic.plus (Knisbacher, Robbe Nat Genetics)
cllwes <- read_xlsx('data/external/CLLgenes_WES.xlsx')
cllwes <- pivot_wider(cllwes, id_cols = Gene, names_from = Paper, values_from = Paper)
cllwes$Knisbacher <- !is.na(cllwes$Knisbacher)
cllwes$Robbe <- !is.na(cllwes$Robbe)
cllwes$cllwes <- cllwes$Knisbacher | cllwes$Robbe
df.somatic.plus <- left_join(df.somatic.plus, cllwes, by="Gene")
df.somatic.plus$cllwes <- !is.na(df.somatic.plus$cllwes)

#add CH genes and M-CH genes to df.somatic.plus
chgenes <- read_xlsx('data/external/CHGenes_Belove.xlsx')
chgenes <- rbind(chgenes, data.frame(Gene = c("FBXW7", "MGA", "ZRSR2", "BAX", "BCL2L1", "BAK1", "BCL2"))) #add CH genes that are not in Belove panel. Includes also L-CH and T-CH genes.
chgenes$chgenes <- TRUE
df.somatic.plus <- left_join(df.somatic.plus, chgenes, by="Gene")
df.somatic.plus$chgenes <- !is.na(df.somatic.plus$chgenes)

mchgenes <- read_xlsx('data/external/CHGenes_Belove.xlsx') #m-CH genes according to earlier publications 
mchgenes <- rbind(mchgenes, data.frame(Gene = "ZRSR2")) #without L-CH and T-CH
mchgenes$mchgenes <- TRUE
df.somatic.plus <- left_join(df.somatic.plus, mchgenes, by="Gene")
df.somatic.plus$mchgenes <- !is.na(df.somatic.plus$mchgenes)

#Overview on Gene Classification:
geneclass <- data.frame(Gene = unique(df.somatic.plus$Gene), CLL = unique(df.somatic.plus$Gene) %in% cllwes$Gene, CH = unique(df.somatic.plus$Gene) %in% chgenes$Gene,
                        mCH = unique(df.somatic.plus$Gene) %in% mchgenes$Gene, tCH = unique(df.somatic.plus$Gene) %in% c("BAX", "BCL2L1", "BAK1", "BCL2"))
write_xlsx(geneclass, paste("output/ClassificationTables/GeneClassification.xlsx",sep=""))

## Define M-CH for C7D1 variants (chclass) ----
#df.somatic.h.1 : df.somatic.hotspots at C7D1
df.somatic.h.1 <- filter(df.somatic.hotspots, Timepoint == 1)

# M-CH genes: mchgenes. 
#1. M-CH, where 1.15*MRD is smaller than VAF in M-CH gene 
df.somatic.plus$chclass <- NA
df.somatic.plus[df.somatic.plus$mchgenes & 
                  !is.na(df.somatic.plus$MRDvalue) & 1.15*df.somatic.plus$MRDvalue < df.somatic.plus$TVAF, 'chclass'] <- "m-CH"
# some variants, for which the VAF and MRD are close (mostly both low and MRD slightly lower(mrd imprecision), CLL overlap gene
# or X chrom => VAF/MRD is higher) can't certainly classified by classification step 1.  
misclass <- c("1093_chr17_7674220_7674220_C_T",
              "1301_chr1_114708648_114708648_C_T",
              "1360_chr2_197401788_197401788_C_T",
              "1369_chr11_108244089_108244090_CT_C",
              "1407_chr2_197401887_197401887_C_T",
              "1218_chr11_108335889_108335889_C_G",
              "1268_chrX_71119404_71119404_G_A",
              "1174_chrX_71119395_71119395_T_A",
              "1228_chr15_41749153_41749153_C_CT",
              "1420_chr2_61492337_61492337_C_T"
              
)
df.somatic.plus[df.somatic.plus$Patmut %in% misclass, 'chclass'] <- NA
#check impact on df.somatic.h.1 classification:
df.somatic.h.1 <- left_join(df.somatic.h.1, df.somatic.plus[, c("mutID", "chclass")])
table(df.somatic.h.1$chclass)
df.somatic.h.1 <- df.somatic.h.1[,1:(ncol(df.somatic.h.1)-1)]


#2. M-CH, when in M-CH only gene, T-CH when in T-CH only gene, CLL when in CLL-only gene:
df.somatic.plus[is.na(df.somatic.plus$chclass) &
                  df.somatic.plus$mchgenes &
                  !df.somatic.plus$cllwes, 'chclass'] <- "m-CH"
df.somatic.plus[is.na(df.somatic.plus$chclass) &
                  df.somatic.plus$Gene %in% c("BAX", "BCL2L1", "BAK1", "BCL2"), 'chclass'] <- "t-CH"
df.somatic.plus[is.na(df.somatic.plus$chclass) &
                  !df.somatic.plus$mchgenes &
                  df.somatic.plus$cllwes, 'chclass'] <- "CLL"
#check impact on df.somatic.h.1 classification:
df.somatic.h.1 <- left_join(df.somatic.h.1, df.somatic.plus[, c("mutID", "chclass")])
table(df.somatic.h.1$chclass)
df.somatic.h.1 <- df.somatic.h.1[,1:(ncol(df.somatic.h.1)-1)]

#3. manual curation: mutations in genes where mutations at this time point are usually CLL or Non-CLL (even though
# it's just ambiguous genes left) are classified accordingly
df.somatic.plus[is.na(df.somatic.plus$chclass) &
                  df.somatic.plus$Gene %in% c("NOTCH1", "BRAF", "BCOR" ), 'chclass'] <- "CLL"
df.somatic.plus[is.na(df.somatic.plus$chclass) &
                  df.somatic.plus$Gene %in% c("GNB1", "NRAS"), 'chclass'] <- "m-CH"
#check impact on df.somatic.h.1 classification:
df.somatic.h.1 <- left_join(df.somatic.h.1, df.somatic.plus[, c("mutID", "chclass")])
table(df.somatic.h.1$chclass)
df.somatic.h.1 <- df.somatic.h.1[,1:(ncol(df.somatic.h.1)-1)]

#Rest: unclear
df.somatic.plus[is.na(df.somatic.plus$chclass),'chclass'] <- "unclear"
#check impact on df.somatic.hotspots classification:
df.somatic.hotspots <- left_join(df.somatic.hotspots, df.somatic.plus[, c("mutID", "chclass")])
table(df.somatic.hotspots$chclass)
#check impact on df.somatic.h.1 classification:
df.somatic.h.1 <- left_join(df.somatic.h.1, df.somatic.plus[, c("mutID", "chclass")])
table(df.somatic.h.1$chclass)

#remove chclass info for all variants not C7D1 because it is not applicable to them
df.somatic.plus$chclass[df.somatic.plus$Timepoint != 1] <- NA
df.somatic.hotspots$chclass[df.somatic.hotspots$Timepoint != 1] <- NA

##Export chclass Table ----
#chclass:
#unclassified
uncl <- df.somatic.plus%>%
  filter(mutID %in% df.somatic.h.1$mutID)%>%
  filter(chclass == "unclear")%>%
  select(mutID, TVAF, Arm, Gene, VAF0, VAF1, VAF2, VAF3, MRDvalue1, MRDvalue2, MRDvalue3,mutclass)
write_xlsx(uncl, paste("output/ClassificationTables/unclassified_chclass.xlsx",sep=""))

rm(unexpCH, unexpCLL, uncl, df.somatic.h.1, misscl)

#  Annotate Mutation Types ----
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

filename <- paste("output/filtered_results_",Sys.Date(),".xlsx",sep="")
write_xlsx(frames_2,filename)
rm(chgenes, cllwes, df.gene, df.plot, geneclass, mutID.count, mutID.qual,frames_2, filename, CLL1223.SF3B1, CLL1413.TET2, SF3B1.new, TET2.new, 
   TET2.2.new, df.unfiltered, Patmut_all, p.serial.gene, pretrt, tags, gene, Patmut_CH, color_mapping, misclass,
   mm_hotspots, df.select, df.select.hs, df, mutID.count.NHL, NHL_list, NHL.germline, NHL.snp, NHL.somatic, NHL.synonymous, val, valtags)


#Color management: (aim: every Gene has the same color throughout all of the plots)

#55 genes => 55 colors
my_colors <- c("#ff6347","#ff7f0e" ,"#1f77b4", "#2ca99c", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#a1dab4", "#fdae61", "#2b83ba", "#abd1f4", "#d7191c", "#005a80", "#662506", "#f1b6da", "#fde0ef", "#005a32", "#636363", "#6baed6", "#fb6a4a", "#662506", "#fb9a99", "#cccccc", "#969696", "#b2df8a", "#f03b20", "#dfc27d", "#fb9a70", "#addd8e", "#31a354", "#6a51e9", "#fdc086", "#6a51a3", "#7fcdbb", "#c6dbef", "#9ecae1", "#de2d26", "orange", "#525252", "#fcbba1","#525225", "#ae017e", "#252525", "#00008B", "#cab2d6", "#a5bcb9", "#bdbdbd", "#636363", "#9e9ac8", "#e78ac3")
genes <- unique(df.somatic.hotspots$Gene) 

gene_colors <- setNames(my_colors, genes) #named vector


save.image("data/interim/seqdata_filtered.RData")

