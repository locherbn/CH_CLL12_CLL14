library(vcfR)

#### for 1223 SF3B1
CLL1223.vcf <- read.vcfR('data/raw/Run1/CLL_1223_1.sorted_2.vcf')
# Combine CHROM thru FILTER cols + INFO cols
CLL1223.vcf.df <- cbind(as.data.frame(getFIX(CLL1223.vcf)), INFO2df(CLL1223.vcf))

CLL1223.SF3B1 <- CLL1223.vcf.df[CLL1223.vcf.df$POS == "197402100",]


#### for CLL1413 TET2
CLL1413.vcf <- read.vcfR('data/raw/Run1/CLL_1413_1.sorted_2.vcf')
# Combine CHROM thru FILTER cols + INFO cols
CLL1413.vcf.df <- cbind(as.data.frame(getFIX(CLL1413.vcf)), INFO2df(CLL1413.vcf))
CLL1413.TET2 <- CLL1413.vcf.df[CLL1413.vcf.df$POS == "105237080",]

rm(CLL1223.vcf, CLL1223.vcf.df, CLL1413.vcf, CLL1413.vcf.df)
