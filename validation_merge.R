# ==============================================================================
# Patient script -- CLL CHIP
#
# Author: Benjamin
#
# Description: merges results from miSeq validation with original capture-based Twist sequencing data
#
# Input: seqdata, Validation_Results.xlsx
#
# Output: val(Ovierview of validation results), df.val (mutations of seqdata that were validated), Runs1_2_Tags_val (updated tags according to validation)
# ==============================================================================
# Dependencies   #####
library(dplyr)
library(readxl)
library(ggplot2)

#val has information on validation amplicons. remove SNP check samples
val <- read_excel("/Validation_Results.xlsx", 
                  sheet = "lofreq")
val <- val[!is.na(val$MutID_orig),]

#loading data
load('data/interim/seqdata.RData')

#df.val comprises all variants that were initially called and now validated
df.val <- df %>%
  filter(mutID %in% val$MutID_orig)

val$covered <- val$MutID_orig %in% df.val$mutID #some of the validated variants were not even called initially (the ones 
                                                # that were only included because of the presence of a mutation in a different time point)

#add VAF from validation to df.val

reval <- val %>%
  select(MutID_orig, AF)
names(reval) <- c("mutID","valVAF")

df.val <- merge(df.val, reval, by = "mutID")

#define criteria when a variant is true or false

valvafpng <- ggplot(df.val, aes(x = TVAF, y = valVAF)) +
  geom_point() +
  geom_smooth(method = "lm", color = "blue", se = FALSE) +
  geom_abline(intercept = 0, slope = 0.20, color = "red", linetype = "dashed") +
  theme_minimal() +
  scale_x_continuous(
    breaks = c(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07),
    labels = scales::percent(c(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07))
  ) +
  scale_y_continuous(
    breaks = c(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07),
    labels = scales::percent(c(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07))
  ) +
  labs(y = "VAF (Amplicon)", x = "VAF (Capture)") +
  theme(
    axis.title.x = element_text(face = "bold", size = 18, margin = margin(t = 12)),  # Bold and larger font for x-axis title
    axis.title.y = element_text(face = "bold", size = 18, margin = margin(r = 12)),  # Bold and larger font for y-axis title
    axis.text.x = element_text(size = 14),  # Increase size of x-axis text
    axis.text.y = element_text(size = 14),   # Increase size of y-axis text
    panel.grid.minor = element_blank(),
  )

png(paste0("output/figures/Validation/validation_VAFs_new_0.2.png"),width=7,height=6,units="in",res=250)
print(valvafpng)
dev.off()


#variants under the dashed line are considered false, the ones above are considered true. 
#unsure with CLL1117_1...803 and 1048_1...669 => exclude to be conservative

#make valtag "true", if above dashed line:
df.val$valtag <- (df.val$valVAF/df.val$TVAF)>0.15

#make valtag "false" for the two unsure and the disproved variants
df.val[df.val$mutID == "CLL_1117_1_chr17_7673803_7673803_G_A", 'valtag'] <- FALSE 
df.val[df.val$mutID == "CLL_1048_1_chr7_148807669_148807669_C_T", 'valtag'] <- FALSE
df.val[df.val$mutID == "CLL_1033_2_chr21_43104346_43104346_G_A", 'valtag'] <- FALSE
df.val[df.val$mutID == "CLL_1028_2_chr19_48955713_48955713_T_TG", 'valtag'] <- FALSE
df.val[df.val$mutID == "CLL_1084_2_chr19_48955713_48955713_T_TG", 'valtag'] <- FALSE
df.val[df.val$mutID == "CLL_1181_1_chr19_48955713_48955713_T_TG", 'valtag'] <- FALSE
df.val[df.val$mutID == "CLL_1242_2_chr19_48955713_48955713_T_TG", 'valtag'] <- FALSE
df.val[df.val$mutID == "CLL_1319_1_chr19_48955713_48955713_T_TG", 'valtag'] <- FALSE
df.val[df.val$mutID == "CLL_1033_2_chr21_43104346_43104346_G_A", 'valtag'] <- FALSE

rm(df, reval, valvafpng)

#create new CSV (Runs1_2_Tags_val) with the tags after validation. Tags of variants not included in the validation are not changed. 
tags <- read.table('data/external/Runs1_2_Tags.csv',
                   header = TRUE, sep = ",", stringsAsFactors = FALSE)
valtags <- left_join(tags,select(df.val,mutID,valtag))
valtags$valtag[valtags$valtag] <- "true"
valtags$valtag[valtags$valtag == FALSE] <- "false"
valtags$valtag[is.na(valtags$valtag)] <- valtags$tag[is.na(valtags$valtag)] #where there's no valtag, take the original tag.
valtags$tag <- valtags$valtag #uses valtags, where available; otherwise original tags. 
valtags <- valtags[,1:2]

#save Output
write.csv(valtags, file = 'data/external/Runs1_2_Tags_val.csv')
save.image("data/interim/validation_data.RData")
