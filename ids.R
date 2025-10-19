library(dplyr)
library(base)
library(readxl)


##Patient ID table that identifies Sample IDs with Patient ID and timepoints
ids <- read_excel("data/external/Sample Registry_CLL.xlsx", 
                  sheet = "Sample IDs") %>%
  mutate(visit_material = paste(Visite,Material,sep="_"))
