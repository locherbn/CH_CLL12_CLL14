# ______________________________________________________________________________
# CLL14 CHIP serial samples analysis for selected FU samples (BAX, U2AF1)
#
# Author: Benjamin Locher
#
# Description: Analysis of longitudinal data (BAX, U2AF1)
#
# Input: seqdata_filtered_FU
#
# Output: serial sample analysis plots
# 
# ______________________________________________________________________________
########   Dependencies   #####
library(base)
library(dplyr)
library(stringr)
library(reshape)
library(tidyr)
library(reshape2)
library(ggplot2)
library(ggthemes)
library(viridis)
library(reshape)
library(ggpubr)
library(magrittr)
library(xlsx)
library(readxl)
library(scales)
library(zoo)

#Preprocessing: ----
########  Load preprocessed sequencing data
load('data/interim/seqdata_filtered_FU.RData')

######## Functions and themes

source("src/global_functions_themes.R")

variable_levels <- c("VAFC1", "VAFC7", "VAFC12", "VAF06M", "VAF09M", "VAF12M","VAF15M",
                     "VAF18M","VAF24M","VAF30M", "VAF36M","VAF42M" ,"VAF48M","VAF54M","VAF60M",
                     "VAF66M","VAF72M","VAF78M","VAF84M") #define variable levels for correct order of plots

variable_labels <- c("C1", "C7", "C12", "6M", "9M", "12M", "15M",
                        "18M", "24M", "30M", "36M", "42M", "48M", "54M", "60M",
                        "66M", "72M", "78M", "84M")


# scale x axis ----

x_values <- c(VAFC1 = 0, VAFC7 = 6, VAFC12 = 11, VAF06M = 18, VAF09M = 21, 
              VAF12M = 24, VAF15M = 27, VAF18M = 30, VAF24M = 36, VAF30M = 42, 
              VAF36M = 48, VAF42M = 54, VAF48M = 60, VAF54M = 66, VAF60M = 72, 
              VAF66M = 78, VAF72M = 84, VAF78M = 90, VAF84M = 96)
  
##Plot BAX and U2AF1 variants with moving average----

###BAX ----
  df.somatic.plus%>%
    filter(Gene== "BAX")%>%
    filter(Patmut != "1225_chr19_48955781_48955781_G_T")%>% #remove mutation only present at C1D1
    distinct(Patmut, .keep_all = TRUE)-> df.gene
  
  df.plot <- df.gene%>%
    gather(variable, value, VAF84M:VAFC1)
  df.plot$variable <- factor(df.plot$variable, levels = variable_levels)
  
  df.plot$Patient.ID <- as.factor(df.plot$Patient.ID)
  
  existing_levels <- intersect(variable_levels, unique(df.plot$variable))
  labels <- setNames(variable_labels[match(existing_levels, variable_levels)], existing_levels) #timepoint labels
  df.plot <- df.plot %>%
    mutate(x = x_values[variable])
  existing_x_values <-  x_values[x_values %in% df.plot$x]
  
  x_positions <- unname(unlist(x_values))
  sorted_x_positions <- sort(unique(x_positions))
  
  df.plot$estvalue <- NA
  
  for (patmut in unique(df.plot$Patmut)) {
    df.patmut <- df.plot %>% filter(Patmut == patmut)
    xmissing <- df.patmut$x[is.na(df.patmut$value)]
    
    if (length(xmissing) == 0){next} #if all timepoints available 
    
    xdf <- data.frame(x = xmissing, lateravailable = NA, earlieravailable = NA, bothavailable = NA, estvalue = NA, Patmut = patmut)
    
    for (current_x in xmissing) {
      later_values <- df.patmut %>% # Find the closest later value
        filter(x > current_x, !is.na(value)) %>%
        arrange(x) %>%
        slice(1)
      
      earlier_values <- df.patmut %>%# Find the closest earlier value
        filter(x < current_x, !is.na(value)) %>%
        arrange(desc(x)) %>%
        slice(1)
      
      if (nrow(later_values) > 0 && nrow(earlier_values) > 0) {# Calculate weights based on time distances
        later_distance <- abs(later_values$x - current_x)
        earlier_distance <- abs(current_x - earlier_values$x)
        
        later_weight <- 1 / later_distance
        earlier_weight <- 1 / earlier_distance
        
        # Weighted average calculation
        xdf$estvalue[xdf$x == current_x] <- (later_values$value * later_weight + earlier_values$value * earlier_weight) / (later_weight + earlier_weight)
      }
      
      # Update availability and bothavailable fields
      xdf$lateravailable[xdf$x == current_x] <- nrow(later_values) > 0
      xdf$earlieravailable[xdf$x == current_x] <- nrow(earlier_values) > 0
      xdf$bothavailable[xdf$x == current_x] <- xdf$lateravailable[xdf$x == current_x] & xdf$earlieravailable[xdf$x == current_x]
    }
    df.plot <- df.plot %>%
      left_join(xdf %>% select(x, Patmut, estvalue), by = c("x", "Patmut")) %>%
      mutate(estvalue = coalesce(estvalue.x, estvalue.y)) %>%
      select(-estvalue.x, -estvalue.y)
    
  }
  df.plot$estvalue[is.na(df.plot$estvalue)] <- df.plot$value[is.na(df.plot$estvalue)]
  
  average_per_x <- df.plot %>%
    group_by(x) %>%
    summarise(average_value = mean(estvalue, na.rm = TRUE)) #include estvalue for average calculation
  average_per_x$moving_average <- rollmean(average_per_x$average_value, k = 1, fill = NA, align = "center")
  df.plot <- df.plot %>%
    left_join(average_per_x, by = "x")
  
  df.plot <- df.plot%>%
    filter(!is.na(value)) #remove timepoints without sample available (NA) => are included in average calculation
  
  p.serial.gene <- df.plot %>%
    ggplot(aes(x = x, y = value, group = Patmut)) +
    geom_point(size = 1, na.rm = FALSE, color = "#A0A0A0") +  # Individual points
    geom_line(aes(y = value), size = 0.5, na.rm = FALSE, color = "#A0A0A0") +  # Individual lines
    geom_line(aes(y = moving_average, group = Gene), size = 0.8, color = "#00315A") +  # moving average lines
    scale_y_continuous(labels = scales::percent, limits = c(0, 0.24))  + #max(df.plot$value) * 1.1))
    scale_x_continuous(breaks = existing_x_values, labels = labels) +
    labs(x = "", y = "VAF", colour = "Treatment Arm") +
    ggtitle(paste0("BAX")) +
    theme_minimal() +
    theme(plot.title.position = "plot",
          plot.title = element_text(hjust = 0.5, size = 16, vjust = 4, face="bold"),
          legend.position = "right",
          legend.title = element_text(size = 14),
          legend.text = element_text(size = 12),
          axis.text.x = element_text(size = 10, face = "bold", hjust = 1, angle = 45),
          axis.text.y=element_text(size = 12, color = "black"),
          axis.title.y = element_text(size = 12, face = "bold"),
          axis.line = element_line(color = "black"),
          axis.ticks = element_line(color = "black"),
          plot.margin = margin(t = 20, l=15),
          panel.grid.major = element_line(linetype = "dotted", color = "grey60"),
          panel.grid.minor = element_line(linetype = "dotted", color = "grey60"))
  
  p.serial.gene
  
  png(paste0("output/figures/FU/serial/genes_scaled/moving_average/BAX_incl_missing_k1_scale.png"),width=8,height=5,units="in",res=250)
  print(p.serial.gene)
  dev.off()  

### U2AF1 ----
  df.somatic.plus%>%
    filter(Gene== "U2AF1")%>%
    filter(!Patmut %in% c("1182_chr21_43094692_43094692_C_T","1118_chr21_43104346_43104346_G_A"))%>% #remove mutations only present at C1D1
    distinct(Patmut, .keep_all = TRUE)-> df.gene
  
  df.plot <- df.gene%>%
    gather(variable, value, VAF84M:VAFC1)
  df.plot$variable <- factor(df.plot$variable, levels = variable_levels)

  df.plot$Patient.ID <- as.factor(df.plot$Patient.ID)
  
  existing_levels <- intersect(variable_levels, unique(df.plot$variable))
  labels <- setNames(variable_labels[match(existing_levels, variable_levels)], existing_levels) #timepoint labels
  df.plot <- df.plot %>%
    mutate(x = x_values[variable])
  existing_x_values <-  x_values[x_values %in% df.plot$x]
  
  x_positions <- unname(unlist(x_values))
  sorted_x_positions <- sort(unique(x_positions))
  
  df.plot$estvalue <- NA
  
  for (patmut in unique(df.plot$Patmut)) {
    df.patmut <- df.plot %>% filter(Patmut == patmut)
    xmissing <- df.patmut$x[is.na(df.patmut$value)]
    
    xdf <- data.frame(x = xmissing, lateravailable = NA, earlieravailable = NA, bothavailable = NA, estvalue = NA, Patmut = patmut)
    
    for (current_x in xmissing) {
      later_values <- df.patmut %>% # Find the closest later value
        filter(x > current_x, !is.na(value)) %>%
        arrange(x) %>%
        slice(1)
      
      earlier_values <- df.patmut %>%# Find the closest earlier value
        filter(x < current_x, !is.na(value)) %>%
        arrange(desc(x)) %>%
        slice(1)
      
      if (nrow(later_values) > 0 && nrow(earlier_values) > 0) {# Calculate weights based on time distances
        later_distance <- abs(later_values$x - current_x)
        earlier_distance <- abs(current_x - earlier_values$x)
        
        later_weight <- 1 / later_distance
        earlier_weight <- 1 / earlier_distance
        
        # Weighted average calculation
        xdf$estvalue[xdf$x == current_x] <- (later_values$value * later_weight + earlier_values$value * earlier_weight) / (later_weight + earlier_weight)
      }
      
      # Update availability and bothavailable fields
      xdf$lateravailable[xdf$x == current_x] <- nrow(later_values) > 0
      xdf$earlieravailable[xdf$x == current_x] <- nrow(earlier_values) > 0
      xdf$bothavailable[xdf$x == current_x] <- xdf$lateravailable[xdf$x == current_x] & xdf$earlieravailable[xdf$x == current_x]
    }
    df.plot <- df.plot %>%
      left_join(xdf %>% select(x, Patmut, estvalue), by = c("x", "Patmut")) %>%
      mutate(estvalue = coalesce(estvalue.x, estvalue.y)) %>%
      select(-estvalue.x, -estvalue.y)
    
  }
   df.plot$estvalue[is.na(df.plot$estvalue)] <- df.plot$value[is.na(df.plot$estvalue)]
   
  average_per_x <- df.plot %>%
    group_by(x) %>%
    summarise(average_value = mean(estvalue, na.rm = TRUE)) #include estvalue for average calculation
  average_per_x$moving_average <- rollmean(average_per_x$average_value, k = 1, fill = NA, align = "center")
  df.plot <- df.plot %>%
    left_join(average_per_x, by = "x")
  
  df.plot <- df.plot%>%
    filter(!is.na(value)) #remove timepoints without sample available (NA) => are included in average calculation
  
  p.serial.gene <- df.plot %>%
    ggplot(aes(x = x, y = value, group = Patmut)) +
    geom_point(size = 1, na.rm = FALSE, color = "#A0A0A0") +  # Individual points
    geom_line(aes(y = value), size = 0.5, na.rm = FALSE, color = "#A0A0A0") +  # Individual lines
    geom_line(aes(y = moving_average, group = Gene), size = 0.8, color = "#00315A") +  # moving average lines
    scale_y_continuous(labels = scales::percent, limits = c(0, 0.24)) + #max(df.plot$value) * 1.1))
    scale_x_continuous(breaks = existing_x_values, labels = labels) +
    labs(x = "", y = "VAF", colour = "Treatment Arm") +
    ggtitle(paste0("U2AF1")) +
    theme_minimal() +
    theme(plot.title.position = "plot",
          plot.title = element_text(hjust = 0.5, size = 16, vjust = 4, face="bold"),
          legend.position = "right",
          legend.title = element_text(size = 14),
          legend.text = element_text(size = 12),
          axis.text.x = element_text(size = 10, face = "bold", hjust = 1, angle = 45),
          axis.text.y=element_text(size = 12, color = "black"),
          axis.title.y = element_text(size = 12, face = "bold"),
          axis.line = element_line(color = "black"),
          axis.ticks = element_line(color = "black"),
          plot.margin = margin(t = 20, l=15),
          panel.grid.major = element_line(linetype = "dotted", color = "grey60"),
          panel.grid.minor = element_line(linetype = "dotted", color = "grey60"))
  
  p.serial.gene
  
  png(paste0("output/figures/FU/serial/genes_scaled/moving_average/U2AF1_incl_missing_k1_scale.png"),width=8,height=5,units="in",res=250)
  print(p.serial.gene)
  dev.off()  
  





