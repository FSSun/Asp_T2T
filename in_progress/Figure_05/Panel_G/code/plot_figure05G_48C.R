### 压力应激_48_20260108

script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
panel_dir <- normalizePath(file.path(dirname(script_arg), ".."), mustWork = TRUE)
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output")
setwd(input_dir)

library(ggplot2)
library(ggsignif)

T48<-read.csv(file="T48_20241209.csv",header=T)

#选择需要的列：烟曲、黄曲、黑曲
library(dplyr)
T48_Fu_Fl_Ni<-T48 %>%
  filter(species %in% c("bA. fumigatus","eA. flavus","fA. niger"))

df<-T48_Fu_Fl_Ni

ggplot(df, aes(x=species,y=growth_state))+
  geom_boxplot()+
  geom_jitter(aes(color=species),size = 2,width=0.25,height = 0)+
  scale_color_manual(values =c("#6AC0A3", "#FB9A99", "#D785B1", "#8B9AC1", "#A1C756", "#8F4C9A") )+
  guides(color="none")+
  geom_signif(comparisons = list(c("bA. fumigatus", "eA. flavus"),c("bA. fumigatus", "fA. niger")))+
  theme(panel.background=element_rect(fill="transparent"),
        axis.line.x=element_line(),
        axis.line.y=element_line())



ggsave(filename=file.path(output_dir, "Figure05G_growth_48C_candidate.pdf"))





