# Starship中富集物种特异性基因

script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
panel_dir <- normalizePath(file.path(dirname(script_arg), ".."), mustWork = TRUE)
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output")
panel_elements <- c(
  "19AA0419-Fl_s00068", "19AA0693-Fl_s00106", "19AA0419-Fl_s00070",
  "19AA0693-Fl_s00108", "19AA0693-Fl_s00104", "19AA0419-Fl_s00071",
  "19AA0693-Fl_s00102", "19AA0419-Fl_s00069", "19AA0693-Fl_s00097",
  "19AA0693-Fl_s00110", "19AA0419-Fl_s00062", "19Z10672-Fl_s00147"
)
setwd(input_dir)

library(rtracklayer)
library(dplyr)
library(genoPlotR)
library(stringr)
library(tidyr)


# 读入文件
starship_info <- read.table("selected_gene_sets_20250707.tsv",
                            header = T,check.names = T,sep="\t",quote = "")
starship_info <- starship_info %>%
  filter(elementID %in% panel_elements)

col_names <- colnames(starship_info)[1:8]
long_data <- starship_info %>%
  pivot_longer(
    cols = -col_names,  
    names_to = "Category",  
    values_to = "Present"   
  ) %>%
  filter(Present == "yes") %>%  
  select(Gene_ID, Category)  %>%
  unique()

identical(starship_info$Gene_name,long_data$Gene_ID)

starship_info_new <- starship_info %>%
  select(all_of(col_names)) %>%
  left_join(long_data,by = c("Gene_ID" = "Gene_ID"))

captain_info <- read.table("Aspergillus.insert.bed") %>%
  filter(V5 != "insert") %>%
  mutate(name = gsub("-","_",str_split_fixed(V4,"_",2)[,1]),
         start = V2,
         end = V3,
         strand = V6,
         ID = V4) %>%
  select(name,start,end,strand,ID,V7)


category_colors <- c(
  "Regulation_of_aflatoxin_biosynthesis" = "#377eb8",
  "azole_resistance" = "#6AC0A3",
  "biosynthesis" = "#E29CD2",
  #"aflatoxin_related" = "#F8D568",
  "heat_shock_factor" = "#8B4513"#,
  #"MADS" = "#9370DB",
  #"DnaJ_molecular_chaperone" = "#6E7B8B"
)


starship_names <- unique(starship_info_new$elementID) 
starship_names <- data.frame(original = starship_names)  %>%
  mutate(
    type = sub(".*-([A-Za-z]+)_.*", "\\1", original)  
  ) %>%
  arrange(
    factor(type, levels = c("Fu", "Fl", "Ni")),  
    original  # 次级排序
  ) %>%
  pull(original)

# 批量生成 dna_segs 和 annotations
starship_segs <- list()
annotations <- list()

for (starship_name in starship_names) {
  starship_info_sub <- starship_info_new[which(starship_info_new$elementID == starship_name),]
  Virulence_gene <- starship_info_sub %>%
    select(Gene_ID, Gene_name,Category)
  Virulence_gene$col <- category_colors[ifelse(is.na(Virulence_gene$Category), "NA", Virulence_gene$Category)]
  
  captain_gene <- captain_info %>%
    filter(V7 == starship_name) %>%
    pull(ID)
  
  seq_id <- unique(starship_info_sub$contigID)
  parts <- str_split_fixed(seq_id, "_", 2)
  parts[,2] <- gsub("-", "_", parts[,2])
  seq_id <- paste0(parts[,1], "_", parts[,2])
  
  files_name <- gsub("-", "_", str_split_fixed(starship_name, "_", 2)[,1])
  
  file_list <- list.files("sub_gff3/", pattern = paste0("^", files_name, ".*_sub\\.gff3$"), ignore.case = TRUE)
  if (length(file_list) == 0) next
  
  gff_file <- import(file.path("sub_gff3", file_list[1])) %>%
    as.data.frame() %>%
    mutate(seqnames = as.character(seqnames),
           name = gsub("-", "_", str_split_fixed(seqnames, "_", 2)[,1]),
           strand = as.character(strand)#,
           #ID = gsub("-","_",ID)
    ) %>%
    filter(seqnames == seq_id & 
             start >= unique(starship_info_sub$elementBegin)-8000 & 
             end <= unique(starship_info_sub$elementEnd)+8000)
  
  gff_file_1 <- gff_file %>%
    select(name, start, end, strand, ID) %>%
    bind_rows(captain_info %>% filter(V7 == starship_name) %>% select(name, start, end, strand, ID)) %>%
    left_join(Virulence_gene, by = c("ID" = "Gene_ID")) %>%
    mutate(col = ifelse(is.na(col) & ID %in% captain_gene, "firebrick2",
                        ifelse(is.na(col), "#80808080", col)),
           fill = col)
  
  ann_file <- starship_info_sub %>%
    select(navisHapID,elementBegin,elementEnd) %>%
    unique() %>%
    mutate(x1 = elementBegin,
           x2 = elementEnd,
           text = navisHapID, color = "black", rot = 0) %>%
    select(x1, x2, text, color, rot)
  
  
  starship_segs[[starship_name]] <- dna_seg(gff_file_1)
  annotations[[starship_name]] <- as.annotation(ann_file)
}

# 绘图
pdf(file.path(output_dir, "Figure05E_A_flavus_cargo_candidate.pdf"), width = 18, height = 27)
plot_gene_map(dna_segs = starship_segs,
              annotations = annotations,
              gene_type = "arrows",
              annotation_height = 2,
              annotation_cex = 0.8)
dev.off()
