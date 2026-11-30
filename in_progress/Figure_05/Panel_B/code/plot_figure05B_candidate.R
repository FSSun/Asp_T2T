script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
panel_dir <- normalizePath(file.path(dirname(script_arg), ".."), mustWork = TRUE)
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output")
setwd(input_dir)
library(ggtree)
library(dplyr)
library(ggplot2)
library(ggnewscale)
Tree_data<-read.tree("extracted_subtree_for_starship_20250620.tree")
group_info <- read.csv("strain_all_information_20250520.csv") %>%
  filter(Node %in% Tree_data$tip.label) %>%
  select(Node,Species)
#group1 <- split(group_info$Node,group_info$Species)
group1 <- group_info %>%
  mutate(new_spec = case_when(Species %in% c("A.fumigatus","A.montevidensis","A.lentulus","A.felis","A.clavatus") ~ "Fumigati",
                              Species %in% c("A.niger","A.tubingensis","A.japonicus","A.aculeatus") ~ "Nigri",
                              Species %in% c("A.sydowii","A.versicolor") ~ "Nidulantes",
                              Species %in% c("A.terreus") ~ "Terrei",
                              Species %in% c("A.ochraceus") ~ "Circumdati",
                              T ~ "Flavi")) %>%
  select(Node,new_spec) %>%
  rename(label = Node)

starship_type <- read.csv("starship_class_info_20250702.csv",
                          row.names = 1,check.names = F)%>%
  t() %>%
  as.data.frame() 
#检测数据是否存在除0和1之外其他值
library(purrr)
non_binary_cols <- starship_type %>%
  select(where(is.numeric)) %>%  # 只选择数值列
  map_lgl(~ any(!.x %in% c(0, 1) & !all(is.na(.x)))) %>%  # 排除全NA列
  keep(~ .x) %>%  # 保留TRUE的列
  names()

if (length(non_binary_cols) > 0) {
  message("以下列包含除0和1之外的值: ", paste(non_binary_cols, collapse = ", "))
} else {
  message("所有数值列只包含0和1")
}

ann_info <- read.table("Aspergillus.elements.ann.feat",header = T,
                       quote = "",sep="\t")
ann_info1 <- ann_info %>% 
  select(familyID,navisHapID) %>%
  distinct() %>%
  arrange(familyID) %>%
  filter(navisHapID %in% colnames(starship_type))
 
starship_type <- starship_type%>%
  select(any_of(ann_info1$navisHapID),    # 按 desired 排列，缺的自动忽略
          everything())
# starship_type1 <- starship_type %>%
#   mutate(across(where(is.numeric), ~ if_else(. > 1, 1, .)) )

#library(purrr)
# 指定菌株类型优先顺序
strain_order <- c("Fumigati","Nigri","Nidulantes","Terrei",
                  "Circumdati","Flavi")

#对每个菌株，计算该子集的列和，存到一个列表里
col_sums_by_strain <- map(strain_order, function(s) {
  # 找到这个菌株的样本名
  samps <- group1 %>% filter(new_spec == s) %>% pull(label)
  # 如果该菌株在数据里没有样本，就全填 0
  if (length(samps)==0) {
    return(set_names(rep(0, ncol(starship_type)), colnames(starship_type)))
  }
  # 否则取出 starship_type 中这些行，算每列和
  cs <- colSums(starship_type[samps, , drop=FALSE], na.rm=TRUE)
  # 确保长度和名字对齐
  set_names(cs, colnames(starship_type))
})

# 组合成一个数据框：行是家族、列是各菌株的丰度
w <- bind_cols(col_sums_by_strain) %>%
  as.data.frame() %>%
  mutate(family = rownames(.)) %>%
  select(family, everything())
w1 <-w[,-1]
# 多级排序：先按第1列（烟曲霉）降序，再按第2列（黑曲霉）降序，以此类推
ord <- do.call(order, as.data.frame(lapply(seq_along(strain_order),
                                           function(i) -w1[, i])))

#得到最终排序的家族向量
sorted_families <- as.numeric(w$family[ord])

#按顺序重新排列 starship_type 的列
starship_type_final <- starship_type[, sorted_families]%>%
  mutate_all(as.character)

#家族信息
ann_data <- data.frame(navisHapID = colnames(starship_type_final)) %>%
  left_join(ann_info %>% select(familyID,navisHapID),by =c("navisHapID" = "navisHapID")) %>%
  distinct() 
  
project_id<-read.table("project_sampleID.txt",header=F)


# ggtree(tree_reduced)+
#   geom_tiplab()

tree_1<-full_join(Tree_data,group1,by="label")
#tree_1<-full_join(tree_reduced,group1,by="label")

highlight_df <- tree_1@extraInfo
highlight_df <- highlight_df %>%
  rename(phylum1= new_spec)
highlight_df <- highlight_df[!is.na(highlight_df$phylum1),]

project_nodes <- highlight_df %>%
  mutate(sample_id = tree_1@phylo$tip.label) %>%
  filter(sample_id %in% project_id$V1) %>%
  pull(node)

p1 <- ggtree(tree_1,
             aes(color = node %in% project_nodes),
             layout    = "rectangular",
             branch.length = 'none') +
  #geom_tiplab(offset = 0.01, size = 3, color = "black") +
  geom_tippoint(size = 2) +
  scale_y_reverse() 
  #geom_text(aes(label=node))
#<-ggtree::rotate(p1,738) 
p1_1 <-  flip(p1, 618,738)+   #个性化修改
  scale_color_manual(values = c(`TRUE` = "red", `FALSE` = "grey40"), guide = "none") +
  geom_hilight(data = highlight_df,
               aes(node = node, fill = phylum1),
               xmin  = 0,
               alpha = 0.8,
               type  = "roundrect") +
  scale_fill_manual(values = c(
    "Fumigati"   = "#7789AF",
    "Nigri"      = "#D9D9D9",
    "Nidulantes" = "#79AF7E",
    "Terrei"     = "#E289B9",
    "Circumdati" = "#9A4D2A",
    "Flavi"      = "#9981B6"
  ), 
  name = "Phylum",
  breaks = c("Fumigati","Nigri",
             "Nidulantes","Terrei",
             "Circumdati","Flavi"),
  labels = c("Fumigati","Nigri",
             "Nidulantes","Terrei",
             "Circumdati","Flavi")) +
  guides(fill = guide_legend(title.position = "top",
                             label.position = "right")) +
  # 先结束 Phylum 的填色刻度
  new_scale_fill() +
  new_scale_color() 

p2 <- gheatmap(p1_1,starship_type_final,
           offset= 1,
           color= "white",
           width= 4,
           colnames= FALSE,
           #colnames_offset_x = 0.2,
           #colnames_offset_y =12,
           font.size = 1) +
  scale_fill_manual(
    values = c("0" = "white", "1" = "grey30"),
    name   = "Value",na.value = "white"
  ) +
  # 最后翻转
  scale_y_reverse()+
  coord_flip() +
  scale_x_reverse()


mycol<-c("#637fbe","#aeb1ad","#be8fc3","#44a247","#fcc179","#DE526C")

build <- ggplot_build(p2)
tile_data <- build$data[[5]]   # 第5层是热图的 geom_tile
# x 列就是每一列的横坐标
anno_df <- data.frame(
  x = sort(unique(tile_data$x)),
  navis = colnames(starship_type_final),
  group = ann_data$familyID
)

# （3）在热图上方再加一行 geom_tile
p3 <- p2 +new_scale_fill() + 
  geom_tile(data = anno_df,
            aes(x = -x, y = -10 , fill = group),
            width = 1, height =5, inherit.aes = FALSE ) +
  scale_fill_manual(
    values = mycol,#c(groupA="#E41A1C", groupB="#377EB8", groupC="#4DAF4A"),
    name = "Navis group"
  ) 
ggsave(file.path(output_dir, "Figure05B_435_genome_tree_candidate.pdf"), plot = p3, dpi = 300, height = 14, width = 14)

#提取子树
to_drop<-Tree_data$tip.label[-match(project_id$V1,Tree_data$tip.label)]
tree_reduced<-treeio::drop.tip(Tree_data,to_drop)

tree_sub<-full_join(tree_reduced,group1,by="label")

highlight_sub <- tree_sub@extraInfo
highlight_sub <- highlight_sub %>%
  rename(phylum1= new_spec)
highlight_sub <- highlight_sub[!is.na(highlight_sub$phylum1),]

project_nodes_sub <- highlight_sub %>%
  mutate(sample_id = tree_sub@phylo$tip.label) %>%
  filter(sample_id %in% project_id$V1) %>%
  pull(node)

p1_sub <- ggtree(tree_sub,
                 aes(color = node %in% project_nodes_sub),
                 layout    = "rectangular",
                 branch.length = 'none') +
  geom_tippoint(size = 2) +
  scale_y_reverse() +
  scale_color_manual(values = c(`TRUE` = "red", `FALSE` = "grey40"), guide = "none") +
  geom_hilight(data = highlight_sub,
               aes(node = node, fill = phylum1),
               xmin  = 0,
               alpha = 0.8,
               type  = "roundrect") +
  scale_fill_manual(values = c(
    "Fumigati"   = "#7789AF",
    "Nigri"      = "#D9D9D9",
    "Nidulantes" = "#79AF7E",
    "Terrei"     = "#E289B9",
    "Circumdati" = "#9A4D2A",
    "Flavi"      = "#9981B6"
  ), 
  name = "Phylum",
  breaks = c("Fumigati","Nigri",
             "Nidulantes","Terrei",
             "Circumdati","Flavi"),
  labels = c("Fumigati","Nigri",
             "Nidulantes","Terrei",
             "Circumdati","Flavi")) +
  guides(fill = guide_legend(title.position = "top",
                             label.position = "right")) +
  # 先结束 Phylum 的填色刻度
  new_scale_fill() +
  new_scale_color() 

starship_type_sub <- starship_type_final %>%
  filter(rownames(starship_type_final) %in% project_id$V1) %>%
  select_if(~ any(. != 0, na.rm = TRUE))

p2_sub <- gheatmap(p1_sub,starship_type_sub,
                   offset= 1,
                   color= "white",
                   width= 4,
                   colnames= FALSE,
                   #colnames_offset_x = 0.2,
                   #colnames_offset_y =12,
                   font.size = 1) +
  scale_fill_manual(
    values = c("0" = "white", "1" = "grey30"),##8DB8FF
    name   = "Value",na.value = "white"
  ) +
  # 最后翻转
  scale_y_reverse()+
  coord_flip() +
  scale_x_reverse()


build_sub <- ggplot_build(p2_sub)
tile_data_sub <- build_sub$data[[5]]   # 第5层是热图的 geom_tile

ann_data_sub <- data.frame(navisHapID = colnames(starship_type_sub)) %>%
  left_join(ann_info %>% select(familyID,navisHapID),by =c("navisHapID" = "navisHapID")) %>%
  distinct() 

# x 列就是每一列的横坐标
anno_df_sub <- data.frame(
  x = sort(unique(tile_data_sub$x)),
  navis = colnames(starship_type_sub),
  group = ann_data_sub$familyID
)

# （3）在热图上方再加一行 geom_tile
p3_sub <- p2_sub +new_scale_fill() + 
  geom_tile(data = anno_df_sub,
            aes(x = -x, y = -1 , fill = group),
            width = 1, height =1, inherit.aes = FALSE ) +
  scale_fill_manual(
    values = mycol,#c(groupA="#E41A1C", groupB="#377EB8", groupC="#4DAF4A"),
    name = "Navis group"
  ) 
ggsave("26_starship_type_plot_v0.8.pdf",plot =p3_sub, dpi=300,height = 14,width = 14)
