# starship中是否富集毒力基因的作图展示

script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
panel_dir <- normalizePath(file.path(dirname(script_arg), ".."), mustWork = TRUE)
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output")
setwd(input_dir)

# 读入starship的最终信息
starships_643<-read.table(file="Aspergillus.elements.ann.feat",header=T,sep="\t")

# 读入筛选后的starship信息
column_name<-c("elementID","gff3","contig","start","end","starship_name")
selected_starships<-read.table(file="553starfish_navisHapID_20250628.tsv",header=F,sep="\t",col.names=column_name) 

# 用left_join筛选553个starship
library(dplyr)
starship_553<-left_join(selected_starships,starships_643,by="elementID") %>%
  select(elementID,elementLength)


# 增加一列，表示strain
library(stringr)
starship_553_info<-starship_553 %>%
  mutate(strain=str_split_fixed(elementID,"_",n=2)[,1])

starship_26_strains<-starship_553_info %>%
  filter(!str_detect(strain,pattern="^GCA")) %>%
  select(strain,elementLength)

# 对数据框 starship_26_strains 按 strain 分组并求 elementLength 的和
starship_summary <- starship_26_strains %>%
  group_by(strain) %>%
  summarise(starship_length = sum(elementLength, na.rm = TRUE))



# 读入435个菌株的基因组大小
col_name<-c("strain","genome_size")
genome_size<-read.table(file="genome_sizes_of_435strains_my_folder.txt",header=F,sep=" ",col.names=col_name)

genome_size1<-genome_size %>%
  mutate(strain=str_split_fixed(strain,pattern=".fasta:",n=2)[,1])

genome_size2<-genome_size1 %>%
  mutate(strain=gsub(
    pattern = "_([a-zA-Z]{2})",  # 匹配下划线后跟两个字母
    replacement = "-\\1",         # 替换为短横线加相同的两个字母
    strain)
  )

# 用left_join补充基因组长度
starship_and_genome_size<-left_join(starship_summary,genome_size2,by="strain")



# 读入
virulence_genes_435strains<-read.table(file="virulence_genes_in_435_strains_20250630.tsv",header=T, sep="\t")

colnames(virulence_genes_435strains)<-c("source_file","query_acc","q.start","q.end","subject_acc","s.start","s.end","evalue","alignment_length","identity")

# 选择需要的列
virulence_genes_435strains_1<-virulence_genes_435strains %>%
  select(source_file,query_acc) %>%
  rename(starship_name=source_file,
         virulence_gene=query_acc)

# 修改
virulence_genes_435strains_2<-virulence_genes_435strains_1 %>%
  mutate(strain=str_split_fixed(starship_name,"_",n=2)[,1]) %>%
  select(strain,virulence_gene)


# 读入365个毒力基因的长度信息
col_name_virulence<-c("protein","length")
length_of_virulence_gene<-read.table(file="protein_lengths_of_365virulence_genes.tsv",header=F,sep="\t",col.names=col_name_virulence)

# 用left_join补充毒力基因的长度
virulence_genes_length_435strains<-left_join(virulence_genes_435strains_2,length_of_virulence_gene,by=c("virulence_gene"="protein"))

# 筛选本项目组装的26个菌株
virulence_genes_length_26strains<-virulence_genes_length_435strains %>%
  filter(!str_detect(strain,"^GCA"))

# 根据蛋白序列长度计算基因长度
virulence_genes_length_26strains_1<-virulence_genes_length_26strains %>%
  mutate(gene_length=(length+1)*3) %>%
  select(strain,gene_length)

# 计算每个菌株的毒力基因总长度
virulence_gene_length_in_26strains<-virulence_genes_length_26strains_1 %>%
  group_by(strain) %>%
  summarise(virulence_gene_length = sum(gene_length, na.rm = TRUE))





# 读入26个菌株中毒力基因鉴定结果
virulecne_26strains<-read.table(file="364_virulence_genes_in_26strains_20250630.csv",header=T,sep=",")

# 用left_join补充毒力基因长度
virulence_length_in_26_strains<-left_join(virulecne_26strains,length_of_virulence_gene,by=c("sseqid"="protein"))


# 根据蛋白长度计算基因长度
virulence_length_in_26_strains_1<-virulence_length_in_26_strains %>%
  mutate(gene_length=(length+1)*3) %>%
  mutate(virulence_gene_length=gene_length*CopyNumber) 

# 选择需要的列
virulence_length_in_26_strains_2<-virulence_length_in_26_strains_1 %>%
  select(StrainID,virulence_gene_length)


# 计算最终每个菌株中毒力基因的长度
virulence_length_in_26_strains_3 <-virulence_length_in_26_strains_2 %>%
  group_by(StrainID) %>%
  summarise(total_virulence_gene_length = sum(virulence_gene_length, na.rm = TRUE))



# 给26个菌株中的starship包含的毒力基因长度增加一列
virulence_gene_length_in_starship<-virulence_gene_length_in_26strains %>%
  mutate(StrainID=str_split_fixed(strain,"-",n=2)[,1])

# 用left_join合并
virulence_gene_length_in_genome_and_starship<-left_join(virulence_gene_length_in_starship,virulence_length_in_26_strains_3,by="StrainID")

# 选择需要的列
virulence_gene_length_in_genome_and_starship_1<-virulence_gene_length_in_genome_and_starship %>%
  select(strain,virulence_gene_length,total_virulence_gene_length)


# 合并序列长度和毒力基因长度文件
virulence_gene_starship_info<-left_join(virulence_gene_length_in_genome_and_starship_1,starship_and_genome_size,by="strain")

# 增加一列species
virulence_gene_starship_info_1<-virulence_gene_starship_info %>%
  mutate(species=str_split_fixed(strain,"-",n=2)[,2])


virulence_gene_starship_info_2<-virulence_gene_starship_info_1 %>%
  mutate(species = case_when(
    species %in% c("Fu", "Fl", "Ni") ~ species,
    TRUE ~ "others"
  ))



# 确定species类型
species_type<-virulence_gene_starship_info_2 %>%
  count(species)



library(tidyverse)
library(ggpubr)  
library(rstatix) 

# 计算比率并准备数据
plot_data <- virulence_gene_starship_info_2 %>%
  mutate(
    starship_ratio = starship_length / genome_size,
    virulence_ratio = ifelse(total_virulence_gene_length > 0, 
                             virulence_gene_length / total_virulence_gene_length, 
                             NA_real_)
  ) %>%
  select(strain, species, starship_ratio, virulence_ratio) %>%
  pivot_longer(
    cols = c(starship_ratio, virulence_ratio),
    names_to = "ratio_type",
    values_to = "ratio_value"
  ) %>%
  mutate(
    ratio_type = factor(ratio_type,
                        levels = c("starship_ratio", "virulence_ratio"),
                        labels = c("Starship/Genome", "Virulence Gene/Total Virulence"))
  )

# 创建分面小提琴图的基础图形
p <- ggplot(plot_data, aes(x = ratio_type, y = ratio_value, fill = ratio_type)) +
  geom_violin(trim = TRUE, scale = "width", width = 0.7, alpha = 0.8) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 1, alpha = 0.7) +
  facet_wrap(~ species, ncol = 2, scales = "free_y") +
  labs(
    x = "Ratio Type",
    y = "Ratio Value",
    title = "Distribution of Genomic Ratios by Species"
  ) +
  scale_fill_manual(
    values = c("Starship/Genome" = "#F8766D", "Virulence Gene/Total Virulence" = "#00BFC4"),
    name = "Ratio Type"
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    strip.text = element_text(size = 12, face = "bold"),
    strip.background = element_rect(fill = "lightblue"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))

# 添加统计显著性并显示精确的p值
tryCatch({
  # 计算每个物种组的最大y值
  y_max <- plot_data %>%
    group_by(species) %>%
    summarise(max_y = max(ratio_value, na.rm = TRUE) * 1.15) %>%
    mutate(y.position = max_y)  # 确保列名为y.position
  
  # 执行分组统计检验（Wilcoxon配对秩和检验）
  stat_test <- plot_data %>%
    group_by(species) %>%
    wilcox_test(ratio_value ~ ratio_type, paired = TRUE) %>%
    add_significance() %>%
    # 创建格式化p值标签
    mutate(
      p_label = case_when(
        p < 0.001 ~ "p < 0.001",
        p < 0.01 ~ sprintf("p = %.3f", p),
        p < 0.05 ~ sprintf("p = %.3f", p),
        TRUE ~ sprintf("p = %.3f", p)
      )
    )
  
  # 添加位置信息 - 确保包含y.position列
  stat_test <- stat_test %>%
    left_join(y_max, by = "species") %>%
    mutate(
      x = 1.5,  # 放在两个小提琴图中间
      xmin = 1,  # 第一个小提琴图
      xmax = 2   # 第二个小提琴图
    )
  
  # 添加统计显著性到图形（显示精确p值）
  p <- p + 
    stat_pvalue_manual(
      stat_test, 
      label = "p_label",  # 使用自定义的p值标签
      tip.length = 0.01, 
      size = 4.5,
      inherit.aes = FALSE
    ) +
    labs(subtitle = "Paired Wilcoxon test results shown above each comparison")
  
}, error = function(e) {
  message("无法添加统计显著性: ", e$message)
  
  # 尝试使用更简单的方法添加显著性
  tryCatch({
    p <<- p + 
      stat_compare_means(
        aes(group = ratio_type),
        method = "wilcox.test",
        paired = TRUE,
        label = "p.format",  # 显示格式化的p值
        label.y.npc = 0.9,   # 放在图形顶部90%位置
        size = 4.5,
        vjust = 0.5,
        step.increase = 0.1
      ) +
      labs(subtitle = "Paired Wilcoxon test results shown above each comparison")
  }, error = function(e2) {
    message("备选方法也失败: ", e2$message)
    message("使用基础图形（无统计检验）")
  })
})

# 显示图形
print(p)

# 保存为PDF
ggsave(file.path(output_dir, "genomic_ratios_comparison_20250630_legacy_candidate.pdf"), 
       plot = p,
       device = "pdf")



