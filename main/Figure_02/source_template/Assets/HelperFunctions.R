assign_metadata_internal <- function(tree_data, metadata_col){
  cc = metadata_col
  td = tree_data
  node_id_left = td$node[!td$isTip]
  tip_ids_to_avoid = td$node[td$isTip & is.na(td[[cc]])] # some tips does not have section assignment, so should be avoided
  get_node_col <- function(node_id, td, cc){
    return(td[which(td$node==node_id), ][[cc]])
  }
  node_id = node_id_left[1]
  while (length(node_id_left)>0){
    child_ids = td[which(td$parent == node_id), ]$node
    child_ids = child_ids[child_ids!=node_id]
    child_labs= sapply(child_ids, function(x){
      label_ = get_node_col(x, td, cc)})
    names(child_labs) = child_ids
    child_labs = child_labs[!names(child_labs) %in% tip_ids_to_avoid]
    if (!any(is.na(child_labs))){
      possible_labs = unique(child_labs)
      if (length(possible_labs)==1){td[[cc]][td$node==node_id] = possible_labs}
      else {td[[cc]][td$node==node_id] = "mixed"}
      node_id_left = node_id_left[node_id_left != node_id]
      node_id = node_id_left[1]
      next
    } else {
      node_id = names(child_labs[is.na(child_labs)])[1]
      next
    }
  }
  return(td)
}

assign_metadata_internal2 <- function(tree_data, metadata_col){
  cc = metadata_col
  td = tree_data
  ## node to assign metadata are only the internal node
  node_id_left = td$node[!td$isTip]
  ## some tip don't have the metadata and therefore should be avoided
  tip_ids_to_avoid = td$node[td$isTip & is.na(td[[cc]])]
  
  get_node_col <- function(node_id, td, cc){
    # get the metadata value of selected node
    return(td[which(td$node==node_id), ][[cc]])
  }
  ## node to assign, start from the first node in node_id_left
  node_id = node_id_left[1]
  while (length(node_id_left)>0){
    # assign the metadata based on its child
    child_ids = td[which(td$parent == node_id), ]$node
    ## remove the node_id itself from the child node id list
    child_ids = child_ids[child_ids!=node_id]
    # get the metadata for the child ids
    child_labs= sapply(child_ids, function(x){
      label_ = get_node_col(x, td, cc)})
    names(child_labs) = child_ids
    # remove the child id labs if the child id is in tip_ids_to_avoid list
    child_labs = child_labs[!names(child_labs) %in% tip_ids_to_avoid]
    # if no element in child_labs, that's because all the child_id is in tip_ids_to_avoid,
    #   which make this node_id the node to avoid, so append the tip_ids_to_avoid, and remove
    #   it from the node_id_left list and start from the next one
    if (length(child_labs)==0){
      node_id_left = node_id_left[node_id_left != node_id]
      tip_ids_to_avoid = c(tip_ids_to_avoid, node_id)
      node_id = node_id_left[1]
      next
    }
    # if all child_labs are valid labels (without NA)
    if (!any(is.na(child_labs))){
      possible_labs = count_labs(child_labs) # count the occurance of different metadata column values 
      td[[cc]][td$node==node_id] = possible_labs
      node_id_left = node_id_left[node_id_left != node_id]
      node_id = node_id_left[1]
      next
    } else { # if any child tip has NA as label and not in avoid list, then check the label for this id next
      node_id = names(child_labs[is.na(child_labs)])[1]
      next
    }
  }
  return(td)
}

count_labs <- function(labs){
  cts = list()
  for (ll in seq_along(labs)){
    ll_s = str_split(labs[ll], ";", simplify = T) %>% as.vector()
    ll_ct = lapply(ll_s, function(x){
      tt = str_split(x, ":")[[1]]
      tt_out = data.frame(Name = tt[1], Ct = ifelse(is.na(tt[2]), 1, as.numeric(tt[2])))
      return(tt_out)})
    cts[[ll]] = do.call("rbind", ll_ct)
  }
  cts_out = do.call("rbind", cts) %>% group_by(Name) %>% summarise(Ct = sum(Ct)) %>%
    mutate(Labs = paste(Name, Ct, sep = ":")) %>% 
    summarise(Labs = paste(Labs, collapse = ";")) %>% pull(Labs)
  return(cts_out)
  
}

assess_purity <- function(vectors){
  if (length(vectors)==1){
    if (is.na(vectors)){
      return(NA)
    }
    dat = str_split(vectors, ";", simplify = T) %>% t() %>% as.data.frame() %>%
      separate(V1, into = c("Sections", "Count"), sep = ":") %>% 
      mutate(Count = ifelse(is.na(Count), 1, as.numeric(Count)), Purity = round(Count/sum(Count), 3)) %>%
      filter(Purity == max(Purity)) %>% unite(Label, Sections, Count, Purity, sep = ":") %>%
      pull(Label)
    return(dat)
  } else {
    dats = sapply(vectors, assess_purity)
    return(dats)
  }
}


anno_sum <- function(dat_path){
  strain_id = dat_path %>% basename() %>% gsub("\\..*$", "", .)
  anno <- read.table(dat_path,
                     header = T, sep = "\t", na.strings = "", quote = "")
  anno_sum <- anno %>% 
    mutate(Flag_anno = ifelse(is.na(InterPro), 
                              ifelse(is.na(EggNog), 0, 1),
                              1)) %>%
    group_by(Feature, Flag_anno) %>% summarise(N = n()) %>% ungroup() %>%
    mutate(StrainID = strain_id)
  return(anno_sum)
}


fix_N0_tsv <- function(path_to_N0){
  ## This function is to process the orthofinder output N0.tsv for Fungi project
  ##  things is fixed include: A. .protein in the end, B. _Fu_flye in the name of strain,
  ##  C. Aspergillus et al. species name before GCAxxxx, D. The starting X in the name of strain
  ## Output:
  ##  gene_tbl, in its original format, 
  ##    columns are HOG, OG, Gene.Tree.Parent.Clade + Strains
  ##    rows are the HOG and corresponding gene name (funannotate predicted gene name)
  gene_tbl <- read.table(path_to_N0, sep = "\t", header = T, na.strings = "")
  colnames(gene_tbl) <- 
    gsub(".proteins$|_\\w+_flye|^Aspergillus_.+__|^X", "", colnames(gene_tbl))
  return(gene_tbl)
}

convert_N0_to_og <- function(fixed_N0){
  ## 
  
  og_tbl <- fixed_N0 %>% 
    mutate(across(-c(1:3), ~str_count(string = .x, pattern = ",") + 1)) %>%
    select(-OG, -Gene.Tree.Parent.Clade) %>%
    column_to_rownames(var = "HOG") %>% t() %>% as.data.frame()
  return(og_tbl)
}


get_stats_pan <- function(og_tbl){
  # This function is to get summarized pangenome stats for a cleaned ortholog table
  #
  # Arguments:
  #   og_tbl_fil, this is the processed og_tbl, the columns are the HOG id, the rows
  ##      are the strain ID, the cells are gene copy number
  nstrains <- nrow(og_tbl)  # number of strains in the og table
  softcore = 0.95
  shell = c(0.1, 0.95)
  cloud = 0.1
  og_ct <- sapply(og_tbl, function(x){length(x[!is.na(x)])})   # a named character vector, prevalence of each HOG in nstrains
  og_pan <- og_ct[og_ct>0] %>% names() # HOG names in pangenome
  og_core <- og_ct[og_ct==nstrains] %>% names() #HOG names as core genes aka in all species
  og_softcore <- og_ct[og_ct > softcore * nstrains] %>% names() #HOG names as softcore
  og_shell <- og_ct[og_ct> shell[1]*nstrains & og_ct<=shell[2]*nstrains] %>% names() # shell
  og_cloud <- og_ct[og_ct>0 & og_ct <= cloud * nstrains] %>% names() # cloud
  og_ss <- og_ct[og_ct==1]%>% names() #species-specific og, only in 1 species
  cat(paste("Pan-gene: In at least 1 strains;
              Core genes: At least 1 copy in all strains;
              Softcore: At least 1 copy in at least", softcore, "of strains;
              Shell: At least 1 copy in ", shell[1], "to", shell[2], "of Strians;
              Cloud: At least 1 copy in <=", cloud, "of strains;
              Strain specific: At least 1 copy in only 1 strain"))
  out <- list(pan = og_pan, core = og_core, softcore = og_softcore, shell = og_shell,
              cloud = og_cloud, ss = og_ss)
  return(out)
}


get_gene_from_N0 <- function(HOG_, tbl){
    row = tbl %>% filter(HOG == HOG_)
    genelist = row[, -c(1:3)] %>% t() %>% as.data.frame()
    genevector = structure(.Data = genelist[[1]], names = rownames(genelist))
    genevector = genevector[!is.na(genevector)]
    if (length(genevector)>0) {
        dat_out = data.frame(OG = HOG_, StrainID = names(genevector), GeneID = genevector)
    } else {
        dat_out = data.frame(OG = HOG_, StrainID = NA, GeneID = NA)
    }
    return(dat_out)
}
