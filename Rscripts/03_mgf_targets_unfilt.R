# Jessica Blanton
# 2025

### First association of orthologous clusters with MGF annotations

library(tidyverse)

## Setup ----

analysis_dir <- "~/Dropbox/Tcruzi_Tulane/analysis_mgf_MS/"
setwd(analysis_dir)

# Load annotations data
load(file = "Rdata/gene_rough_annots.Rdata")

# Load orthofinder data
load(file = "input/OF_names.Rdata")
load(file = "input/OF_numeric.Rdata")

# Load search terms
load(file = "~/Dropbox/Tcruzi_Tulane/analysis_mgf_MS/Rdata/unfilt_searches.RData")

#### Function for counting each target group: ----
ct_target_terms_unfilt <- function(x){
  search_terms <- x

  # Get all genes matching annotation term as vector of strings
  search_genes <- gene_rough_annots[
    gene_rough_annots$annotation %in% search_terms,"geneID"] %>% unique
  gn_logic <- apply(OF_names, 1, function(row) 
    any(search_genes %in% unlist(strsplit(unlist(row),split = ", "))))
  
  # Get clusters of matched genes
  if (any(gn_logic==TRUE)) {
    groupnames <- OF_names[gn_logic, ] %>% rownames()
  }else {
    group_df <- OF_names %>% 
      filter(
        apply(., 1, function(row) any(
          sapply(search_genes, function(term) any(grepl(term, row))))
        )
      )
    groupnames <- group_df %>% rownames()
  }
  
  # All genes in associated clusters
  genes <- OF_names[rownames(OF_names) %in% groupnames,] %>% 
    unlist(use.names = F) %>% 
    strsplit(.,", ") %>% unlist() %>% .[!is.na(.)]
  
  # Subset numeric df to clusters of interest
  OF_num_df <- OF_numeric[rownames(OF_numeric) %in% groupnames,]
  
  # Create tally list
  ls_target <- list(search_genes,genes,groupnames,colSums(OF_num_df))
  names(ls_target) <- c("repgenes","genes","groups","counts")
  return(ls_target)
}

########### Count all groups ----
# tuzin
ls_uf_tuzin <- ct_target_terms_unfilt(search_tuzin)

### Cruzipan ----
ls_uf_cruzipain <- ct_target_terms_unfilt(search_cruzipain)

### Amastin ----
ls_uf_amastin <- ct_target_terms_unfilt(search_amastin)

### dispersed gene family protein 1 (DGF-1) ----
ls_uf_dgf1 <- ct_target_terms_unfilt(search_dgf1)

### TcMUCI ----
ls_uf_tcmucI <- ct_target_terms_unfilt(search_tcmucI)

### TcMUCII ----
ls_uf_tcmucII <- ct_target_terms_unfilt(search_tcmucII)

### TcMUCIII ----
ls_uf_tcmucIII <- ct_target_terms_unfilt(search_tcmucIII)

# There is overlap between I and II
ls_uf_tcmucI$groups[ls_uf_tcmucI$groups %in% ls_uf_tcmucII$groups]

### TcSMUGL ----
ls_uf_tcsmugL <- ct_target_terms_unfilt(search_tcsmugL)
# [1] "OG0000004" "OG0000259" "OG0000437" "OG0000496" "OG0000980" "OG0001088" "OG0008731"

### TcSMUGS ----
ls_uf_tcsmugS <- ct_target_terms_unfilt(search_tcsmugS)

# There is overlap between S and L
ls_uf_tcsmugL$groups[ls_uf_tcsmugL$groups %in% ls_uf_tcsmugS$groups]
# [1] "OG0000040" "OG0000632" "OG0001001"

### TcMUC (unassigned) ----
ls_uf_tcmuc <- ct_target_terms_unfilt(search_tcmuc)

### General mucin (unassigned) ----
ls_uf_mucingen <- ct_target_terms_unfilt(search_mucingen)

### mucin-associated surface protein MASP----
ls_uf_masp <- ct_target_terms_unfilt(search_masp)

### retrotransposon hot spot (RHS) protein ----
ls_uf_rhs <- ct_target_terms_unfilt(search_rhs)

### surface protease GP63, Leishmanolysin ----
ls_uf_gp63 <- ct_target_terms_unfilt(search_gp63)

### syntaxin binding protein ----
ls_uf_syntaxbind <- ct_target_terms_unfilt(search_syntaxbind)

### other syntaxin ----
ls_uf_syntax <- ct_target_terms_unfilt(search_syntax)

### target of rapamycin (TOR) kinase 1 ----
ls_uf_tork <- ct_target_terms_unfilt(search_tork)

### UDP-Gal or UDP-GlcNAc-dependent glycosyltransferase ----
ls_uf_udpdepglytran <- ct_target_terms_unfilt(search_udpdepglytran)

### trans-sialidases ----

ls_uf_transialI <- ct_target_terms_unfilt(search_transialI)

ls_uf_transialII <- ct_target_terms_unfilt(search_transialII)

ls_uf_transialIV <- ct_target_terms_unfilt(search_transialIV)

ls_uf_transialV_VI <- ct_target_terms_unfilt(search_transialV_VI)

ls_uf_transialIII_VII_VIII <- ct_target_terms_unfilt(search_transialIII_VII_VIII)

### trans-sialidase (unassigned) ----
ls_uf_transialgen <- ct_target_terms_unfilt(search_transial)

# Make sure all repgenes are found in total gene lists
lapply(mget(ls(pattern = "^ls_")), function(x) (x$repgenes %in% x$genes) %>% table)

## Save results ----
rm(list = (ls()[!ls() %in% (ls(pattern="ls_uf"))]))
save.image("Rdata/unfilt_lists.RData")

ls(pattern="^ls_uf") 
# [1] "ls_uf_amastin"              "ls_uf_cruzipain"            "ls_uf_dgf1"                
# [4] "ls_uf_gp63"                 "ls_uf_masp"                 "ls_uf_mucingen"            
# [7] "ls_uf_rhs"                  "ls_uf_syntax"               "ls_uf_syntaxbind"          
# [10] "ls_uf_tcmuc"                "ls_uf_tcmucI"               "ls_uf_tcmucII"             
# [13] "ls_uf_tcmucIII"             "ls_uf_tcsmugL"              "ls_uf_tcsmugS"             
# [16] "ls_uf_tork"                 "ls_uf_transialgen"          "ls_uf_transialI"           
# [19] "ls_uf_transialII"           "ls_uf_transialIII_VII_VIII" "ls_uf_transialIV"          
# [22] "ls_uf_transialV_VI"         "ls_uf_tuzin"                "ls_uf_udpdepglytran"       
