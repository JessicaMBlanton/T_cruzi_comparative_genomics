#### Code for counting each target group, refined
ct_target_terms <- function(x,y){
  
  search_terms <- x
  rmgroups <- y
  
  # Get all genes matching annotation term as vector of strings
  search_genes <- gene_rough_annots[
    gene_rough_annots$annotation %in% search_terms,"geneID"] %>% unique
  
  # For each gene, get logical finding gene cluster in names df
  gn_logic <- apply(OF_names, 1, function(row) any(
    search_genes %in% unlist(strsplit(unlist(row),split = ", "))))
  
  if (any(gn_logic==TRUE)) {
    
    # Get cluster TRUE# get cluster of matched gene
    # Remove non-majority groups
    groupnames <- OF_names[gn_logic, ] %>% rownames() %>% 
      .[!. %in% (rmgroups)]
    
  }else {
    group_df <- OF_names %>% 
      filter(
        apply(., 1, function(row) any(
          sapply(search_genes, function(term) any(grepl(term, row))))
        )
      )
    # Get group names, remove non-majority groups
    groupnames <- group_df %>% rownames() %>% 
      .[!. %in% (rmgroups)]
    
  }
  
  genes <- OF_names[rownames(OF_names) %in% groupnames,] %>% 
    unlist(use.names = F) %>% 
    strsplit(.,", ") %>% unlist() %>% .[!is.na(.)]
  
  # Subset numeric df to clusters of interest
  OF_num_df <- OF_numeric[rownames(OF_numeric) %in% groupnames,]
  
  # Create sum list
  colSums(OF_num_df,na.rm = T)
  
  ls_target <- list(search_genes,genes,groupnames,colSums(OF_num_df))
  names(ls_target) <- c("repgenes","genes","groups","counts")
  return(ls_target)
}
