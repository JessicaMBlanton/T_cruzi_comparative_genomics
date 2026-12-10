#### Code for identifying non-targets in groups
majestimate_50_df <- function(x,y,z){
  LST <- x
  SEARCH <- y
  IGNORE <- z

  nt_df_table <- data.frame(group=NA,
                            group_total=NA,
                            group_ntpct=NA,
                            cat=NA,
                            annot=NA,
                            count=NA)
  
  for (i in 1:length(LST$groups)){
    # Per group
    tgroup <- LST$groups[i]

    # List all gene annotations 
    tgroup_genes <- OF_names[rownames(OF_names) %in% tgroup,] %>% 
      unlist(use.names = F) %>% 
      strsplit(.,", ") %>% unlist() %>% .[!is.na(.)]
    
    
    # Retrieve and class annotations, removing "hypothetical protein"
    MAtarget <- gene_rough_annots[gene_rough_annots$geneID %in% tgroup_genes,"annotation"] %>% 
      .[grepl("hypothetical protein|
   ^Protein of unknown function \\(.*\\), putative$|
       ^Domain of unknown function \\(.*\\), putative$",.)] %>% 
      .[grepl(";MA=",.)] %>% 
      .[. %in% SEARCH]
    
    ectarget <- gene_rough_annots[gene_rough_annots$geneID %in% tgroup_genes,"annotation"] %>% 
      .[grepl("hypothetical protein|
   ^Protein of unknown function \\(.*\\), putative$|
       ^Domain of unknown function \\(.*\\), putative$",.)] %>% 
      .[grepl(";EC=",.)] %>% 
      .[. %in% SEARCH]
    
    pfamtarget <- gene_rough_annots[gene_rough_annots$geneID %in% tgroup_genes,"annotation"] %>% 
      .[grepl("hypothetical protein|
   ^Protein of unknown function \\(.*\\), putative$|
       ^Domain of unknown function \\(.*\\), putative$",.)] %>% 
      .[grepl(";pfam=",.)] %>% 
      .[. %in% SEARCH]
    
    target <- gene_rough_annots[gene_rough_annots$geneID %in% tgroup_genes,"annotation"] %>% 
      .[!grepl("hypothetical protein",.)] %>% 
      .[!grepl("^Protein of unknown function \\(.*\\), putative$",.)] %>% 
      .[!grepl("^Domain of unknown function \\(.*\\), putative$",.)] %>% 
      c(.,ectarget, pfamtarget, MAtarget) %>% 
      .[. %in% SEARCH]
    
    non_target <- gene_rough_annots[gene_rough_annots$geneID %in% tgroup_genes,"annotation"] %>% 
      .[!grepl("hypothetical protein",.)] %>% 
      .[!grepl("^Protein of unknown function \\(.*\\), putative$",.)] %>% 
      .[!grepl("^Domain of unknown function \\(.*\\), putative$",.)] %>% 
      .[!. %in% c(SEARCH, IGNORE)]
    
    # evaluate target cts vs non-target cts for: target (T/F)
    if (length(target) <= length(non_target)) {
      group_ct <- sum(length(target),length(non_target))
      group_ntpct <- length(non_target)/group_ct*100
      
      nt_df_table <- cbind(tgroup,group_ct,group_ntpct,"non_target",(non_target %>% table %>% data.frame)) %>% 
        rename("group"=1,"group_total"=2,"group_ntpct"=3, "cat"=4, "annot"=5, "count"=6) %>% 
        rbind(nt_df_table,.)
      
      nt_df_table <- cbind(tgroup,group_ct,group_ntpct,"target",(target %>% table %>% data.frame)) %>% 
        rename("group"=1,"group_total"=2,"group_ntpct"=3, "cat"=4, "annot"=5, "count"=6) %>% 
        rbind(nt_df_table,.)
    }
  }
  nt_df <- nt_df_table[complete.cases(nt_df_table),]
  return(nt_df)
  
}
