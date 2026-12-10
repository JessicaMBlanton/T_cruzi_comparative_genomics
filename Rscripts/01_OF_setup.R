
# Import Orthofinder gene clusters

# OF_names_mult <- read.table(
#   file="/Users/good_deeds/Dropbox/Tcruzi_Tulane/data_AuCoMe/run_060525/OrthoFinder/Results_Jun05/Orthogroups/Orthogroups.tsv", 
#   sep = "\t", comment.char = "", header = T, check.names = F, row.names = 1)%>%
#   .[,!(names(.) %in% excld_gnome)]%>% 
#   mutate_all(~na_if(., ''))
# 
OF_names_ua <- read.table(
  file="input/Orthogroups/Orthogroups_UnassignedGenes.tsv",
  sep = "\t", comment.char = "", header = T, check.names = F, row.names = 1)%>%
  # .[,!(names(.) %in% excld_gnome)]%>%
  mutate_all(~na_if(., ''))

# OF_names <- bind_rows(OF_names_mult,OF_names_ua)

# replace each new tag with the original

# for (j in 1:length(index_loci_files)){
# # for (j in 2){
#     
#   names(index_loci_files)[j]%>%print
#   GENOME <- names(index_loci_files)[j]
#   MAP <- index_loci_files[[j]]
#   
#   for (i in 1:nrow(index_loci_files[[j]])){
#     
#     OF_names[,GENOME] <- 
#       gsub(MAP$locus_tag[i], MAP$old_locus_tag[i], OF_names[,GENOME])
#   }
# }

# write.table(OF_names, "/Users/good_deeds/Dropbox/Tcruzi_Tulane/data_AuCoMe/run_060525/OrthoFinder/Results_Jun05/Orthogroups/Orthogroups.GeneIDs.tsv",
#             sep = "\t", row.names = T)

# OF_names_mult%>%dim # [1] 15995    35
# OF_names_ua%>%dim # [1] 12620    35

# import file with original locus names
OF_names <- read.table(
  file="input/Orthogroups/Orthogroups.GeneIDs.tsv",
  sep = "\t", comment.char = "", header = T, check.names = F, row.names = 1)%>%
  # .[,!(names(.) %in% excld_gnome)]%>%
  mutate_all(~na_if(., ''))

OF_names%>%dim # [1] 28615    35

OF_numeric_mult <- read.table(
  file="input/Orthogroups/Orthogroups.GeneCount.tsv", 
  sep = "\t", comment.char = "", header = T, check.names = F, row.names = 1)%>%
  # .[,!(names(.) %in% excld_gnome)] %>%
  select(-Total)

OF_numeric_ua <- OF_names_ua
OF_numeric_ua[!is.na(OF_numeric_ua)] <- 1
OF_numeric_ua <- apply(OF_numeric_ua, 2, as.numeric)%>%data.frame()%>%rename(`9280cl2`=X9280cl2)

OF_numeric <- bind_rows(OF_numeric_mult,OF_numeric_ua)

OF_numeric_mult%>%dim # [1] 15995    35
OF_numeric_ua%>%dim # [1] 12620    35
OF_numeric%>%dim # [1] 28615    35

save(OF_names,file = "Rdata/OF_names_current.Rdata")
save(OF_numeric,file = "Rdata/OF_numeric_current.Rdata")
write.table(OF_names, "export_tables/Orthogroups.GeneIDs.tsv", quote = F)
write.table(OF_numeric, "export_tables/Orthogroups.GeneCounts.tsv", quote = F)
