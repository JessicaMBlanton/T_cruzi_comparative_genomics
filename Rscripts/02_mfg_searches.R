# Jessica Blanton
# 2025

### Build search lists from terms found in these annotations
## Setup ----
library(tidyverse); packageVersion("tidyverse") # [1] ‘2.0.0’
library(xlsx); packageVersion("xlsx") # [1] ‘0.6.5’
setwd(getwd())

# load data
load(file = "Rdata/gene_rough_annots.Rdata")

########### Setup terms for all groups ----

### tuzin ----
# often found in amastin-tuzin gene cluster https://www.jbc.org/article/S0021-9258(19)80854-2/fulltext
search_tuzin <- gene_rough_annots[
  grepl("tuzin",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
  unique

### Amastin ----
search_amastin <- gene_rough_annots[
  grepl("amastin",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% unique

### Cruzipan ----
search_cruzipain <- gene_rough_annots$annotation%>%
  .[grepl("cruzipain|3.4.22.51",gene_rough_annots$annotation,ignore.case = T) & 
      !grepl("precursor",.)] %>% 
  unique

### dispersed gene family protein 1 (DGF-1) ----
search_dgf1 <- c(gene_rough_annots[
  grepl("dispersed",gene_rough_annots$annotation,ignore.case = T),"annotation"],
  gene_rough_annots[grepl("DGF-1",gene_rough_annots$annotation,ignore.case = T),"annotation"])%>%unique

### TcMUCI ----
search_tcmucI <- gene_rough_annots[
  grepl("TcMUCI |TcMUCI,",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% unique

### TcMUCII ----
# add first space or comma to avoid picking up TcIII
search_tcmucII <- gene_rough_annots[
  grepl("TcMUCII |TcMUCII,",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% unique

### TcMUCIII ----
search_tcmucIII <- gene_rough_annots[
  grepl("TcMUCIII|TSSA|Trypomastigote Small Surface Antigen",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
  unique

### TcSMUGL ----
search_tcsmugL <- gene_rough_annots[
  grepl("TcSMUGL |TcSMUGL,|TcSMUG L",
        gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
  c(.,"SMUG L protein") %>%
  unique

### TcSMUGS ----
search_tcsmugS <- gene_rough_annots[
  grepl("TcSMUGS |TcSMUGS,|TcSMUG S",
        gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
  c(.,"SMUG S protein") %>%
  unique

### TcMUC (unassigned) ----
search_tcmuc <- gene_rough_annots[
  grepl("TcMUC",
        gene_rough_annots$annotation, ignore.case = T),"annotation"] %>% 
  .[!. %in% c(search_tcmucI, search_tcmucII,search_tcmucIII,search_tcsmugL,search_tcsmugS)] %>% 
  unique

### General mucin (unassigned) ----
search_mucingen <- gene_rough_annots[
  grepl("Mucin-like glycoprotein|Mucin-like glycoprotein, putative|Mucin,|Mucin ",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>%
  .[!grepl("\\/",.)] %>%
  .[!grepl("Tc",.)] %>%
  .[!grepl("TASV",.)] %>%
  unique 

### mucin-associated surface protein MASP----
search_masp <- gene_rough_annots[gene_rough_annots$MA_annot%in%"MASP","annotation"]%>%unique

### retrotransposon hot spot (RHS) protein ----
search_rhs <- gene_rough_annots[
  grepl("retrotransposon hot spot|RHS",
        gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% unique

### surface protease GP63, Leishmanolysin ----
search_gp63 <- gene_rough_annots[grepl("3.4.24.36",gene_rough_annots$EC),"annotation"] %>% unique

### syntaxin binding protein ----
# gene_rough_annots[grepl("syntaxin binding protein",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% unique
search_syntaxbind <- gene_rough_annots[
  grepl("syntaxin|pfam=Sec1$",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
  .[grepl("bind",.,ignore.case = T)] %>% 
  unique

### other syntaxin ----
search_syntax <- gene_rough_annots[
  grepl("syntaxin",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
  .[!grepl("bind|Syntaxin_2",.)] %>% 
  unique

### target of rapamycin (TOR) kinase 1 ----
search_tork <- gene_rough_annots[
  grepl("target of rapamycin|TOR",gene_rough_annots$annotation),"annotation"] %>% 
  .[!grepl("mTOR",.)] %>% 
  .[grepl("kinase|TOR-like 1",.)] %>% 
  unique

### UDP-Gal or UDP-GlcNAc-dependent glycosyltransferase ----
search_udpdepglytran <- gene_rough_annots[
  grepl("dependent glycosyltransferase",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% unique

### trans-sialidases groups ----

# gp63 override, incomplete Tr-sialidase_C
rm_transial <- gene_rough_annots[
  (grepl("3.4.24.36", gene_rough_annots$EC) |
     grepl("Trans-sialidase of Trypanosoma hydrophobic C-terminal",gene_rough_annots$annotation)) &
    grepl("trans-sialidase",gene_rough_annots$annotation,ignore.case = T) ,"annotation"] %>% unique 

# trans-sialidase group I*
search_transialI <- gene_rough_annots$annotation%>%
  .[grepl("trans-sialidase",.,ignore.case = T) & 
      !. %in% rm_transial &
      grepl("Group I |Group I,",.)] %>% 
  unique

# trans-sialidase group II*
search_transialII <- gene_rough_annots$annotation%>%
  .[grepl("trans-sialidase",.,ignore.case = T) & 
      !. %in% rm_transial &
      grepl("Group II |Group II,",.)] %>% 
  c(., gene_rough_annots[
    grepl("surface protein-",gene_rough_annots$annotation,ignore.case = T),"annotation"])%>%
  unique

# trans-sialidase group IV*
search_transialIV <- gene_rough_annots$annotation%>%
  .[grepl("trans-sialidase",.,ignore.case = T) & 
      !. %in% rm_transial &
      grepl("Group IV |Group IV,",.)] %>% 
  unique

# # trans-sialidase group V*
# search_transialV <- gene_rough_annots[
# grepl("trans-sialidase",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
# .[grepl("Group V |Group V,",.)] %>% unique

# # trans-sialidase group VI*
# search_transialVI <- gene_rough_annots[
# grepl("trans-sialidase",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
# .[grepl("Group VI |Group VI,",.)] %>% unique

# trans-sialidase group V-VI*
search_transialV_VI <- gene_rough_annots$annotation%>%
  .[grepl("trans-sialidase",.,ignore.case = T) & 
      !gene_rough_annots$annotation %in% rm_transial &
      grepl("Group V |Group V,|Group VI |Group VI,",.)] %>% 
  c(., gene_rough_annots[
    grepl("amastigote surface protein.*4",gene_rough_annots$annotation,ignore.case = T),"annotation"])%>%
  unique

# # trans-sialidase group VII*
# search_transialVII <- gene_rough_annots[
# grepl("trans-sialidase",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
# .[grepl("Group VII |Group VII,",.)] %>% unique

# # # trans-sialidase group III/VII*
# search_transialIII_VII <- gene_rough_annots[
# grepl("trans-sialidase",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
# .[grepl("Group VII |Group VII,|Group III |Group III,",.)] %>% unique

# # # trans-sialidase group VIII*
# search_transialVIII <- gene_rough_annots[
# grepl("trans-sialidase",gene_rough_annots$annotation,ignore.case = T),"annotation"] %>% 
# .[grepl("Group VIII |Group VIII,",.)] %>% unique

# # trans-sialidase group III/VII*
search_transialIII_VII_VIII <- gene_rough_annots$annotation%>%
  .[grepl("trans-sialidase",.,ignore.case = T) & 
      !. %in% rm_transial &
      grepl("Group VII |Group VII,|Group III |Group III,|Group VIII |Group VIII,",.)] %>% 
  unique

### TS (unassigned) ----
search_transial <- gene_rough_annots$annotation%>%
  .[grepl("trans-sialidase",.,ignore.case = T) & 
      !. %in% rm_transial &
      !. %in% c(search_transialI, search_transialII,search_transialIV,search_transialV_VI,search_transialIII_VII_VIII)] %>% 
  unique

rm(list = (ls()[!ls() %in% (ls(pattern="search_"))]))
save.image("Rdata/unfilt_searches.RData")

ls(pattern = "search_")
# [1] "search_amastin"              "search_cruzipain"            "search_dgf1"                
# [4] "search_gp63"                 "search_masp"                 "search_mucingen"            
# [7] "search_rhs"                  "search_syntax"               "search_syntaxbind"          
# [10] "search_tcmuc"                "search_tcmucI"               "search_tcmucII"             
# [13] "search_tcmucIII"             "search_tcsmugL"              "search_tcsmugS"             
# [16] "search_tork"                 "search_transial"             "search_transialI"           
# [19] "search_transialII"           "search_transialIII_VII_VIII" "search_transialIV"          
# [22] "search_transialV_VI"         "search_tuzin"                "search_udpdepglytran"       

##### Export search terms collections
setwd("/Users/good_deeds/Dropbox/Tcruzi_Tulane/analysis_mgf_MS/")

load(file = "Rdata/unfilt_searches.RData")
# load(file = "Rdata/mgf_annot_ct.Rdata")
# View(mgf_annot_ct)

# Write each dataframe in the list to a separate sheet in an excel file

system("rm export_tables/search_terms.xlsx")

dfnames_search <- ls(pattern = "search_")

for(j in 1:length(dfnames_search)) {
  write.xlsx(get(dfnames_search[j]),
             file = "export_tables/search_terms.xlsx",
             sheetName = dfnames_search[j],
             append = TRUE,
             row.names = F,
             col.names = F)
}
