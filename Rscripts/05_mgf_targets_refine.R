# Jessica Blanton
# 2025

# Final selection of orthologous groups per mgf category
# Refined to majority annotation

library(tidyverse)

## Setup ----
analysis_dir <- "~/Dropbox/Tcruzi_Tulane/analysis_mgf_MS/"
setwd(analysis_dir)

# Load data
load(file = "Rdata/gene_rough_annots.Rdata")
load(file = "input/OF_names.Rdata")
load(file = "input/OF_numeric.Rdata")

load(file = "Rdata/unfilt_searches.RData")
load(file = "Rdata/rmgp_lists.RData")

# Load count function
source("~/Dropbox/Tcruzi_Tulane/analysis_mgf_OF/Rscripts/ct_target_terms.R")


########### Count all groups per category----

### tuzin ----
ls_tuzin <- ct_target_terms(search_tuzin,rmgp_tuzin)

### Cruzipan ----
ls_cruzipain <- ct_target_terms(search_cruzipain,rmgp_cruzipain)

### Amastin ----
ls_amastin <- ct_target_terms(search_amastin,rmgp_amastin)

### dispersed gene family protein 1 (DGF-1) ----
ls_dgf1 <- ct_target_terms(search_dgf1,rmgp_dgf1)

### TcMUCI ----
ls_tcmucI <- ct_target_terms(search_tcmucI,rmgp_tcmucI)

### TcMUCII ----
ls_tcmucII <- ct_target_terms(search_tcmucII,rmgp_tcmucII)

### TcMUCIII ----
ls_tcmucIII <- ct_target_terms(search_tcmucIII,rmgp_tcmucIII)

### TcSMUGL ----
ls_tcsmugL <- ct_target_terms(search_tcsmugL,rmgp_tcsmugL)

### TcSMUGS ----
ls_tcsmugS <- ct_target_terms(search_tcsmugS,rmgp_tcsmugS)

### TcMUC (unassigned) ----

# Add the assigned groups to the remove group
rmgp_tcmuc_combo <- c(rmgp_tcmuc, ls_tcmucI$groups,
                      ls_tcmucII$groups,
                      ls_tcmucIII$groups,
                      ls_tcsmugL$groups,
                      ls_tcsmugS$groups) %>% unique

ls_tcmuc <- ct_target_terms(search_tcmuc,rmgp_tcmuc_combo)

### General mucin (unassigned) ----
rmgp_mucingen_combo <- c(rmgp_tcmuc_combo, rmgp_mucingen, ls_tcmuc$groups) %>% unique
ls_mucingen <- ct_target_terms(search_mucingen, rmgp_mucingen_combo)
ls_tcmuc$groups[ls_tcmuc$groups %in% ls_mucingen$groups]

### mucin-associated surface protein MASP----
ls_masp <- ct_target_terms(search_masp,rmgp_masp)

### retrotransposon hot spot (RHS) protein ----
ls_rhs <- ct_target_terms(search_rhs,rmgp_rhs)

### surface protease GP63, Leishmanolysin ----
ls_gp63 <- ct_target_terms(search_gp63,rmgp_gp63)

### syntaxin binding protein ----
ls_syntaxbind <- ct_target_terms(search_syntaxbind,rmgp_syntaxbind)

### other syntaxin ----
ls_syntax <- ct_target_terms(search_syntax,rmgp_syntax)

### target of rapamycin (TOR) kinase 1 ----
ls_tork <- ct_target_terms(search_tork,rmgp_tork)

### UDP-Gal or UDP-GlcNAc-dependent glycosyltransferase ----
ls_udpdepglytran <- ct_target_terms(search_udpdepglytran,rmgp_udpdepglytran)

### trans-sialidase ALL ----

ls_transialI <- ct_target_terms(search_transialI,rmgp_transialI)
ls_transialII <- ct_target_terms(search_transialII,rmgp_transialII)
ls_transialIV <- ct_target_terms(search_transialIV,rmgp_transialIV)
ls_transialV_VI <- ct_target_terms(search_transialV_VI,rmgp_transialV_VI)
# ls_transialIII_VII <- ct_target_terms(search_transialIII_VII,rmgp_transialIII_VII)
# ls_transialVIII <- ct_target_terms(search_transialVIII,rmgp_transialVIII)
ls_transialIII_VII_III <- ct_target_terms(search_transialIII_VII_VIII,rmgp_transialIII_VII_VIII)

# Add Group-assigned OGs to the remove list
rmgp_transialgen_combo <- c(rmgp_transialgen,
                            ls_transialI$groups,
                            ls_transialII$groups,
                            ls_transialIV$groups,
                            ls_transialV_VI$groups,
                            ls_transialIII_VII_III$groups) %>% unique

ls_transialgen <- ct_target_terms(search_transial,rmgp_transialgen_combo)

# Check overlap# Check overlap# Check overlap
ls_transialgen$groups[ls_transialgen$groups %in% ls_transialI$groups]
ls_transialgen$groups[ls_transialgen$groups %in% ls_transialII$groups]
ls_transialgen$groups[ls_transialgen$groups %in% ls_transialIV$groups]
ls_transialgen$groups[ls_transialgen$groups %in% ls_transialV_VI$groups]
ls_transialgen$groups[ls_transialgen$groups %in% ls_transialIII_VII_III$groups]

## Save results of searches (remove non-target items) ----

rm(list = (ls()[!ls() %in% (ls(pattern="ls_"))]))
rm(list = ls(pattern="ls_uf"))
ls(pattern="^ls_")

save.image("Rdata/filt_lists.RData")

## Bind results----
mgf_nlg_ct <-data.frame(
  amastin=ls_amastin$counts,
  cruzipain=ls_cruzipain$counts,
  DGF_1=ls_dgf1$counts,
  GP63=ls_gp63$counts,
  MASP=ls_masp$counts,
  RHS=ls_rhs$counts,
  syntaxin=ls_syntax$counts,
  syntaxin_binding=ls_syntaxbind$counts,
  "mucin_gen"=ls_mucingen$counts,
  "TcMUC_gen"=ls_tcmuc$counts,
  "TcMUC_I"=ls_tcmucI$counts,
  "TcMUC_II"=ls_tcmucII$counts,
  TcMUC_III=ls_tcmucIII$counts,
  "TcSMUG_L"=ls_tcsmugL$counts,
  "TcSMUG_S"=ls_tcsmugS$counts,
  TOR_kinase=ls_tork$counts,
  "TS_gen"=ls_transialgen$counts,
  TS_I=ls_transialI$counts,
  TS_II=ls_transialII$counts,
  TS_IV=ls_transialIV$counts,
  TS_V_VI=ls_transialV_VI$counts,
  TS_III_VII_VIII=ls_transialIII_VII_III$counts,
  tuzin=ls_tuzin$counts,
  UDP_Gal_dependent_glycosyltransferase=ls_udpdepglytran$counts)

ncol(mgf_nlg_ct)

mgf_nlg_ct_t <- mgf_nlg_ct%>%t%>%data.frame()

# Add annotations as new column
annot <- (mgf_nlg_ct_t%>%rownames)
mgf_annot_ct <- cbind(annot,mgf_nlg_ct_t)

# Cleanup names
names(mgf_annot_ct) <- gsub("^X","",names(mgf_annot_ct))
# mgf_nlg_annot_ct$annot%>%data.frame()

dim(mgf_annot_ct)
# [1] 24 36

# Save/Export count table
save(mgf_annot_ct,file = "Rdata/mgf_annot_ct.Rdata")

#### Export table ----

write_tsv(mgf_annot_ct,file =
            paste0("export_tables/multigene_cts_",format(Sys.time(),"%m%d%y"),".tsv"))



