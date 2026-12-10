# Jessica Blanton
# 2025

## Identify orthologous groups with a majority non-target annotations

analysis_dir <- "~/Dropbox/Tcruzi_Tulane/analysis_mgf_MS/"
setwd(analysis_dir)

library(magrittr)
library(tidyverse)

# Load data
load(file = "Rdata/gene_rough_annots.Rdata")
load(file = "input/OF_names.Rdata")
load(file = "input/OF_numeric.Rdata")

load(file = "Rdata/unfilt_searches.RData")
load(file = "Rdata/unfilt_lists.RData")

# Function to evaluate 50/50 assignments:
# Target terms must be more than 50% of annotations of a group
# Terms ignored:
# "hypothetical protein"
# "Protein of unknown function \\("
# "Domain of unknown function \\("
source("Rscripts/majestimate_50_df.R")


###################
# Amastin example:
# these transmembrane glycoproteins, may be miss-assigned, but also may be 
# associated with genes of known functions, such as RNA polymerase Rpb6, tuzin

################### ----
# Tuzin
nt_tuzin <- majestimate_50_df(ls_uf_tuzin, search_tuzin, "none")

# Amastin
nt_amastin <- majestimate_50_df(ls_uf_amastin, search_amastin, "none")

# Cruzipain
add_cruzipain <- gene_rough_annots[
  grepl("papain", gene_rough_annots$annotation, ignore.case = T), "annotation"] %>% 
  unique
add_ignore_cruzipain <-  gene_rough_annots[
  grepl("papain|cysteine peptidase|cysteine proteinase", 
        gene_rough_annots$annotation, ignore.case = T), "annotation"] %>% 
  unique
nt_cruzipain <- majestimate_50_df(ls_uf_cruzipain, 
                                  c(search_cruzipain, add_cruzipain), 
                                  add_ignore_cruzipain)

# Dispersed gene family protein 1 DGF1 
nt_dgf1 <- majestimate_50_df(ls_uf_dgf1, search_dgf1, "none")

# Surface protease GP63, Leishmanolysin
add_ignore_gp63 <- gene_rough_annots[
  grepl("GP63|Leishmanolysin|major surface protease", 
        gene_rough_annots$annotation, ignore.case = T), "annotation"] %>% 
  unique %>% .[!. %in% search_gp63]
nt_gp63 <- majestimate_50_df(ls_uf_gp63, c(search_gp63), add_ignore_gp63)

# retrotransposon hot spot (RHS) protein
add_rhs <- gene_rough_annots[
  grepl("retrotranspo", gene_rough_annots$annotation, ignore.case = T), "annotation"] %>% 
  unique
nt_rhs <- majestimate_50_df(ls_uf_rhs, c(search_rhs, add_rhs), "none")

# syntaxin
add_ignore_syntax <- gene_rough_annots[
  grepl("SNARE|vesicle-associated membrane protein", 
        gene_rough_annots$annotation, ignore.case = F), "annotation"] %>% 
  unique
nt_syntax <- majestimate_50_df(ls_uf_syntax, search_syntax, add_ignore_syntax)

add_ignore_syntaxbind <- gene_rough_annots[
  grepl("Sec1", gene_rough_annots$annotation, ignore.case = F), "annotation"] %>% 
  unique
nt_syntaxbind <- majestimate_50_df(ls_uf_syntaxbind, 
                                   search_syntaxbind, 
                                   add_ignore_syntaxbind)

# target of rapamycin (TOR) kinase 1
ignore_add_tork <- c("GPI inositol deacylase precursor, putative")
nt_tork <- majestimate_50_df(ls_uf_tork, search_tork, ignore_add_tork)

# MASPs

add_ignore_masp <- gene_rough_annots[
  grepl("DUF3720", gene_rough_annots$annotation, ignore.case = T) |
    grepl("DUF3682", gene_rough_annots$annotation, ignore.case = T), "annotation"] %>% 
  unique
nt_masp <- majestimate_50_df(ls_uf_masp, c(search_masp), add_ignore_masp)

### Mucins ----
add_ignore_tcmuc <- gene_rough_annots[
  grepl("TcMUC", gene_rough_annots$annotation, ignore.case = T), "annotation"] %>% 
  .[!grepl("TcMUCI|TcMUCV", . , ignore.case = T)] %>% unique

nt_tcmucI <- majestimate_50_df(ls_uf_tcmucI, c(search_tcmucI), 
                               c(add_ignore_tcmuc, search_mucingen))
nt_tcmucII <- majestimate_50_df(ls_uf_tcmucII, c(search_tcmucII), 
                                c(add_ignore_tcmuc, search_mucingen))
nt_tcmucIII <- majestimate_50_df(ls_uf_tcmucIII, c(search_tcmucIII), 
                                 c(add_ignore_tcmuc, search_mucingen))

nt_tcsmugL <- majestimate_50_df(ls_uf_tcsmugL, c(search_tcsmugL), 
                                c(add_ignore_tcmuc, search_mucingen))
nt_tcsmugS <- majestimate_50_df(ls_uf_tcsmugS, c(search_tcsmugS), 
                                c(add_ignore_tcmuc, search_mucingen))

# TcMUC (unassigned) 
nt_tcmuc <- majestimate_50_df(ls_uf_tcmuc, c(search_tcmuc), search_mucingen)

# General mucin (unassigned)
nt_mucingen <- majestimate_50_df(ls_uf_mucingen, c(search_mucingen), "none")

# Trans-sialidases

add_ignore_transialgen <-
  c(gene_rough_annots[gene_rough_annots$orig_annotation %in%
                        "BNR repeat-like domain containing protein, putative", "annotation"], 
    gene_rough_annots[gene_rough_annots$orig_annotation %in% 
                        "BNR repeat-like domain/Protein of unknown function (DUF3676), putative", "annotation"], 
    gene_rough_annots[gene_rough_annots$orig_annotation %in% 
                        "BNR repeat-like domain/Concanavalin A-like lectin/glucanases superfamily, putative", "annotation"], 
    gene_rough_annots$annotation %>%
      .[grepl("Trans-sialidase of Trypanosoma hydrophobic C-terminal", .)] %>% 
      .[!grepl("Leishmanolysin|gp63|Retrotransposon hot spot|RNase H|Mucin|
               Elongation factor 1 gamma|EF1|Dispersed gene family", ., ignore.case = T)]) %>% 
  .[!grepl("3.4.24.36", .)] %>% unique

add_ignore_transial <- 
  gene_rough_annots$annotation %>% 
  .[grepl("trans-sialidase", ., ignore.case = T)] %>% 
  .[!grepl("Group", .)] %>% 
   c(., add_ignore_transialgen) %>% 
  .[!grepl("3.4.24.36", .)] %>% 
  unique


nt_transialgen <- majestimate_50_df(
  ls_uf_transialgen, c(search_transial), add_ignore_transialgen )

nt_transialI <- majestimate_50_df(ls_uf_transialI, 
                                  c(search_transialI), 
                                  c(search_transial, add_ignore_transial))

nt_transialII <- majestimate_50_df(ls_uf_transialII, 
                                   c(search_transialII), 
                                   c(search_transial, add_ignore_transial))

nt_transialIV <- majestimate_50_df(ls_uf_transialIV, 
                                   c(search_transialIV), 
                                   c(search_transial, add_ignore_transial))

nt_transialV_VI <- majestimate_50_df(ls_uf_transialV_VI, 
                                     c(search_transialV_VI), 
                                     c(search_transial, add_ignore_transial))

nt_transialIII_VII_VIII <- majestimate_50_df( ls_uf_transialIII_VII_VIII, 
  c(search_transialIII_VII_VIII), 
  c(search_transial, add_ignore_transial))

# UDP-Gal or UDP-GlcNAc-dependent glycosyltransferase
add_udpdepglytran <- gene_rough_annots[
  grepl("Galactosyltransferase", gene_rough_annots$annotation, ignore.case = T), "annotation"] %>% 
  unique

add_ignore_udpdepglytran <- gene_rough_annots[
  grepl("glycosyltransferase|glycosyl transferase", gene_rough_annots$annotation, ignore.case = T), "annotation"] %>% 
  unique
nt_udpdepglytran <- majestimate_50_df(ls_uf_udpdepglytran, c(search_udpdepglytran, 
                                                             add_udpdepglytran), add_ignore_udpdepglytran)

# Examine
ls(pattern="^ls_uf_")
ls(pattern="^search_")
ls(pattern="^nt_") 


# Examine 50/50 splits
nt_udpdepglytran[nt_udpdepglytran$group_ntpct==50 & 
                   nt_udpdepglytran$cat %in% "target", ] %>% nrow
nt_transialgen[nt_transialgen$group_ntpct==50 & 
                 nt_transialgen$cat %in% "target", ] %>% nrow

# Examine categories having groups that will be lost
mget(ls(pattern="^nt_")) %>% 
  lapply(., function(x) x[x$group_ntpct==50 & x$group_total >2, "group"] %>% unique %>% length) %>% 
  unlist %>% .[order(.)] %>% data.frame

# nt_amastin        0
# nt_cruzipain       0
# nt_cruziprecur      0
# nt_syntax        0
# nt_syntaxbind      0
# nt_tcmuc         0
# nt_tcmucI        0
# nt_tcmucIII       0
# nt_tcsmugL        0
# nt_tcsmugS        0
# nt_transialI       0
# nt_transialIV      0
# nt_transialV_VI     0
# nt_tuzin         0
# nt_udpdepglytran     0
# nt_dgf1         1
# nt_masp         1
# nt_tcmucII        1
# nt_tork         1
# nt_transialII      1
# nt_transialIII_VII_VIII 1
# nt_gp63         2
# nt_rhs          3
# nt_transialgen     10
# nt_mucingen       13

rm(list = (ls()[!ls() %in% ls(pattern="nt_")]))
save.image("Rdata/non_target.RData")
load("Rdata/non_target.RData")


### Get rm lists
rmgp_amastin	 <- nt_amastin$group %>% unique
rmgp_cruzipain	 <- nt_cruzipain$group %>% unique
rmgp_dgf1	<- nt_dgf1$group %>% unique
rmgp_gp63	<- nt_gp63$group %>% unique
rmgp_masp	 <- nt_masp$group %>% unique
rmgp_mucingen	 <- nt_mucingen$group %>% unique
rmgp_rhs	 <- nt_rhs$group %>% unique
rmgp_syntax	 <- nt_syntax$group %>% unique
rmgp_syntaxbind	 <- nt_syntaxbind$group %>% unique
rmgp_tcmuc	 <- nt_tcmuc$group %>% unique
rmgp_tcmucI	 <- nt_tcmucI$group %>% unique
rmgp_tcmucII	 <- nt_tcmucII$group %>% unique
rmgp_tcmucIII	 <- nt_tcmucIII$group %>% unique
rmgp_tcsmugL	 <- nt_tcsmugL$group %>% unique
rmgp_tcsmugS	 <- nt_tcsmugS$group %>% unique
rmgp_tork	 <- nt_tork$group %>% unique
rmgp_transialgen	 <- nt_transialgen$group %>% unique
rmgp_transialI	 <- nt_transialI$group %>% unique
rmgp_transialII	 <- nt_transialII$group %>% unique
rmgp_transialIII_VII_VIII	 <- nt_transialIII_VII_VIII$group %>% unique
rmgp_transialIV	 <- nt_transialIV$group %>% unique
rmgp_transialV_VI	 <- nt_transialV_VI$group %>% unique
rmgp_tuzin	 <- nt_tuzin$group %>% unique
rmgp_udpdepglytran	 <- nt_udpdepglytran$group %>% unique

# Examine 
ls(pattern="^rmgp_")
mget(ls(pattern="^rmgp_")) %>% lapply(length)

rm(list = (ls()[!ls() %in% ls(pattern="rmgp_")]))
save.image("Rdata/rmgp_lists.RData")


