# Jessica Blanton
# 2025

### Import and concatenate annotations from multiple sources
 
library(tidyverse)

analysis_dir <- "~/Dropbox/Tcruzi_Tulane/analysis_mgf_MS/"
setwd(analysis_dir)

# Load genome metadata and exclude select genomes
genome_metadata <- read.table(file = "input/Tcruzi_genomes.txt", header = T, sep = "\t")
genome_metadata$DTU <- factor(
  genome_metadata$DTU, levels= c("TcI", "TcII", "TcIII", "TcIV", "TcV", "TcVI"))

## emapper additions
load(file= "input/emapper_df.RData")

## pfam additions
load(file= "input/pfam_df.RData")

## MASP-algorithm additions
load(file= "input/MA_df.RData")

# Import original annotions
# Merge with eggnog, pfam, and MASP annotations
gene_rough_annots <- read.table(file="input/orig_annot_headers.txt", 
                                sep = "\t", quote = "")%>%
  rename(.,genome=V1, geneID=V2, annotation=V3)%>%
  merge(.,emapper_df[,c("geneID", "EC","PFAMs")], all.x=T, by="geneID")%>%
  merge(.,pfam_df[,c("geneID", "pfam_name")], all.x=T, by="geneID")%>%
  merge(.,MA_df[,c("geneID", "MA_annot")], all.x=T, by="geneID")

# Preserve original annotations
gene_rough_annots$orig_annotation <- gene_rough_annots$annotation

# Create a new annotation with columns collapsed together
gene_rough_annots[complete.cases(gene_rough_annots$EC), "annotation"] <- 
  apply( gene_rough_annots[complete.cases(gene_rough_annots$EC), c("annotation","EC") ] , 1 , paste , collapse = ";EC=" )

gene_rough_annots[complete.cases(gene_rough_annots$pfam_name), "annotation"] <- 
  apply( gene_rough_annots[complete.cases(gene_rough_annots$pfam_name), c("annotation","pfam_name") ] , 1 , paste , collapse = ";pfam=")

gene_rough_annots[complete.cases(gene_rough_annots$MA_annot), "annotation"] <- 
  apply( gene_rough_annots[complete.cases(gene_rough_annots$MA_annot), c("annotation","MA_annot") ] , 1 , paste , collapse = ";MA=")

dim(gene_rough_annots) # 646935      7

save(gene_rough_annots,file = "Rdata/gene_rough_annots.Rdata")
