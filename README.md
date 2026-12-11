# T. cruzi comparative genomics
The R scripts here describe unification of annotations for T. cruzi genomes.

These analyses are described in our paper:
_Comparative functional genomics and metabolic network reconstruction of Trypanosoma cruzi strains suggests differences in infectivity among discrete typing units based on multicopy gene families._

__Overview__
1. Import and concatenate annotations from multiple sources
2. Build search lists from terms found in these annotations
3. Associate of orthologous clusters with MGF annotations (at least 1 target annotation)
4. Identify orthologous groups with a majority non-target annotations
5. Final selection of orthologous groups per mgf category, refined to majority annotation (>50% target annotation)

__Required inputs:__
- Genomes metadata
- Original genome functional annotations
- EggNOG mapper results
- Pfam results
- MASP algorithm results
- Target gene family categories
- Orthologous clusters from OrthoFinder - both gene counts and gene names

__Exported outputs:__
- Study-specific search terms
- Tallies of each family per genome
