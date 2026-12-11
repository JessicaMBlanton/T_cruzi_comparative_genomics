# T_cruzi_comparative_genomics
The R scripts here provide the documentation of annotations unification for T. cruzi genomes.

__Overview__
1. Import and concatenate annotations from multiple sources
2. Build search lists from terms found in these annotations
3. First association of orthologous clusters with MGF annotations
4. Identify orthologous groups with a majority non-target annotations
5. Final selection of orthologous groups per mgf category, refined to majority annotation

__Required inputs:__
- Genomes metadata
- Original genome functional annotations
- EggNOG mapper results
- Pfam results
- MASP algorithm results
- Target gene family categories

__Exported outputs:__
- Study-specific search terms
- Tallies of each family per genome
