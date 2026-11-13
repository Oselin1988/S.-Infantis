# Computational digital-twin framework for Salmonella Infantis NCP/ACV diagnostic identity

Reproducible pipeline for disentangling genomic identity from phenotype-associated state in *Salmonella enterica* serovar Infantis strain PA-19/26029 (NCP/ACV matched pair).

## Study system
- NCP: normal H2S-positive colony phenotype
- ACV: atypical H2S-negative colony variant
- Genomes: CP167167, CP167168 (NCP); CP167169, CP167170 (ACV)
- BioProjects: PRJNA1149069, PRJNA1149073

## Principal findings
1. Independent variant verification — all 9 Table 1b SNPs confirmed; cysG missense D303A; ompF D124N determined; ccmF frameshift localised
2. Identity-state disentanglement — 49/51 genes (96%) cleanly separable; 2 coupled genes mechanistically explained
3. Modality-bounded coverage — 9% intact MALDI-TOF vs 82% tryptic PMF for the same 11 mutations
4. Observation-driven twin — Beta-Bernoulli update changes the panel recommendation

## Reproducing
Environment: conda env salmonella_twin with prodigal, minimap2, mummer, fastani, diamond, samtools, bcftools, python 3.11, pandas, numpy, scipy.

Run scripts in numerical order under scripts/. All random operations use seed=42.

## Data
Genomes: ENA CP167167-CP167170
Source mutation table: Drauch et al. 2025, Food Microbiol 129:104744

## License
MIT
