# Corrected computational digital-twin workflow for *Salmonella Infantis* NCP/ACV

This repository contains a computational analysis of the matched *Salmonella enterica* serovar Infantis PA-19/26029 NCP/ACV pair. It separates sequence-defined identity from phenotype-associated expression state and evaluates theoretical mass-spectrometric feature behaviour.

## Study system

- NCP: normal H2S-positive colony phenotype
- ACV: atypical H2S-negative colony variant
- Genomes: CP167167/CP167168 (NCP); CP167169/CP167170 (ACV)
- BioProjects: PRJNA1149069 and PRJNA1149073

## Important evidence limitation

No matched NCP/ACV MALDI-TOF spectra are available. Intact-protein and peptide features in this repository are sequence-derived theoretical predictions. The Module 5 observation-update example uses simulated Bernoulli observations and analyst-specified scenario probabilities; it is not experimental validation.

## Corrected workflow

Run commands from the repository root with the `salmonella_twin` conda environment activated. The corrected scripts derive the repository root from their own file location; they do not write to the older `/mnt/data/salmonella_twin` directory.

```bash
# 1. Recalculate Module 2 if the Module 1 state table is unchanged or has been updated.
python scripts/02_module2_disentangle/module2_disentangle.py

# 2. Recompute intact masses and complete NCP/ACV tryptic digests from Prodigal proteins.
python scripts/03a_maldi/module3a_complete_digest.py

# 3. Recalculate detector coverage and modality-specific scores over all 11 genes.
python scripts/04_vulnerability/module4_recompute_corrected.py

# 4. Recalculate pre-emptive panel rankings from Module 4 scores.
python scripts/05_preemption/module5_preemption.py

# 5. Run the explicitly simulated Bayesian update illustration.
python scripts/05_preemption/observation_output_demo_v2.py

# 6. Regenerate publication figures 1-5.
python scripts/07_figures/generate_figures.py

# 7. Validate key output invariants and figure files.
python scripts/validate_corrected_outputs.py
```

## Corrected mass-feature rules

- Actual NCP and ACV Prodigal-predicted proteins are compared; LT2 proteins are not substituted for the study pair.
- Tryptic digestion uses K/R cleavage except before P, with zero to two missed cleavages.
- Peptide masses are monoisotopic [M+H]+ values. I/L substitutions are isobaric.
- Duplicate peptide forms with the same mass are collapsed for feature eligibility.
- PMF eligibility requires at least one differential peptide mass in 700-4,000 Da.
- The expected complete-digest eligible set is dcm, menD, yfeA, ygbD, cysG, STM4440, rimI, sthE, and ccmF (9/11).
- oadB is retained in the 11-gene denominator but flagged as source-reported and not independently recovered at the predicted protein-sequence level. ompF is outside the PMF window.
- Cleavage-pattern changes, truncation-pattern changes, simple peak shifts, and absent/unresolved features are kept distinct.

For further detail, see `docs/corrected_methodology_notes.md`.

## Figure outputs

Figures are saved in `results/figures/corrected/` as PNG, PDF, and TIFF files, together with a generation manifest.

## Software

Python 3.11 with pandas, numpy, scipy, and matplotlib; the Prodigal protein FASTA outputs must already be present under `results/tables/`.

## License

MIT
