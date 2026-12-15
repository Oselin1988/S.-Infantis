# Corrected computational workflow: NCP/ACV diagnostic-identity study

## Scope and evidence boundary

This workflow analyses the matched *Salmonella enterica* serovar Infantis PA-19/26029 NCP/ACV pair. It predicts sequence-derived intact-protein and tryptic-peptide mass features. No matched NCP/ACV MALDI-TOF spectra are available, so all outputs are theoretical or explicitly simulated demonstrations; they are not experimental detections or validated diagnostic performance.

## Module 2: identity–state partition

The current 51-gene table is partitioned using mutation status and the sign-sum expression direction rule. The current processed output reports 9 mutation-only, 40 expression-only, 2 coupled, and 0 neither. Because transcript-up/protein-down evidence for cysG cancels under the sign-sum rule, cysG is categorized as mutation-only in the primary partition; its sensitivity reclassification must be described separately.

The state-signal simulation has 42 expression-associated genes. It is exactly 50% after 21 reversions and first falls below 50% after 22/42 reversions (52.4%). The identity signal remains fixed because the mutation features are not reverted.

## Module 3A: actual paired proteins and complete digest

Use the NCP and ACV Prodigal protein FASTA files from the repository's own assemblies, not LT2 proteins, as the sequence inputs. The protein identifiers are checked explicitly before processing.

Tryptic digestion cleaves after K/R except when the following residue is P. The workflow enumerates zero, one, and two missed cleavages for the entire proteins, calculates monoisotopic [M+H]+ masses, and compares the NCP and ACV mass-feature sets. I/L substitutions remain isobaric. Repeated missed-cleavage forms at an identical mass are consolidated as one mass feature and are not counted as independent markers.

A gene is PMF-eligible only when at least one NCP-specific or ACV-specific mass feature falls in the specified 700-4,000 Da acquisition window. The sequence audit supports nine eligible genes: dcm, menD, yfeA, ygbD, cysG, STM4440, rimI, sthE, and ccmF. ompF's differential peptide is above the window. oadB is source-reported as a deletion, but the targeted NCP/ACV predicted protein sequences are identical and no differential protein-level mass feature is recovered.

The dcm G253R substitution creates a new trypsin cleavage site. For STM4440, the earlier reference-protein annotation uses E22K, whereas the paired Prodigal-predicted NCP and ACV proteins used in this analysis differ at residue 19 (NCP E19; ACV K19). The NCP genomic coordinate 3,989,807 maps to CDS nucleotide 55 on the reverse strand, corresponding to codon 19. The sequence-based digestion therefore uses E19K; E22K is retained only when describing the earlier reference-based annotation. This substitution creates a new trypsin cleavage site after Lys19. They must be described as cleavage-pattern changes, not as ordinary one-to-one peptide mass shifts. STM4440 produces one ACV cleavage product below 700 Da and another at approximately 1,298.74 Da within the PMF window. For sthE, the complete digest includes differential masses within the PMF window; the 306.16 and 668.25 Da products alone do not establish ineligibility. menD, sthE, and ccmF are truncation/frameshift-associated digest-pattern changes, not new-trypsin-site cases.

## Module 4: detector scores and denominators

All detector coverage uses 11 identity genes as the denominator. Under the specified intact acquisition window and FWHM rule, intact profiling covers 1/11 at R=1,500 and 1/11 at R=2,000; at sufficiently high resolution, STM4440 becomes resolvable and intact coverage reaches 2/11. The exact transition for STM4440 is near R=12,554.

The PMF coverage result is 9/11 based on the complete-digest 700-4,000 Da eligibility rule. The PMF value of 1.0 used for eligible features is an eligibility-conditioned theoretical upper-bound score, not a calibrated detection probability. It must be labelled separately from Gaussian intact-protein scores. The assumed ppm values are model parameters, not manufacturer specifications or empirically calibrated mass-error estimates.

## Module 5: panel design and simulated update

Panel ranking consumes Module 4 outputs rather than independently hard-coding a second detector model. The PMF upper-bound score is not treated as a measured probability.

The observation-update illustration is a separate scenario demonstration. Its scenario probabilities are analyst-specified values used to demonstrate a Beta-Bernoulli update; they are not estimated from MALDI spectra. oadB is assigned zero in this demonstration because no predicted protein-level difference was independently recovered; ompF is zero because its differential peptide feature lies outside the PMF window. The observations are generated synthetically with a fixed seed. Results must be described as simulated, not as analytical evidence.

## Figure regeneration

`scripts/07_figures/generate_figures.py` regenerates Figures 1-5 directly from the corrected Module 2-5 CSV outputs and writes PNG, PDF, and TIFF versions to `results/figures/corrected/`. Figure captions and manuscript claims must be reconciled against these outputs after regeneration.
