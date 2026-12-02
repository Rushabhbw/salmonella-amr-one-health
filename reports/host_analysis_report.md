# Host contrast report: clinical versus non-clinical isolates

Generated: 2026-12-02 10:55  
Script: `workflow/scripts/09_host_contrasts.py`  
Primary dataset; 1000 cluster-bootstrap resamples (whole SNP-cluster groups), seed 42.

## 1. What the data can and cannot separate

- Isolates: 9242 (270 clinical).
- Studies (BioProjects): 27; only 2 contain both clinical and non-clinical isolates, and only 19 of the 270 clinical isolates are in them. 222 clinical isolates come from PRJNA287785, which has no non-clinical isolates. **Host cannot be separated from study.**
- Serotypes: 131; 36 occur in both groups and cover 241 of the 270 clinical isolates, so serotype adjustment is possible.
- Time: most clinical isolates were collected in 2013-2015; the 'serotype+era' analysis compares only isolates from those years.

## 2. Antibiotic resistance

| Antibiotic | Clinical resistant (n) | Non-clinical resistant (n) | Crude OR (95% CI) | Serotype-adjusted OR (95% CI) | Non-clinical share with the clinical serotype mix; difference | Serotype + era OR (95% CI) | Clinical isolates in common support (serotype / +era) |
|---|---|---|---|---|---|---|---|
| tetracycline | 56.2% (258) | 51.2% (8936) | 1.22 (0.67-2.29) | 1.58 (0.89-2.74) | 47.8%; difference 10.0% (-1.4% to 19.4%) | 0.92 (0.51-1.57) | 235 / 173 |
| ampicillin | 47.8% (270) | 24.9% (8972) | 2.76 (1.58-4.73) | 2.56 (1.49-3.92) | 27.7%; difference 20.4% (8.8% to 28.4%) | 1.80 (0.84-3.11) | 241 / 174 |
| ceftriaxone | 16.7% (269) | 12.7% (8882) | 1.38 (0.79-2.67) | 1.05 (0.51-1.88) | 15.4%; difference 1.3% (-6.3% to 7.4%) | 0.61 (0.24-1.32) | 240 / 174 |

OR above 1 means the odds of resistance are higher in clinical isolates. 'Common support' counts clinical isolates that have non-clinical isolates of the same serotype to be compared with.

## 3. Resistance elements

- Elements present in at least 30 primary isolates: 40. Analysed only if at least 10 clinical and 10 non-clinical isolates carry them within the compared isolates: 16 (crude), 15 (serotype), 13 (serotype + era).
- Crude difference (Fisher exact, BH-FDR < 0.05): 11 of 16 elements. These p-values ignore clonality and are optimistic.
- Serotype-adjusted 95% cluster-bootstrap interval excludes OR = 1: 8 of 15 elements (about 1 expected by chance alone; intervals are not corrected for multiple testing).
- Serotype + era interval excludes 1: 7 of 13 elements.
- Among the 11 crude-significant elements, the median |log OR| after serotype adjustment is 1.01 of the crude value (1 = no change; above 1 = larger after adjustment); 0 changed direction.

Largest crude differences:

| Element | Clinical / non-clinical carrying | Crude OR (95% CI) | Serotype-adjusted OR (95% CI) | Serotype + era OR (95% CI) | Crude FDR |
|---|---|---|---|---|---|
| tet(G) | 4.8% / 0.4% | 12.22 (5.35-40.07) | 10.30 (2.82-42.53) | 4.80 (1.41-22.43) | 0.00 |
| blaCARB-2 | 5.6% / 0.5% | 11.94 (5.85-29.83) | 10.11 (2.83-34.92) | 5.13 (1.50-19.74) | 0.00 |
| qnrB19 | 3.7% / 0.5% | 8.38 (2.73-19.22) | NA (NA-NA) | NA (NA-NA) | 0.00 |
| aadA2 | 11.9% / 2.3% | 5.64 (2.45-12.39) | 6.66 (2.30-14.78) | 3.87 (1.44-11.56) | 0.00 |
| floR | 17.8% / 5.6% | 3.66 (1.40-15.01) | 6.71 (3.26-18.47) | 4.93 (2.20-12.11) | 0.00 |
| blaTEM-1 | 27.8% / 11.8% | 2.88 (1.10-6.37) | 2.53 (1.19-4.22) | 1.35 (0.49-2.36) | 0.00 |
| sul2 | 31.9% / 15.4% | 2.56 (0.94-6.27) | 1.29 (0.46-2.51) | 0.70 (0.29-1.29) | 0.00 |
| aadA1 | 8.9% / 13.7% | 0.62 (0.34-1.42) | 0.78 (0.43-1.70) | NA (NA-NA) | 0.03 |
| sul1 | 20.4% / 14.6% | 1.50 (0.70-3.90) | 2.02 (1.02-4.48) | 2.93 (1.30-6.70) | 0.02 |
| aph(6)-Id | 33.7% / 26.4% | 1.41 (0.67-2.97) | 3.57 (1.89-5.75) | 2.12 (1.16-3.61) | 0.02 |
| aph(3'')-Ib | 34.1% / 27.3% | 1.38 (0.64-2.87) | 3.31 (1.84-5.14) | 1.94 (1.03-3.33) | 0.02 |

Not analysed (fewer than 10 clinical or non-clinical carriers): aph(3')-Ia, aph(4)-Ia, aac(3)-IVa, aac(3)-VIa, blaCTX-M-65, dfrA14, tet(C), fosA7.2, aph(3')-IIa, ble, aph(6)-Ic, fosA3, fosA7.3, aac(3)-IId, ant(2'')-Ia, blaHER-3, blaTEM, grdA, dfrA51, aac(6')-Ib4, fosA7.8, aadA7, blaCMY, dfrA12

## 4. Yardstick: how different are ordinary non-clinical studies?

Each non-clinical BioProject with at least 200 isolates is compared with all other non-clinical isolates, stratified by serotype, exactly like the clinical comparison. If studies that are all 'non-clinical' differ from one another as much as clinical differs from non-clinical, a clinical difference cannot be attributed to host.

| Antibiotic | Clinical vs non-clinical, serotype-adjusted OR | Study vs other non-clinical (6 studies): OR range | Studies with an effect at least as large as the clinical one |
|---|---|---|---|
| tetracycline | 1.58 (0.89-2.74) | 0.79 to 1.75 (median 0.90) | 1 of 6 |
| ampicillin | 2.56 (1.49-3.92) | 0.56 to 1.49 (median 1.18) | 0 of 6 |
| ceftriaxone | 1.05 (0.51-1.88) | 0.53 to 1.57 (median 1.42) | 6 of 6 |

Typical size of the difference across all tested elements (|log OR|, serotype-adjusted; larger = more different):

| Comparison | Isolates in the study | Median |log OR| | 90th percentile |
|---|---|---|---|
| clinical vs non-clinical | - | 0.93 | 2.15 |
| PRJNA183847 vs other non-clinical | 395 | 0.26 | 0.87 |
| PRJNA183848 vs other non-clinical | 436 | 0.18 | 0.60 |
| PRJNA183850 vs other non-clinical | 582 | 0.30 | 0.90 |
| PRJNA183851 vs other non-clinical | 780 | 0.36 | 0.58 |
| PRJNA292661 vs other non-clinical | 4982 | 0.31 | 1.68 |
| PRJNA292666 vs other non-clinical | 837 | 0.72 | 1.72 |

## 5. How to read this

- Because clinical isolates come almost entirely from studies without non-clinical isolates, any clinical-versus-non-clinical difference is confounded with study, collection and sampling method. The serotype and era adjustments remove only part of that.
- Isolates in one SNP-cluster group are near-identical. The bootstrap resamples whole groups, but the crude Fisher p-values do not, so they overstate the evidence.
- Intervals are 95% and not corrected for multiple testing across elements.
- Resistance labels are submitter-supplied; element calls come from NCBI's stored results.
