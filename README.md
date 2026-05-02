# Phenotype-governed network pharmacovigilance of targeted anticancer therapy reporting signatures

This repository contains the analysis code and final manuscript-facing outputs for a computational pharmacovigilance study of targeted anticancer therapy reporting signatures using FAERS data from 2014Q1 to 2025Q4.

The study integrates three evidence layers:

1. phenotype-governed FAERS signal mining at preferred-term, phenotype-family, and organ-system levels;
2. target-class reporting enrichment and network-medicine prioritization using external STRING physical protein-protein interaction context;
3. leakage-controlled machine-learning separability analysis of organ-axis reporting endpoints.

The outputs are intended for pharmacovigilance prioritization and hypothesis generation. They should not be interpreted as adverse-event incidence estimates, patient-level risk predictions, causal mechanism validation, or comparative safety rankings.

## Repository structure


Network-medicine scripts are provided as a small ordered module:
`05a_network_seed_mapping.R`, `05b_prepare_string_physical_ppi_edges.R`,
`05c_external_ppi_network_proximity.R`, and `05d_finalize_network_outputs.R`.
The wrapper `05_network_medicine_prioritization.R` documents the execution order.
```text
R/                         Core analysis scripts
data_dictionary/           Lightweight parameter and model-description tables
results/figures/main/      Final main manuscript figures
results/figures/supplementary/ Selected supplementary figures
results/tables/            Final main table
results/supplementary/     Supplementary table workbook and legends
docs/                      Additional documentation
```

## Data source

The analysis uses publicly available FDA Adverse Event Reporting System (FAERS) quarterly ASCII files. Raw FAERS files are not included in this repository because of size and because they are publicly downloadable from FDA. The code is structured to process FAERS quarterly files locally.

## Main outputs

- Figure 1: Analytical framework for targeted anticancer therapy toxicity reporting signatures
- Figure 2: Target-class toxicity reporting landscape
- Figure 3: Integrated network bridge prioritization
- Figure 4: Leakage-controlled machine-learning separability of organ-axis reporting endpoints
- Main Table 1: Integrated target-class reporting and prioritization summary

## Interpretation boundary

All analyses are based on spontaneous adverse-event reporting data. Reporting enrichment does not establish event incidence, patient-level clinical risk, causal toxicity mechanism, or comparative drug safety.

## Software

Analyses were implemented in R. Package requirements are documented in the script headers and model/parameter manifests.

## Citation

If using this code or derived outputs, please cite the associated manuscript once available.

## License

Code is released under the MIT License. Data tables and figures are provided for reproducibility of the associated manuscript.
