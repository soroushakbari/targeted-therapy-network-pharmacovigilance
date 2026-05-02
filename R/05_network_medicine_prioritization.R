## 05_network_medicine_prioritization.R
## Network-medicine prioritization workflow for the targeted anticancer therapy
## pharmacovigilance study.
##
## The network branch maps target-class and toxicity-axis seed sets, prepares
## external STRING physical PPI edges, evaluates PPI proximity, and finalizes
## network-supported bridge hypotheses for manuscript interpretation.

message('Network-medicine prioritization workflow')
message('Run the following scripts in order:')
message('  05a_network_seed_mapping.R')
message('  05b_prepare_string_physical_ppi_edges.R')
message('  05c_external_ppi_network_proximity.R')
message('  05d_finalize_network_outputs.R')

## Uncomment to run from a configured local project environment:
## source('R/05a_network_seed_mapping.R')
## source('R/05b_prepare_string_physical_ppi_edges.R')
## source('R/05c_external_ppi_network_proximity.R')
## source('R/05d_finalize_network_outputs.R')
