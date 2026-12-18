# New York's Excelsior Scholarship and Postsecondary Enrollment

**Dennis R. Espejo, Billy Pierce | University of Pennsylvania**

This project examines the effect of New York's Excelsior Scholarship on full-time, first-time (FTFT) undergraduate enrollment at public two-year and four-year institutions from 2010 to 2019. Data were collected from IPEDS and the Bureau of Labor Statistics (BLS).

## Data Cleaning

| Notebook | Description |
| --- | --- |
| `Excelsior_Data_Cleaning_Howard_Sample_v2.ipynb` | Cleans and merges IPEDS and BLS data for the BEA Mideast region, applies institutional exclusions, harmonizes Penn State and Delaware Tech reporting, and constructs regional institutional and state-level panels. |
| `Excelsior_Data_Cleaning_National.ipynb` | Extends the cleaning process to all 50 states, constructs national panels, and normalizes FTFT enrollment outcomes. |
| `Excelsior_National_Panel_Refinement.ipynb` | Refines the national state-level panels, addresses near-complete tuition coverage, audits reporting changes, and screens potential donor states. |

The regional notebook can be run independently. Run the national cleaning notebook before the national panel refinement notebook.

## Files for Analysis

| File | Purpose |
| --- | --- |
| `Cleaned Data - Howard Sample/Analysis/state_panel_with_psu.csv` | Regional state-level analysis |
| `Cleaned Data - Howard Sample/Analysis/state_panel_without_psu.csv` | Regional sensitivity analysis excluding Penn State |
| `Cleaned Data - National Sample - Refined/Analysis/national_state_panel.csv` | Refined national state-level analysis |
| `Cleaned Data - National Sample - Refined/Analysis/national_state_panel_without_psu.csv` | National sensitivity analysis excluding Penn State |

The original national panels and institutional-level data are retained in `Cleaned Data - National Sample/Analysis/`. Supplementary datasets and data quality checks are available in the corresponding `Supplementary/` and `Diagnostics/` directories. Final donor selection requires policy and reporting review.

To reproduce the synthetic control modeling and figures from the paper, run `synthetic_control.R`. The resulting figures are available in the `figures/` directory.

## Data Sources

- [IPEDS](https://nces.ed.gov/ipeds/use-the-data): Institutional characteristics, fall enrollment, financial aid, tuition, and admissions.
- [BLS](https://www.bls.gov/lau/): Annual state-level labor market data.
