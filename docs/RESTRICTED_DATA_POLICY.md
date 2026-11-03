# Restricted data and reproducibility

The original `Data_all.RData` and `imputed_matrix.csv` cannot be shared. Do not upload these files, derivatives containing individual observations, or fitted objects that may disclose participant information to GitHub, GitHub Issues, Zenodo, or supplementary journal materials.

## Public release
- Release R scripts, the Stan model, software instructions, synthetic format examples, and manuscript-to-code mapping.
- State explicitly that original empirical tables and figures cannot be regenerated from public materials alone.
- Run simulation studies separately where no confidential input is required; verify the simulation scripts locally before claiming reproducibility.
- Do not describe synthetic data as anonymized real data. Synthetic examples do not reproduce reported empirical estimates.

## Local authorized reproduction
1. Place approved input files in `data/private/` on an authorized computer only.
2. Check all hard-coded paths and file names in the scripts before execution.
3. Run the actual study workflow only within the approved environment.
4. Check tables and figures against the final submitted manuscript; record R/Stan/package versions and random seeds.
5. Export only disclosure-approved aggregate results if permitted.

## Journal-facing statement
The individual-level datasets used for the empirical analysis are not publicly available because of participant confidentiality and applicable data-sharing restrictions. The analysis code and Stan model are available in the accompanying repository. Synthetic example data illustrate input structure and implementation but cannot reproduce the numerical results of the empirical study. [If applicable, add an approved data-access process; do not imply data are available on request without authorization.]

## Release gate
Review scripts, README, original notebook, logs, comments, figures, and Git history for participant information, local credentials, private paths, and restricted content. A `.gitignore` rule does not remove files already committed. If a restricted file was committed, remove it from history before publication, not just the latest revision.
