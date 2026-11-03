# Journal / GitHub / archival submission checklist

- [ ] Obtain PI/coauthor approval for source-code and data release.
- [ ] Confirm journal policy for code and research data availability.
- [ ] Add the exact Stan source and verify the analysis scripts.
- [ ] Resolve manuscript-vs-code differences in AU definitions and model selection.
- [ ] Check no PHI, child identifiers, or private paths remain in tracked files.
- [ ] Document preprocessing, imputation, scaling, and raw-to-analysis data derivation.
- [ ] Include `renv.lock` and `sessionInfo()` from a clean successful run.
- [ ] Include reproduction commands for every main and supplementary table/figure.
- [ ] Include a small non-identifying test dataset or a synthetic example.
- [ ] Add author-approved license and citation metadata.
- [ ] Commit to GitHub, tag a release (e.g. v1.0.0).
- [ ] Archive release with Zenodo if an immutable DOI is desired.
- [ ] Insert permanent repository URL / DOI into manuscript code statement.

## Restricted-data release checklist
- [ ] Do not include `Data_all.RData` or `imputed_matrix.csv`.
- [ ] Audit scripts, comments, Git history and generated files for sensitive content.
- [ ] Remove the original unreviewed notebook from the public archive.
- [ ] Clearly distinguish runnable synthetic examples from restricted-data empirical analyses.
- [ ] Validate the Stan compilation and simulation workflow before claiming it runs.
- [ ] Obtain PI/coauthor/institutional approval for public code release.
