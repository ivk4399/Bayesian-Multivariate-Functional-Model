# Dataset description and expected schema

**No original research dataset was supplied with `Code.Rmd`.** The files in
`data/example/` are synthetic format demonstrations only.

## Main model inputs

- `data/private/Data_all.RData`: expected to define `Y_tr_ASD0` (NT group)
  and `Y_tr_ASD` (ASD group). Each object is a numeric matrix, with time
  points as rows and subject–emotion–AU curves as columns.
- Column naming convention shown in source: `AU01_Angry S1`. The code
  extracts AU, emotion and subject identifier from this convention.
- Four emotions: Angry, Happy, Sad, Surprised.
- Model uses 17 AU indices (verify the definitive AU list against the
  manuscript: source script includes `AU45` in one list).
- Group labels: 0 = neurotypical (NT), 1 = autism spectrum disorder (ASD).
- The manuscript analysis code comments indicate 34 NT and 21 ASD
  participants; these are *code comments*, not independently validated data.
- Curves: OpenFace AU intensity time series, with raw intensities generally
  in [0,5]. Some analysis inputs may be transformed. Verify the actual
  scale of `Data_all.RData` before running.
- `data/private/imputed_matrix.csv`: FPCA comparator input. Column names,
  feature definitions, imputation procedure and missingness need to be
  documented by the data owner.

## Stan data objects

`I`: participants; `N`: curves; `K`: AU categories; `J`: emotions;
`Time`: time-grid length; `D`: latent dimensions; `AU[N]`: AU index;
`E[N]`: emotion index; `ID[N]`: participant index;
`Y_Curves[Time,N]`: trajectories; `ASD[I]`: diagnostic labels.

## Sharing decision

Before depositing participant-level data, confirm consent, IRB approval,
HIPAA/de-identification status, and any institutional or data-use restrictions.
If not shareable, provide a controlled-access statement and release only
approved synthetic examples and code.
