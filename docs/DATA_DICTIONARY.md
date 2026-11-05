# Dataset description 


## Main model inputs

- `data/private/Data_all.RData`: expected to define `Y_tr_ASD0` (NT group)
  and `Y_tr_ASD` (ASD group). Each object is a numeric matrix, with time
  points as rows and subject–emotion–AU curves as columns.
- Column naming: `AU01_Angry S1`. The code extracts AU, emotion and subject identifier.
- Four emotions: Angry, Happy, Sad, Surprised.
- Model uses 17 AU indices.
- Group labels: 0 = neurotypical (NT), 1 = autism spectrum disorder (ASD).
- There are 34 NT and 21 ASD participants.
- Curves: OpenFace AU intensity time series, with transformed intensities for computational stability. 
- `data/private/imputed_matrix.csv`: FPCA comparator input. Column names and feature definitions, imputation procedure and missingness need to be
  documented by the data owner.

## Stan data objects

`I`: participants; `N`: curves; `K`: AU categories; `J`: emotions;
`Time`: time-grid length; `D`: latent dimensions; `AU[N]`: AU index;
`E[N]`: emotion index; `ID[N]`: participant index;
`Y_Curves[Time,N]`: trajectories; `ASD[I]`: diagnostic labels.




