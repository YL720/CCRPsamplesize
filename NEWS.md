# CCRPsamplesize (development version)

* Added worked examples with synthetic inputs for development and external
  validation, including stratified sampling and time-to-event outcomes.
* Corrected how simulations handle a single censoring time. A scalar now
  specifies a fixed duration for every participant.
* Stopped the development search when no integer lies between its bounds.
  Validation simulation grids now use distinct, increasing multipliers.
* Reduced the inputs retained by predictor generators and released temporary
  state after single-process simulations.
