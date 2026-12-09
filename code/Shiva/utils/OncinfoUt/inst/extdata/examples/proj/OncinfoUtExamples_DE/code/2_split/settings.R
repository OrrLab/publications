## Load the "merged" experiment config.
config <- loadExperimentConfig(experiment=experiment)

## Enrich config. These are the parts that requires R code
## and cannot be embedded in the yaml files, at least easily.
