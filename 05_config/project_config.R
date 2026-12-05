# Project configuration for GitHub users.
# Run R scripts from the repository root, or set PROJECT_ROOT before starting R.
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = getwd())
DATA_DIR <- file.path(PROJECT_ROOT, "data")
PROCESSED_DIR <- file.path(DATA_DIR, "processed")
RESULTS_DIR <- file.path(PROJECT_ROOT, "results")
FIGURE_DIR <- file.path(PROJECT_ROOT, "figures")
