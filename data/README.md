# Data directory

Participant-level data are not stored in this Git repository.

The analysis code expects the following project-relative layout:

```text
data/
├── raw/        # Original recordings; never committed to Git
├── interim/    # Intermediate preprocessing products; never committed
├── external/   # Downloaded or unpacked external data products
└── processed/  # Analysis-ready inputs
```

To use local data, place them in the appropriate directory or copy
`config/paths.example.yml` to `config/paths.local.yml` and provide local
path overrides.

A separate data repository and formal data dictionary will be linked here
when the manuscript-associated data release is available.
