# P1 GitHub upload manifest

## Upload

- `README.md`
- `LICENSE`
- `PREREG*.md`
- `DATASETS.md`
- `DECISIONS.md`
- `RUNLOG.md`
- `REPRODUCE.md`
- `requirements.txt`
- `.gitignore`
- `scripts/*.py`
- `results/*.json`
- `results/*.csv`
- `results/*.txt`
- `figures/*.png`
- `manuscript/*.md`
- `reports/*.md`

## Do not upload

- `data/raw/*` large H5AD matrices
- `data/processed/*` derived matrices
- `*.partial` incomplete downloads
- `*.obo` local Cell Ontology cache unless explicitly required
- Any local credential, token, or private contact information

## Notes

The manuscript references `results/*.json`, `results/*.csv`, `figures/*.png`, and `scripts/*.py`. These are sufficient for reproducing figures and validating all numerical claims. Raw data can be recovered from public sources documented in `DATASETS.md` and `REPRODUCE.md`.
