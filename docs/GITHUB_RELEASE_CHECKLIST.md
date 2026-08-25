# GitHub release checklist

Git commands are currently blocked until the Apple Xcode license is accepted. This repository cleanup does not stage, commit, or push changes.

## Preflight

```bash
conda run -n cpa python -m madrix.scripts.maintenance.check_public_release
conda run -n cpa python -m madrix.scripts.maintenance.validate_figures_madrix_results
python -m build
python -m pip check
```

## Prepare and publish

```bash
sudo xcodebuild -license
git status
git add -A
git diff --cached --name-status
git diff --cached --stat
git diff --cached --numstat
conda run -n cpa python -m madrix.scripts.maintenance.check_public_release
git commit -m "Streamline MADRIX model and figure reproduction"
git push origin main
```

Before committing, confirm that no dataset, checkpoint, model weight, archive, log, or file larger than 10 MiB appears in the staged diff. The cleanup intentionally preserves existing Git history and does not use Git LFS.
