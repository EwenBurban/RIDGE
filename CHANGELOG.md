# Changelog

## 1.1.0 (in progress)

### Containers
- Images are built by GitHub Actions and published on ghcr.io: users no longer build them (no sudo, no Sylabs token).
- 4 images merged into 2: `ridge-python` (replaces `python.sif` and `scrm_py.sif`) and `ridge-r` (replaces `R.sif` and `R_visual.sif`).
- Up-to-date software: Python 3.13, numpy 2.5, pandas 3.1, scikit-allel 1.3.13, R 4.6.2, abcrf 2.0, ranger 0.18, ggplot2 4.0. Versions are pinned, and listed in `/opt/ridge/versions.txt` inside each image.
- Fixed: R packages installed in the user's home (`~/R/...`) were loaded instead of those of the image.
- Removed: unused images (bcftools, pcadapt, raisd, shapeit) and the build scripts `configure.sh` and `cluster_configure.sh`.

### Core scripts
- `vcf2abc.py`: `np.in1d` (removed in numpy 2.4) replaced by `np.isin`, which gives the same result.
