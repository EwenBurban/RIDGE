# RIDGE containers

RIDGE runs every step of its pipeline inside one of two Apptainer images. Users do not build them: they are built by GitHub Actions (`.github/workflows/containers.yml`) and downloaded by `ridge install`.

| Image | Used for | Main contents |
|---|---|---|
| `ridge-python` | summary statistics, priors, coalescent simulations | Python 3.13, numpy 2.5.5, pandas 3.1.2, scikit-allel 1.3.13, scrm 1.7.4, GNU parallel |
| `ridge-r` | random forests, goodness of fit, prior suggestion, plots | R 4.6.2, abcrf 2.0, ranger 0.18.0, ggplot2 4.0.5, ggpubr 1.0.0, FactoMineR 2.18, factoextra 2.2.0 |

The complete list of versions is written in each image, in `/opt/ridge/versions.txt`:

```bash
apptainer exec ridge-r.sif cat /opt/ridge/versions.txt
```

The R packages come from a dated snapshot of CRAN (`CRAN_SNAPSHOT` in `ridge-r.def`) and the Python packages are pinned in `ridge-python.def`, so rebuilding an image gives the same versions.

## Isolation from the user's home

Apptainer mounts the user's home directory in the container. The images therefore ignore the R and Python packages installed there (`R_LIBS_USER`, `~/.Renviron`, `~/.Rprofile`, `~/.local`): in V1.0, an `abcrf` installed in `~/R/` on the host was loaded instead of the one of the image, and could make the random forest steps fail.

## Where the images are published

For a release tag `vX.Y.Z`:

- `oras://ghcr.io/ewenburban/ridge-python:X.Y.Z` and `oras://ghcr.io/ewenburban/ridge-r:X.Y.Z`
- the `.sif` files and their `.sha256` checksums, attached to the GitHub release (created as a draft, to review before publishing)

The first time an image is pushed, its package on ghcr.io is private: set it to public once in the package settings on GitHub (Package settings → Change visibility), otherwise users cannot download it.

## Building an image locally (developers)

Without root, with Apptainer (or SingularityCE) and user namespaces enabled:

```bash
apptainer build --fakeroot containers/build/ridge-python.sif containers/ridge-python.def
apptainer build --fakeroot containers/build/ridge-r.sif containers/ridge-r.def
```

`containers/build/` is ignored by git.

## Updating the versions

1. Change the pinned versions in `ridge-python.def`, or `CRAN_SNAPSHOT` (and `From:`) in `ridge-r.def`.
2. Build the images locally and run the mini dataset against the V1.0 reference (`tests/compare_reference.py`).
3. Update the table above.
