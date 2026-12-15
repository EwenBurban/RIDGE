# Publishing a release (maintainers)

Example for version 1.1.0.

## Before the first release

- On [zenodo.org](https://zenodo.org), sign in with GitHub and switch on the repository `RIDGE` (Settings → GitHub). Zenodo then archives every published GitHub release and gives it a DOI. The metadata come from `.zenodo.json`.

## Release

1. Set the version, which must be the same everywhere (`tests/test_workflow.py` checks it): `src/ridge/__init__.py`, `RIDGE_VERSION` in `src/ridge/workflow/Snakefile`, `VERSION` in `install.sh`, the label in `containers/*.def`, `CITATION.cff`, and the addresses in `README.md` and `docs/manual.md`.
2. Update the pinned Python packages, and the same versions in `environment.yml`:
   ```bash
   uv pip compile --universal --python-version 3.11 --upgrade pyproject.toml -o requirements.lock
   ```
3. Write the date of the release in `CHANGELOG.md` and `CITATION.cff`. Check that the tests pass on GitHub.
4. Push the tag:
   ```bash
   git tag -a v1.1.0 -m "RIDGE 1.1.0" && git push origin v1.1.0
   ```
   GitHub Actions builds the two images, pushes them to ghcr.io and creates a *draft* release with the `.sif` files and their checksums.
5. First release only: make the packages `ridge-python` and `ridge-r` public (GitHub profile → Packages → Package settings → Change visibility). Otherwise `ridge install` fails for the users.
6. On a machine where you are not signed in to ghcr.io, run the installation command of the README, then `ridge doctor`.
7. Publish the draft release. Zenodo archives it.

## Trial version

To try the real installation before a release, do steps 1 and 4 to 6 with a version such as `1.1.0rc1` (tag `v1.1.0rc1`), from the development branch. Do not publish its draft release: Zenodo would archive it.

## Images on Zenodo

Zenodo only archives the source code of the release, not the images attached to it. To keep the images with a DOI, upload `ridge-python.sif`, `ridge-r.sif` and their `.sha256` by hand in a new Zenodo record (type *Software*), and link it to the record of the source code (*is supplement to*). For the next versions, use *New version* on this record.
