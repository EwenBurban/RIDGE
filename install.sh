#!/usr/bin/env bash
# Install RIDGE (the `ridge` command and its software images), without root access.
#
#   curl -LsSf https://raw.githubusercontent.com/EwenBurban/RIDGE/v1.1.0rc2/install.sh | bash
# or, from a copy of the repository:
#   bash install.sh [options]
#
# Everything goes in one directory: Python, the Python packages (versions of
# requirements.lock) and the images. Run it again to repair or update the installation.
set -euo pipefail

VERSION=1.1.0rc2
SOURCE_URL="${RIDGE_SOURCE_URL:-https://github.com/EwenBurban/RIDGE/archive/refs/tags/v$VERSION.tar.gz}"
UV_INSTALLER=https://astral.sh/uv/install.sh
DEFAULT_PREFIX="${XDG_DATA_HOME:-$HOME/.local/share}/ridge"

usage() {
    cat <<END
Install RIDGE $VERSION (Linux x86_64). Options:
  --prefix DIR       installation directory (default: $DEFAULT_PREFIX)
                     For a team: a directory that everyone can read
  --images-from DIR  use the .sif files of this directory instead of downloading them
  --no-images        only install the command (then: ridge install)
  -h, --help         show this help
With curl: curl -LsSf <address> | bash -s -- --prefix DIR
END
}

say() { printf '\n==> %s\n' "$*"; }
die() { printf '\nERROR: %s\n' "$*" >&2; exit 1; }

# Everything is in a function, so that nothing runs if the download is cut
main() {
    local prefix="$DEFAULT_PREFIX" images=yes images_from=""
    while [ $# -gt 0 ]; do
        case "$1" in
            --prefix) prefix="${2:?--prefix needs a directory}"; shift 2 ;;
            --images-from) images_from=$(realpath "${2:?--images-from needs a directory}"); shift 2 ;;
            --no-images) images=no; shift ;;
            -h|--help) usage; exit 0 ;;
            *) usage >&2; die "unknown option: $1" ;;
        esac
    done
    prefix=$(realpath -m "$prefix")

    [ "$(uname -s)/$(uname -m)" = Linux/x86_64 ] ||
        die "the images of RIDGE need Linux x86_64 (this machine: $(uname -s) $(uname -m))"
    if [ "$images" = yes ] && ! command -v apptainer > /dev/null && ! command -v singularity > /dev/null; then
        die "Apptainer was not found. On a cluster, load it first (for example: module load apptainer).
  On your own machine: https://apptainer.org/docs/admin/latest/installation.html, or use conda (see README.md)."
    fi

    mkdir -p "$prefix/bin"
    tmp=$(mktemp -d "$prefix/.install.XXXXXX")  # not local: used by the trap
    trap 'rm -rf "$tmp"' EXIT

    # Python modules loaded on the cluster must not mix with those of RIDGE
    unset PYTHONPATH PYTHONHOME
    # Keep Python inside the prefix (the home may be unreadable for others), and no cache in the home
    export UV_PYTHON_INSTALL_DIR="$prefix/python" UV_PYTHON_PREFERENCE=only-managed UV_CACHE_DIR="$tmp/cache"

    local uv source script="${BASH_SOURCE[0]:-}"
    uv=$(command -v uv || true)
    if [ -z "$uv" ]; then
        say "Getting uv, which installs Python packages"
        curl -LsSf "$UV_INSTALLER" | env UV_UNMANAGED_INSTALL="$tmp/uv" sh > /dev/null
        uv="$tmp/uv/uv"
    fi

    if [ -n "$script" ] && [ -f "$(dirname "$script")/src/ridge/workflow/Snakefile" ]; then
        source=$(realpath "$(dirname "$script")")
    else
        say "Downloading RIDGE $VERSION"
        source="$tmp/source"
        mkdir "$source"
        curl -LsSf "$SOURCE_URL" | tar -xz -C "$source" --strip-components=1 ||
            die "cannot download $SOURCE_URL"
    fi

    say "Installing the ridge command in $prefix"
    "$uv" venv --quiet --allow-existing --python 3.12 "$prefix/env"
    "$uv" pip install --quiet --python "$prefix/env/bin/python" --reinstall-package ridge-abc \
        --constraint "$source/requirements.lock" "$source"
    cat > "$prefix/bin/ridge" <<END
#!/bin/sh
# Written by the RIDGE installer. Python modules loaded on a cluster are ignored.
unset PYTHONPATH PYTHONHOME
exec "$prefix/env/bin/ridge" "\$@"
END
    chmod 755 "$prefix/bin/ridge"
    "$prefix/bin/ridge" --version

    if [ "$images" = yes ]; then
        say "Installing the software images (about 650 MB)"
        "$prefix/bin/ridge" install ${images_from:+--from-dir "$images_from"} ||
            die "the ridge command is installed, but not its images. Try again later with: $prefix/bin/ridge install"
    fi

    local bin="$prefix/bin"
    if [ "$prefix" = "$(realpath -m "$DEFAULT_PREFIX")" ]; then
        bin="$HOME/.local/bin"
        mkdir -p "$bin"
        ln -sfn "$prefix/bin/ridge" "$bin/ridge"
    fi
    say "RIDGE $VERSION is installed"
    if [ "$(command -v ridge || true)" != "$bin/ridge" ]; then
        # shellcheck disable=SC2016  # $PATH is for the user's ~/.bashrc
        printf 'Add this line to your ~/.bashrc, then open a new terminal:\n  export PATH="%s:$PATH"\n' "$bin"
    fi
    if command -v sbatch > /dev/null; then
        echo "This machine has SLURM. Next step: ridge cluster-setup"
    else
        echo "Check the installation with: ridge doctor"
    fi
}

main "$@"
