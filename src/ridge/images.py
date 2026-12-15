"""Find, download and test the Apptainer images of RIDGE."""

import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

from ridge import __version__, settings

# Key of the `containers` entry of the config -> name of the image
IMAGES = {"python": "ridge-python", "r": "ridge-r"}
REGISTRY = "oras://ghcr.io/ewenburban"


class ImageError(Exception):
    pass


def runtime() -> str | None:
    """Path of the command that runs the images (same choice as Snakemake)."""
    return shutil.which("apptainer") or shutil.which("singularity")


def address(name: str) -> str:
    return f"{REGISTRY}/{name}:{__version__}"


def file_name(name: str) -> str:
    return f"{name}_{__version__}.sif"


def environment_dir() -> Path:
    """In the Python environment of RIDGE: shared by everyone who uses this environment."""
    return Path(sys.prefix) / "share" / "ridge" / "images"


def user_dir() -> Path:
    data = os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share"
    return Path(data) / "ridge" / "images"


def chosen_dir() -> Path | None:
    """Directory given by $RIDGE_IMAGE_DIR, or by a previous `ridge install --image-dir`."""
    chosen = os.environ.get("RIDGE_IMAGE_DIR") or settings.load().get("image_dir")
    return Path(chosen) if chosen else None


def search_dirs() -> list[Path]:
    chosen = chosen_dir()
    return ([chosen] if chosen else []) + [environment_dir(), user_dir()]


def install_dir() -> Path:
    """Where to put the images: the chosen directory, else the first writable one."""
    chosen = chosen_dir()
    if chosen:
        return chosen
    existing = environment_dir()
    while not existing.exists():
        existing = existing.parent
    return environment_dir() if os.access(existing, os.W_OK) else user_dir()


def find() -> dict[str, Path]:
    """Installed images of this version of RIDGE."""
    found = {}
    for key, name in IMAGES.items():
        for directory in search_dirs():
            if (directory / file_name(name)).is_file():
                found[key] = directory / file_name(name)
                break
    return found


def check_sha256(image: Path):
    """Compare a local image with the .sha256 file published next to it, if there is one."""
    expected_file = image.with_name(image.name + ".sha256")
    if not expected_file.exists():
        return
    with open(image, "rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != expected_file.read_text().split()[0]:
        raise ImageError(f"{image} is damaged: its checksum is not the one of {expected_file.name}")


def install(name: str, directory: Path, source: Path | None = None) -> Path:
    """Download an image, or copy it from a local directory. The image appears under its
    final name only once complete and tested."""
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / file_name(name)
    partial = directory / f".{file_name(name)}.{os.getpid()}.partial"
    try:
        if source is None:
            command = [runtime(), "pull", str(partial), address(name)]
            if subprocess.run(command).returncode != 0:
                raise ImageError(f"Cannot download {address(name)}")
        else:
            candidates = [source / file_name(name), source / f"{name}.sif"]
            image = next((path for path in candidates if path.is_file()), None)
            if image is None:
                raise ImageError(f"No {' or '.join(path.name for path in candidates)} in {source}")
            check_sha256(image)
            shutil.copyfile(image, partial)
        versions(partial)
        partial.chmod(0o755)
        partial.replace(target)
    finally:
        partial.unlink(missing_ok=True)
    return target


def versions(image: Path) -> list[str]:
    """Run an image: list of the software it contains."""
    command = [runtime(), "exec", "--cleanenv", str(image), "cat", "/opt/ridge/versions.txt"]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise ImageError(f"Cannot run the image {image}:\n{result.stderr.strip()}")
    return result.stdout.splitlines()
