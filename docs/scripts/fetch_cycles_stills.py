"""Stage the pinned Cycles stills for the documentation renderer."""

import json
import re
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen


PIN = Path(__file__).resolve().with_name("cycles-stills.pin")
STILL = re.compile(r"[0-9a-f]{64}\.(?:png|world)")


def fetch_stills(pin):
    dataset, revision, *directory = pin.read_text(encoding="utf-8").split()
    prefix = f"{directory[0]}/" if directory else ""
    hub = "https://huggingface.co"
    with urlopen(
        f"{hub}/api/datasets/{dataset}/revision/{revision}", timeout=60
    ) as reply:
        manifest = json.load(reply)
    if manifest["sha"] != revision:
        raise ValueError(
            f"Still dataset resolved to {manifest['sha']}, expected {revision}"
        )
    names = set()
    for entry in manifest["siblings"]:
        path = entry["rfilename"]
        if path.startswith(prefix) and STILL.fullmatch(path.removeprefix(prefix)):
            names.add(path.removeprefix(prefix))
    images = {name.removesuffix(".png") for name in names if name.endswith(".png")}
    worlds = {name.removesuffix(".world") for name in names if name.endswith(".world")}
    if not images or images != worlds:
        raise ValueError("The still dataset must pair each PNG with a world size")

    dest = pin.with_name("cycles-stills")
    dest.mkdir(exist_ok=True)
    for name in sorted(names):
        url = f"{hub}/datasets/{dataset}/resolve/{revision}/{prefix}{name}"
        with urlopen(url, timeout=60) as reply:
            data = reply.read()
        with NamedTemporaryFile(dir=dest, delete=False) as part:
            part.write(data)
        Path(part.name).replace(dest / name)
    print(f"Staged {len(images)} Cycles stills from {dataset}@{revision}")


if __name__ == "__main__":
    fetch_stills(PIN)
