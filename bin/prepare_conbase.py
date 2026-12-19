"""Configure the pinned Conbase image for a samplesheet or saved statistics."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess


def configure(cells):
    if not isinstance(cells, list) or not all(isinstance(c, str) and c for c in cells):
        raise ValueError("Expected a list of cell IDs")
    if len(cells) < 2 or len(set(cells)) != len(cells) or "BULK" in cells:
        raise ValueError("Provide at least two distinct single-cell IDs excluding BULK")

    assets = Path("assets")
    work = Path("conbase")
    for name in ("bin", "data"):
        shutil.copytree(Path("/conbase") / name, work / name,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    # Apply only to the task copy, even if work/ is inside a Git checkout.
    subprocess.run(["git", "apply", "--unidiff-zero", str(assets.absolute() / "washu.patch")],
                   cwd=work, check=True, env=dict(os.environ, GIT_CEILING_DIRECTORIES=str(Path.cwd())))

    n = len(cells)
    limits = {"MIN_HET": 2, "MIN_HOM": 0, "MAX_HET": n, "MAX_HOM": n - 2}
    trees = {name: {"samples": cells, "params": limits} for name in ("tree1", "all")}
    params = work / "bin" / "Params.py"
    params.write_text((assets / "Params.py").read_text() + "\ntrees = " + repr(trees) + "\n")
    shutil.copyfile(params, "Params.py")


def write_manifest(cells):
    rows = [("BULK", "bams/normal.bam")]
    rows.extend((cell, f"bams/cell{i:04d}.bam") for i, cell in enumerate(cells, 1))
    with open("bam_path_file.run.tsv", "w") as manifest:
        manifest.write("NAME\tPATH\n")
        for name, bam in rows:
            for path in (bam, bam + ".bai"):
                if not Path(path).is_file():
                    raise FileNotFoundError(path)
            manifest.write(f"{name}\t{bam}\n")
    Path("cell_names.txt").write_text("".join(c + "\n" for c in cells))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--stats", type=Path)
    parser.add_argument("cells", nargs="*")
    args = parser.parse_args()
    if args.stats:
        with args.stats.open() as stream:
            configure(json.loads(stream.readline())["samples"])
    else:
        configure(args.cells)
        write_manifest(args.cells)
