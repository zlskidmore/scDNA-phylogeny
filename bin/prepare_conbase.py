"""Prepare a private Conbase copy using the BAM layout staged by Nextflow."""
import ast
import json
from pathlib import Path
import re
import shutil
import sys


def configure(cells):
    for name in ("bin", "data"):
        shutil.copytree(Path("source") / name, Path("conbase") / name)
    for name in ("README.md", "LICENSE.md"):
        shutil.copyfile(Path("source") / name, Path("conbase") / name)

    params = Path("conbase/bin/Params.py")
    shutil.copyfile(params, params.with_name("Params.py.orig"))
    text = params.read_text()
    n = len(cells)
    limits = {"MIN_HET": 2, "MIN_HOM": 0, "MAX_HET": n, "MAX_HOM": n - 2}
    values = {"samples": json.dumps(cells, separators=(",", ":")), **limits}
    for key, value in values.items():
        pattern = r"\[[^\]]*\]" if key == "samples" else r"\d+"
        text, count = re.subn(rf"('{key}'\s*:\s*){pattern}", rf"\g<1>{value}", text)
        if count != 2:
            raise ValueError(f"Expected two Conbase groups defining {key}")

    # Verify the edited data without executing the supplied Python source.
    trees = next(ast.literal_eval(node.value) for node in ast.parse(text).body
                 if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                 and node.targets[0].id == "trees")
    for name in ("tree1", "all"):
        group = trees[name]
        if group["samples"] != cells or any(group["params"][k] != v for k, v in limits.items()):
            raise ValueError(f"Unexpected Conbase settings in {name}")
    params.write_text(text)
    shutil.copyfile(params, "Params.py")


def main(cells):
    if len(cells) < 2 or len(set(cells)) != len(cells) or "BULK" in cells:
        raise ValueError("Provide at least two distinct single-cell IDs excluding BULK")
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
    configure(cells)


if __name__ == "__main__":
    main(sys.argv[1:])
