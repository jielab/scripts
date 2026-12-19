import os
from pathlib import Path

GENERAL = {"batch_windows.tsv.gz", "male_tiles.tsv", "burden.tsv", "x_ratio.tsv", "size_matched.tsv", "spatial.tsv", "audit.tsv", "concordance.tsv", "control.tsv", "benchmark.tsv", "windows.tsv.gz"}


def organize(stage):
    stage = Path(stage)
    main = stage / "main"
    asv = stage / "asv"
    main.mkdir()
    asv.mkdir()
    for p in list(stage.iterdir()):
        if p.name in {"main", "asv"}:
            continue
        if p.name == "genotypes":
            p.rename(stage / "npz")
        elif p.name == "npz":
            continue
        elif p.name == "figures":
            raise ValueError("Unexpected legacy figures directory")
        elif p.name == "asv.html":
            p.rename(main / "ibdmix.html")
        else:
            target = main if p.name in GENERAL or p.name.startswith(("Fig1.", "Fig2.", "Fig3.")) else asv
            p.rename(target / p.name)


def publish(stage, root):
    from shutil import rmtree
    names = ("asv", "main", "npz")
    previous = root / ".paper.previous"
    if previous.exists():
        raise ValueError(f"Unresolved publication backup: {previous}")
    if any((root / name).is_symlink() for name in names):
        raise ValueError("Publication destinations must be real directories")
    previous.mkdir()
    saved, installed = [], []
    try:
        for name in names:
            if (root / name).exists():
                os.replace(root / name, previous / name)
                saved.append(name)
            os.replace(stage / name, root / name)
            installed.append(name)
    except BaseException:
        for name in reversed(installed):
            os.replace(root / name, stage / name)
        for name in reversed(saved):
            os.replace(previous / name, root / name)
        previous.rmdir()
        raise
    rmtree(previous)
    stage.rmdir()
