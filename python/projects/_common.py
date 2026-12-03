"""Shared helpers for the project scripts (path setup, figure handling)."""
import os
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parents[1]
sys.path.insert(0, str(DB / "python"))
_os = DB.parent / "openstream" / "python"
if _os.is_dir():
    sys.path.insert(0, str(_os))

import matplotlib  # noqa: E402

if os.environ.get("OSDB_NOSHOW") == "1":
    matplotlib.use("Agg")


def finish(outdir=None):
    """Save all open figures to ``outdir`` (if given) and show them unless OSDB_NOSHOW=1."""
    import matplotlib.pyplot as plt
    if outdir:
        out = pathlib.Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        used = set()
        for n in plt.get_fignums():
            f = plt.figure(n)
            name = "".join(c if c.isalnum() else "_" for c in (f.get_label() or f"fig{n}"))
            base, k = name, 2
            while name in used:
                name, k = f"{base}_{k}", k + 1
            used.add(name)
            f.savefig(out / f"{name}.png", dpi=120, bbox_inches="tight")
    if os.environ.get("OSDB_NOSHOW") != "1":
        plt.show()
