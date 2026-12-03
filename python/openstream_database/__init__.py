"""OpenSTREAM database (Python port).

Validation datasets for OpenSTREAM and the tools that run OpenSTREAM over a
dataset (Dataset, dataset packages, closure search).  Requires the Python
port of OpenSTREAM (``openstream`` package); if it is not installed, the
sibling checkout ``../openstream/python`` is added to ``sys.path``.
"""

from .dataset import DB_ROOT, Dataset, Entry, readstruct, run_parallel, struct2table
from .datasets import ALL, Adamsson2006, Farrell2024, Groeneveld2019, Obstruction, Sawai1989, Wurtz1978

__all__ = ["DB_ROOT", "Dataset", "Entry", "readstruct", "struct2table", "run_parallel", "ALL",
           "Adamsson2006", "Farrell2024", "Groeneveld2019", "Obstruction", "Sawai1989", "Wurtz1978"]
