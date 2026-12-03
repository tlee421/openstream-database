# openstream-database (Python port)

Python port of openstream-database (branch `feature/obs_integration`). It
reads the experimental datasets (`+<Name>/+src/<Name>.xml`), writes
OpenSTREAM input files for each entry, runs the Python OpenSTREAM solvers
(`../openstream/python`), and post-processes and plots the results.

## Install

```
pip install -e ../openstream/python    # the solver package
pip install -e python                  # from the openstream-database root
```

If `openstream` is not installed, the package adds `../openstream/python` to
`sys.path` when that folder exists.

## Layout

| MATLAB | Python |
|---|---|
| `@Dataset` (`Dataset.m`, `makeInputFiles.m`, `runCase.m`, `checkConvergence`) | `openstream_database/dataset.py` (`Dataset`, `Entry`, `readstruct`, `run_parallel`) |
| `+Adamsson2006`, `+Farrell2024`, `+Groeneveld2019`, `+Obstruction`, `+Sawai1989`, `+Wurtz1978` | `openstream_database/datasets.py` |
| dataset and project plotting functions | `openstream_database/plots.py` |
| `projects/closureSearch/cs*.m` | `openstream_database/closure_search.py` (same function names) |
| `projects/Obstruction.m`, `Farrell.m` | `python/projects/obstruction.py`, `farrell.py` |
| `projects/Sawai.m`, `Wurtz.m`, `Groeneveld.m`, `Adamsson.m` | `python/projects/datasets_other.py` |
| `projects/ClosureSearch.m` | `python/projects/closure_search.py` |

`projects/NURETH21.m` has not been ported.

## Usage

```python
from openstream_database import Obstruction, Dataset, run_parallel

alldata = Obstruction()                     # reads the XML into alldata.dataset (pandas)
entry = alldata.row(3)                      # 1-based entry ID, as in MATLAB
opts = Obstruction.inputOptions()
opts["model"].update(NNODES=105, DRYWAKEWIDTH="EMPIRICAL")
d = Obstruction(3, True, entry)             # light-weight dataset object
d.makeInputFiles(opts)                      # writes +Obstruction/+inputs/case-000003/*.inp
d.runCase("Obstruction", inputSetOpts={"LOGMODE": "NONE"}, saveResultsToFile=False)
print(d.results.STATE.name)

# many runs in parallel (ProcessPoolExecutor)
data = run_parallel([(Obstruction, r, alldata.row(r)) for r in (1, 3, 20)],
                    "Obstruction", opts, {"LOGMODE": "NONE"}, False, workers=3)
```

Project scripts (run from `python/projects`; `OSDB_NOSHOW=1` saves figures without opening windows):

```
python obstruction.py --runs 1 3 20 --out figures
python farrell.py
python datasets_other.py sawai --fix
python closure_search.py --stop stage1b
```

## Conventions

- Entry IDs and table rows are 1-based (`alldata.row(i)`, `Dataset(entryID=i)`),
  because they are data identifiers in MATLAB. The DataFrame index is 1-based.
- An entry is an `Entry`: a dict with attribute access (`entry.obsWall`).
- Case input files go to `<cwd>/+<Name>/+inputs/case-NNNNNN/`, as MATLAB uses
  `pwd`. Pass `caseRoot=` to `Dataset` to choose another folder.
- Closure-search configuration keys are the same MD5 strings as MATLAB
  `csConfigKey`, so labels and keys can be compared directly. The result
  cache is pickle files, not `.mat`: MATLAB and Python caches are not
  shared.

## Validation

From the openstream-database root (MATLAB references made by
`python/validation/matlab/make_db_refs.m` and `make_cs_refs.m`):

```
../openstream/.venv-port/Scripts/python python/validation/run_db_validation.py
../openstream/.venv-port/Scripts/python python/validation/run_cs_validation.py
```

- Database: **12/12 cases pass** ([db_summary.txt](validation/db_summary.txt)).
  Generated input files are byte-identical to MATLAB. Farrell results agree
  to 1e-15. Obstruction results agree to 3e-8 or better; the largest
  differences are in wall heat-transfer arrays (sparse solve), as in the
  solver validation.
- Closure search: **pass**. Configuration keys and labels are identical.
  Run records (full and pre modes) agree to 7.5e-14. `csScore` on the
  MATLAB records agrees to 2.3e-16. `csRank` order and beam, and the
  `csScreen` table, are identical.

## MATLAB behaviour reproduced

These fail in MATLAB on the current branches, and the port fails the same way:

- Groeneveld, Adamsson and Wurtz entries have no obstruction fields, so
  `makeInputFiles` fails (MATLAB: "Unrecognized table variable name
  'obsWall'").
- `Sawai.m` and `Wurtz.m` use `VAPORFRIC = 'CONST'`, which is not a valid
  option (`CONSTANT` is).

`datasets_other.py --fix` works around both problems so those datasets can be run.
