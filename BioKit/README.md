# BioKit

```
python -m unittest discover -s tests -v      # no install needed
pip install -e .                             # needs hatchling (download once, before the demo)
biotoolkit                                   # REPL
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --motif-len 4 --window 20
PYTHONPATH=src python3 -m biotoolkit
# or
PYTHONPATH=src python3 -m biotoolkit.repl
CLI (subcommands like fasta/translate/digest/pipeline/bench/gui...):
PYTHONPATH=src python3 -m biotoolkit.cli --help
PYTHONPATH=src python3 -m biotoolkit.cli pipeline --fasta data/example.fasta --enzyme GAATTC --out report.txt
GUI (needs tkinter):
PYTHONPATH=src python3 -m biotoolkit.gui
# or
PYTHONPATH=src python3 -m biotoolkit.cli gui

```

`python -m biotoolkit` must be run from this folder. See `contract.md` for behavior and limits.

If the demo laptop is offline and has no hatchling but has setuptools, replace the
`[build-system]` table in `pyproject.toml` with `requires = ["setuptools"]` and
`build-backend = "setuptools.build_meta"`, then run
`pip install --no-build-isolation -e .` and test it before the demo.
