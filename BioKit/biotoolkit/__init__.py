"""Source-checkout shim so `python -m biotoolkit` works without installing.

It only points the package at src/biotoolkit; no code lives here.
"""
from pathlib import Path

__path__ = [str(Path(__file__).resolve().parent.parent / "src" / "biotoolkit")]
