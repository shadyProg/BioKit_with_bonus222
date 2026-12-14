"""Interactive REPL (`biotoolkit`). Safe dispatch through an explicit registry.

No call to eval/exec: expressions are parsed with `ast` and only literals,
session variables, + / - and calls to REGISTERED names are evaluated.
"""
import ast
import inspect
import re
import sys
from pathlib import Path

from . import (lab1_dna as L1, lab2_ops as L2, lab3_pdp_brute as L3,
               lab4_pdp_bb as L4, lab5_motif_score as L5,
               lab6_motif_search as L6, lab7_rearrangements as L7)
from . import parallel as PAR
from .pipeline import (run_pipeline, read_text, input_label)

PROMPT = "biotoolkit> "


# ---- thin wrappers (no logic) so REPL commands match the CLI subcommands ----
def read_file(path):
    """Return the text of a file."""
    return read_text(path)


def fasta(path):
    """Parse a FASTA file -> {name: sequence}."""
    return L1.parse_fasta(read_text(path))


def mutate(original, mutated):
    """Classify the change original -> mutated (Silent/Missense/Nonsense/Frameshift)."""
    return L2.classify(original, mutated)


def pdp_brute(L, jobs=1):
    """Brute-force partial digest: all maps X with delta X == L (jobs=K parallel)."""
    return PAR.parallel_brute_force_pdp(L, jobs)[0]


def pdp_bb(L):
    """PLACE partial digest: (solutions, stats)."""
    return L4.partial_digest(L)


def motif_score(dna, starts, l):
    """Consensus score of 1-based start vector `starts` with motif length l."""
    return L5.consensus_score(dna, starts, l)


def motif_search(dna, l):
    """Median string branch and bound: (pattern, distance, visited, leaves)."""
    return L6.median_string_bb(dna, l)


def reversals(p):
    """SimpleReversalSort steps [((i, j), permutation), ...]."""
    return L7.simple_reversal_sort(p)


def pancake(p):
    """Pancake sort flips for permutation p."""
    return L7.pancake_sort(p)


def pipeline(path, enzyme, cut_offset=1, motif_len=4, window=20,
             permutation=None, out="report.txt"):
    """Run the six-stage pipeline on a FASTA file and write the report file."""
    report = run_pipeline(read_text(path), enzyme, cut_offset, motif_len,
                          window, permutation, input_label(path))
    Path(out).write_text(report, encoding="utf-8", newline="\n")
    return f"wrote {out}"


def _build_registry():
    reg = {}
    for mod in (L1, L2, L3, L4, L5, L6, L7):
        for name in getattr(mod, "__all__", None) or [
                n for n, f in vars(mod).items()
                if inspect.isfunction(f) and f.__module__ == mod.__name__
                and not n.startswith("_")]:
            if name in ("place", "windows"):      # internal helpers
                continue
            reg[name] = getattr(mod, name)
    for f in (read_file, fasta, mutate, pdp_brute, pdp_bb, motif_score,
              motif_search, reversals, pancake, pipeline):
        reg[f.__name__] = f
    return reg


REGISTRY = _build_registry()
BUILTINS = {"help": "list commands, or `help <name>` for one command",
            "ls": "list session variables",
            "set": "set <name> = <expr>  bind a value to a name",
            "quit": "exit the REPL"}


class Repl:
    def __init__(self):
        self.vars = {}

    # ---- safe expression evaluator ----
    def _eval(self, node):
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.List):
            return [self._eval(e) for e in node.elts]
        if isinstance(node, ast.Tuple):
            return tuple(self._eval(e) for e in node.elts)
        if isinstance(node, ast.Set):
            return {self._eval(e) for e in node.elts}
        if isinstance(node, ast.Dict):
            return {self._eval(k): self._eval(v) for k, v in zip(node.keys, node.values)}
        if isinstance(node, ast.Name):
            if node.id in self.vars:
                return self.vars[node.id]
            raise NameError(f"name '{node.id}' is not defined (use set)")
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            v = self._eval(node.operand)
            return -v if isinstance(node.op, ast.USub) else +v
        if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
            a, b = self._eval(node.left), self._eval(node.right)
            return a + b if isinstance(node.op, ast.Add) else a - b
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.func.id not in REGISTRY:
                name = node.func.id if isinstance(node.func, ast.Name) else "?"
                raise LookupError(name)
            args = [self._eval(a) for a in node.args]
            kwargs = {k.arg: self._eval(k.value) for k in node.keywords}
            return REGISTRY[node.func.id](*args, **kwargs)
        raise ValueError("unsupported expression")

    def evaluate(self, expr):
        return self._eval(ast.parse(expr.strip(), mode="eval").body)

    def _help(self, name=None):
        if name is None:
            rows = [f"{n:<22} {d}" for n, d in BUILTINS.items()]
            for n in sorted(REGISTRY):
                doc = (inspect.getdoc(REGISTRY[n]) or "").splitlines()
                rows.append(f"{n:<22} {doc[0] if doc else ''}")
            return "\n".join(rows)
        if name in BUILTINS:
            return f"{name}: {BUILTINS[name]}"
        if name in REGISTRY:
            f = REGISTRY[name]
            return f"{name}{inspect.signature(f)}\n{inspect.getdoc(f) or ''}"
        return f"error: unknown command '{name}'. try 'help'."

    def execute(self, line):
        """Run one line. Returns (output_or_None, keep_running)."""
        line = line.strip()
        if not line or line.startswith("#"):
            return None, True
        if line in ("quit", "exit"):
            return None, False
        if line == "ls":
            return "\n".join(sorted(self.vars)) or "(no variables)", True
        if line == "help" or line.startswith("help "):
            return self._help(line[4:].strip() or None), True
        m = re.match(r"^(?:set\s+)?([A-Za-z_]\w*)\s*=(?!=)\s*(.+)$", line)
        try:
            if m:
                name = m.group(1)
                if name in BUILTINS:
                    return f"error: '{name}' is a reserved command name", True
                self.vars[name] = self.evaluate(m.group(2))
                return None, True
            head = re.match(r"[A-Za-z_]\w*", line)
            if head and head.group() not in REGISTRY and head.group() not in self.vars:
                return f"error: unknown command '{head.group()}'. try 'help'.", True
            value = self.evaluate(line)
            return (None if value is None else repr(value)), True
        except LookupError as e:
            return f"error: unknown command '{e.args[0]}'. try 'help'.", True
        except SyntaxError:
            return "error: invalid syntax", True
        except Exception as e:                       # never crash the loop
            return f"error: {type(e).__name__}: {e}", True


def main(argv=None):
    repl = Repl()
    while True:
        try:
            line = input(PROMPT)
        except EOFError:
            print()
            break
        out, keep = repl.execute(line)
        if out is not None:
            print(out)
        if not keep:
            break
    return 0


if __name__ == "__main__":
    sys.exit(main())
