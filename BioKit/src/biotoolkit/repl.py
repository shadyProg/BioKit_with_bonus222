"""Interactive shell. Expressions are read with ast and never passed to eval."""
import ast
import inspect
import re
import shlex
import sys

from biotoolkit import cli
from biotoolkit import lab1_dna, lab2_ops, lab3_pdp_brute, lab4_pdp_bb
from biotoolkit import lab5_motif_score, lab6_motif_search, lab7_rearrangements
from biotoolkit.pipeline import run_pipeline

_EXPORTS = {
    lab1_dna: "complement reverse_complement gc_content hydrogen_bonds is_palindromic_site "
              "find_sites most_gc_rich_window parse_fasta storage_mb",
    lab2_ops: "transcribe translate classify pcr_copies cycles_needed digest "
              "copy_sequential copy_doubling",
    lab3_pdp_brute: "delta_multiset n_from_len brute_force_pdp mirror",
    lab4_pdp_bb: "distances partial_digest spdp",
    lab5_motif_score: "profile consensus score info_content consensus_score "
                      "greedy_motif_search brute_force_motif",
    lab6_motif_search: "hamming total_distance brute_force_median nearest_windows "
                       "median_string_bb",
    lab7_rearrangements: "reverse simple_reversal_sort bfs_distances pancake_sort",
}
REGISTRY = {name: getattr(module, name)
            for module, names in _EXPORTS.items() for name in names.split()}
REGISTRY.update(pdp_brute=REGISTRY["brute_force_pdp"], pdp_bb=REGISTRY["partial_digest"],
                run_pipeline=run_pipeline)

_ASSIGN = re.compile(r"^(?:set\s+)?([A-Za-z_]\w*)\s*=(?!=)\s*(.+)$")


def _unknown(name: str) -> ValueError:
    return ValueError(f"unknown command '{name}'. try 'help'.")


def _evaluate(node, variables: dict):
    if isinstance(node, ast.Constant) and isinstance(node.value, (str, int, float)):
        return node.value
    if isinstance(node, (ast.List, ast.Tuple)):
        items = [_evaluate(e, variables) for e in node.elts]
        return items if isinstance(node, ast.List) else tuple(items)
    if (isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub)
            and isinstance(node.operand, ast.Constant)
            and isinstance(node.operand.value, (int, float))):
        return -node.operand.value
    if isinstance(node, ast.Name):
        if node.id in variables:
            return variables[node.id]
        raise _unknown(node.id)
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
        if node.func.id not in REGISTRY:
            raise _unknown(node.func.id)
        return REGISTRY[node.func.id](*[_evaluate(a, variables) for a in node.args])
    raise ValueError("unsupported syntax")


def _help(name: str = None) -> None:
    if name is None:
        print("commands: help, help <name>, ls, set x = <expr>, pipeline <options>, quit")
        for key, func in sorted(REGISTRY.items()):
            summary = (func.__doc__ or "").strip().splitlines()
            print(f"  {key}: {summary[0] if summary else ''}")
    elif name in REGISTRY:
        print(f"{name}{inspect.signature(REGISTRY[name])}\n{inspect.getdoc(REGISTRY[name])}")
    else:
        raise _unknown(name)


def execute(line: str, variables: dict) -> bool:
    """Run one line. Return False when the session should end."""
    words = line.split()
    if not words:
        return True
    head = words[0]
    if line.strip() == "quit":
        return False
    if head == "help" and len(words) <= 2:
        _help(*words[1:])
    elif line.strip() == "ls":
        print(" ".join(sorted(variables)) or "(no variables)")
    elif head == "pipeline":
        # posix=False keeps the backslashes in Windows paths.
        argv = [t[1:-1] if len(t) > 1 and t[0] == t[-1] and t[0] in "\"'" else t
                for t in shlex.split(line, posix=False)]
        cli.run(argv)
    else:
        match = _ASSIGN.match(line.strip())
        source = match.group(2) if match else line.strip()
        try:
            tree = ast.parse(source, mode="eval")
        except SyntaxError:
            if not match and re.match(r"^[A-Za-z_]", head) and "(" not in line:
                raise _unknown(head) from None
            raise ValueError("invalid syntax") from None
        value = _evaluate(tree.body, variables)
        if match:
            variables[match.group(1)] = value
        else:
            print(repr(value))
    return True


def main() -> None:
    variables = {}
    while True:
        try:
            if not execute(input("biotoolkit> "), variables):
                return
        except EOFError:
            print()
            return
        except KeyboardInterrupt:
            print()
        except cli.ERRORS as exc:
            print(f"error: {exc}")
        except Exception as exc:  # last resort: the shell must not crash in a demo
            print(f"error: {type(exc).__name__}: {exc}", file=sys.stdout)
