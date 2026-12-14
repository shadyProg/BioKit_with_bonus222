"""Bonus B - Tkinter visualisation (stdlib only: tkinter + tkinter.Canvas).

Layering
--------
* ``*_data`` functions (top of file) turn core-module results into plain
  numbers/tuples. They import nothing from tkinter and are unit-tested.
* ``BioKitApp`` only DRAWS those numbers on Canvas widgets. No algorithm
  logic lives here: sites come from lab1.find_sites, fragments from
  lab2.digest, GC from lab1.gc_content, logo from lab5, reversals from lab7.

INDEXING CONVENTION
-------------------
Site positions and window starts shown to the user are 1-BASED. Map
coordinates (cut points) are 0-based base-pair offsets from the left end,
exactly as in the pipeline's X.
"""
from . import lab1_dna as L1, lab2_ops as L2, lab5_motif_score as L5
from . import lab7_rearrangements as L7
from .pipeline import (read_text, parse_sequences, DEFAULT_PERMUTATION,
                       MOTIF_EXAMPLE)

BASE_COLORS = {"A": "#2ca02c", "C": "#1f77b4", "G": "#ff7f0e", "T": "#d62728"}


# ----------------------------------------------------------- data (no tkinter)
def restriction_map_data(seq, enzyme, cut_offset=1):
    """-> dict(length, sites (1-based starts), cuts (map coordinates), fragments)."""
    seq, enzyme = seq.upper(), enzyme.upper().strip()
    sites = L1.find_sites(seq, enzyme) if enzyme else []
    frags = L2.digest(seq, enzyme, cut_offset) if enzyme else ([seq] if seq else [])
    cuts, pos = [], 0
    for f in frags[:-1]:
        pos += len(f)
        cuts.append(pos)
    return {"length": len(seq), "sites": sites, "cuts": cuts,
            "fragments": [len(f) for f in frags]}


def gc_plot_data(seq, window=20):
    """-> [(1-based window start, GC fraction)] for every window of the sequence."""
    seq = seq.upper()
    if window < 1 or len(seq) < window:
        return []
    return [(i + 1, L1.gc_content(seq[i:i + window]))
            for i in range(len(seq) - window + 1)]


def motif_logo_data(dna, l, starts=None):
    """-> list (one per column) of [(base, height_in_bits)] sorted by height.

    starts: optional 1-based start vector; default = greedy motif search.
    height = base frequency * information content of the column.
    """
    dna = [s.upper() for s in dna]
    if starts is not None:
        subs = [s[p - 1:p - 1 + l] for s, p in zip(dna, starts)]
    else:
        subs = L5.greedy_motif_search(dna, l)
    if not subs:
        return []
    prof = L5.profile(subs)
    cols = []
    for c in range(l):
        counts = [prof[b][c] for b in "ACGT"]
        total = sum(counts)
        bits = L5.info_content(counts)
        col = [(b, prof[b][c] / total * bits) for b in "ACGT" if prof[b][c]]
        cols.append(sorted(col, key=lambda x: x[1]))
    return cols


def permutation_diagram_data(perm):
    """-> [(move or None, permutation)] : start state then every reversal."""
    perm = tuple(perm)
    return [(None, perm)] + [(mv, p) for mv, p in L7.simple_reversal_sort(perm)]


# ------------------------------------------------------------------ Tk drawing
def _tk():
    import tkinter as tk                      # imported lazily: headless-safe
    from tkinter import ttk, filedialog, messagebox
    return tk, ttk, filedialog, messagebox


class BioKitApp:
    W, H = 760, 300

    def __init__(self, root=None):
        tk, ttk, self._fd, self._mb = _tk()
        self.tk = tk
        self.root = root or tk.Tk()
        self.root.title("BioKit")
        top = ttk.Frame(self.root)
        top.pack(fill="x", padx=6, pady=4)
        self.v = {k: tk.StringVar(value=d) for k, d in (
            ("fasta", ""), ("enzyme", "GAATTC"), ("offset", "1"),
            ("window", "20"), ("motif", "4"),
            ("perm", " ".join(map(str, DEFAULT_PERMUTATION))))}
        for r, (lab, key, wd) in enumerate((
                ("FASTA", "fasta", 28), ("Enzyme", "enzyme", 10), ("Cut offset", "offset", 4),
                ("GC window", "window", 4), ("Motif len", "motif", 4),
                ("Permutation", "perm", 18))):
            ttk.Label(top, text=lab).grid(row=r // 3, column=(r % 3) * 2, sticky="e")
            ttk.Entry(top, textvariable=self.v[key], width=wd).grid(
                row=r // 3, column=(r % 3) * 2 + 1, padx=3)
        ttk.Button(top, text="Browse…", command=self.browse).grid(row=0, column=6)
        ttk.Button(top, text="Draw", command=self.draw_all).grid(row=1, column=6)
        nb = ttk.Notebook(self.root)
        nb.pack(fill="both", expand=True, padx=6, pady=4)
        self.canvas = {}
        for key, title in (("map", "Restriction map"), ("gc", "GC plot"),
                           ("logo", "Motif logo"), ("perm", "Permutation")):
            c = tk.Canvas(nb, width=self.W, height=self.H, bg="white")
            nb.add(c, text=title)
            self.canvas[key] = c
        self.status = tk.StringVar()
        ttk.Label(self.root, textvariable=self.status).pack(fill="x", padx=6)

    # -- helpers
    def browse(self):
        path = self._fd.askopenfilename(filetypes=[("FASTA", "*.fasta *.fa *.txt"), ("All", "*")])
        if path:
            self.v["fasta"].set(path)
            self.draw_all()

    def _first_seq_and_all(self):
        path = self.v["fasta"].get().strip()
        if not path:
            return "", []
        text = read_text(path)
        recs = L1.parse_fasta(text)
        seq = next(iter(recs.values()), "")
        return seq, parse_sequences(text)

    def draw_all(self):
        try:
            seq, seqs = self._first_seq_and_all()
            self.draw_map(seq)
            self.draw_gc(seq)
            self.draw_logo(seqs)
            self.draw_perm()
            self.status.set(f"sequence length {len(seq)}")
        except (OSError, ValueError) as e:
            self.status.set(f"error: {e}")

    @staticmethod
    def _clear(c, msg=None):
        c.delete("all")
        if msg:
            c.create_text(20, 20, anchor="w", text=msg)

    # -- the four views
    def draw_map(self, seq):
        c = self.canvas["map"]
        self._clear(c)
        d = restriction_map_data(seq, self.v["enzyme"].get(), int(self.v["offset"].get() or 1))
        if not d["length"]:
            return self._clear(c, "load a FASTA file")
        x0, x1, y = 40, self.W - 40, 120
        sc = (x1 - x0) / d["length"]
        c.create_rectangle(x0, y - 8, x1, y + 8, fill="#dddddd", outline="black")
        for cut, site in zip(d["cuts"], d["sites"]):
            x = x0 + cut * sc
            c.create_line(x, y - 30, x, y + 30, fill="red", width=2)
            c.create_text(x, y - 40, text=f"cut {cut} (site {site})", font=("TkDefaultFont", 8))
        pos = 0
        for i, f in enumerate(d["fragments"]):
            mid = x0 + (pos + f / 2) * sc
            c.create_text(mid, y + 28 + 14 * (i % 2), text=f"{f} bp", fill="#333333")
            pos += f
        c.create_text(x0, y + 80, anchor="w", text=f"length {d['length']} bp (drawn to scale)")

    def draw_gc(self, seq):
        c = self.canvas["gc"]
        self._clear(c)
        data = gc_plot_data(seq, int(self.v["window"].get() or 20))
        if not data:
            return self._clear(c, "sequence shorter than the window (or no file)")
        x0, x1, y0, y1 = 50, self.W - 20, 20, self.H - 40
        c.create_rectangle(x0, y0, x1, y1)
        for frac in (0, 0.5, 1):
            y = y1 - frac * (y1 - y0)
            c.create_text(x0 - 6, y, anchor="e", text=f"{frac:.1f}")
        n = max(len(data) - 1, 1)
        pts = []
        for k, (start, g) in enumerate(data):
            pts += [x0 + k / n * (x1 - x0), y1 - g * (y1 - y0)]
        if len(pts) >= 4:
            c.create_line(*pts, fill="#1f77b4", width=2)
        else:
            c.create_oval(pts[0] - 3, pts[1] - 3, pts[0] + 3, pts[1] + 3, fill="#1f77b4")
        c.create_text((x0 + x1) / 2, y1 + 22, text="window start (1-based) →")
        c.create_text(x0, y1 + 10, anchor="w", text=str(data[0][0]))
        c.create_text(x1, y1 + 10, anchor="e", text=str(data[-1][0]))

    def draw_logo(self, seqs):
        c = self.canvas["logo"]
        self._clear(c)
        l = int(self.v["motif"].get() or 4)
        dna = seqs if len(seqs) >= 2 else MOTIF_EXAMPLE
        cols = motif_logo_data(dna, l)
        if not cols:
            return self._clear(c, "motif length too long for the sequences")
        base_y, unit = self.H - 40, (self.H - 80) / 2.0       # 2 bits = full height
        cw = min(60, (self.W - 80) / len(cols))
        for k, col in enumerate(cols):
            x, y = 50 + k * cw, base_y
            for b, h in col:
                ph = h * unit
                if ph <= 0.5:
                    continue
                c.create_rectangle(x, y - ph, x + cw - 4, y, fill=BASE_COLORS[b], outline="")
                c.create_text(x + (cw - 4) / 2, y - ph / 2, text=b, fill="white",
                              font=("TkDefaultFont", max(6, int(ph * 0.6)), "bold"))
                y -= ph
            c.create_text(x + (cw - 4) / 2, base_y + 12, text=str(k + 1))
        c.create_text(10, 10, anchor="w", text="bits (greedy motif search)")

    def draw_perm(self):
        c = self.canvas["perm"]
        self._clear(c)
        try:
            perm = tuple(int(t) for t in self.v["perm"].get().replace(",", " ").split())
            states = permutation_diagram_data(perm)
        except ValueError as e:
            return self._clear(c, f"error: {e}")
        n = len(perm)
        if n == 0:
            return self._clear(c, "empty permutation")
        cell = min(36, (self.W - 120) / n)
        rowh = min(30, (self.H - 20) / len(states))
        for r, (mv, p) in enumerate(states):
            y = 10 + r * rowh
            label = "start" if mv is None else f"p({mv[0]},{mv[1]})"
            c.create_text(8, y + rowh / 2, anchor="w", text=label)
            for k, v in enumerate(p):
                x = 80 + k * cell
                moved = mv is not None and mv[0] <= k + 1 <= mv[1]
                c.create_rectangle(x, y, x + cell - 2, y + rowh - 2,
                                   fill="#ffe08a" if moved else "#eeeeee", outline="#888888")
                c.create_text(x + cell / 2 - 1, y + rowh / 2 - 1, text=str(v))

    def run(self):
        self.draw_all()
        self.root.mainloop()


def main():
    try:
        app = BioKitApp()
    except Exception as e:          # ImportError (no tkinter) or TclError (no display)
        print(f"error: cannot start the GUI ({type(e).__name__}: {e})")
        return 1
    app.run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
