"""Bonus B - Tkinter visualisation (stdlib only: tkinter + tkinter.Canvas).

Layering
--------
* ``*_data`` functions turn core-module results into plain numbers/tuples.
  They import nothing from tkinter and are unit-tested.
* ``BioKitApp`` only draws those numbers. Sites come from lab1.find_sites,
  fragments from lab2.digest, GC from lab1.gc_content, the logo from lab5,
  reversals and flips from lab7.

INDEXING CONVENTION
-------------------
Site positions and window starts shown to the user are 1-BASED. Cut
coordinates are 0-based base-pair offsets from the left end.
"""
from . import lab1_dna as L1, lab2_ops as L2, lab5_motif_score as L5
from . import lab7_rearrangements as L7
from . import pipeline as PL

BASE_COLORS = {"A": "#2e9e5b", "C": "#2f6fbd", "G": "#e8930c", "T": "#d1433f"}
FRAGMENT_COLORS = ("#8fb8de", "#c9dcef")
INK, MUTED, GRID, ACCENT = "#1f2933", "#6b7785", "#e3e8ee", "#2f6fbd"
FONT = ("TkDefaultFont", 9)
BOLD = ("TkDefaultFont", 11, "bold")
MAX_GREEDY_PAIRS = 300_000      # first step of greedy search; keeps the window responsive
MAX_DIAGRAM_N = 60
ERRORS = (OSError, ValueError, KeyError, IndexError, ZeroDivisionError, MemoryError)


# ----------------------------------------------------------- data (no tkinter)
def restriction_map_data(seq, enzyme, cut_offset=1):
    """-> dict(length, sites (1-based starts), cuts (map coordinates), fragments)."""
    seq, enzyme = seq.upper(), enzyme.upper().strip()
    sites = L1.find_sites(seq, enzyme) if enzyme else []
    frags = L2.digest(seq, enzyme, cut_offset) if enzyme else ([seq] if seq else [])
    # One cut per site, so markers and site labels always stay paired.
    cuts = [p - 1 + cut_offset for p in sites]
    return {"length": len(seq), "sites": sites, "cuts": cuts,
            "fragments": [len(f) for f in frags]}


def gc_plot_data(seq, window=20):
    """-> [(1-based window start, GC fraction)] for every window of the sequence."""
    seq = seq.upper()
    if window < 1 or len(seq) < window:
        return []
    return [(i + 1, L1.gc_content(seq[i:i + window]))
            for i in range(len(seq) - window + 1)]


def downsample(points, buckets):
    """Keep the lowest and highest point of each bucket, so peaks stay visible."""
    if len(points) <= 2 * buckets:
        return list(points)
    out = []
    for b in range(buckets):
        chunk = points[b * len(points) // buckets:(b + 1) * len(points) // buckets]
        low = min(chunk, key=lambda p: p[1])
        high = max(chunk, key=lambda p: p[1])
        out.extend(sorted({low, high}))
    return out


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
        if not total:           # column made only of non-ACGT symbols
            cols.append([])
            continue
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
    from tkinter import ttk, filedialog
    return tk, ttk, filedialog


def _size(canvas, default_w, default_h):
    """Current canvas size; the default before the window is shown."""
    w, h = canvas.winfo_width(), canvas.winfo_height()
    if not isinstance(w, int) or not isinstance(h, int) or w < 100 or h < 100:
        return default_w, default_h
    return w, h


def _message(canvas, text, color=MUTED):
    w, _ = _size(canvas, BioKitApp.W, BioKitApp.H)
    canvas.create_text(24, 28, anchor="nw", text=text, fill=color, font=BOLD, width=w - 48)


def _title(canvas, title, subtitle):
    canvas.create_text(24, 18, anchor="w", text=title, fill=INK, font=BOLD)
    canvas.create_text(24, 38, anchor="w", text=subtitle, fill=MUTED, font=FONT)


def _paint_map(canvas, w, h, d, enzyme):
    x0, x1, y = 40, w - 40, 160
    scale = (x1 - x0) / d["length"]
    _title(canvas, "Restriction map (to scale)",
           f"{d['length']} bp  |  {enzyme or 'no enzyme'}  |  {len(d['sites'])} site(s)  |  "
           f"{len(d['fragments'])} fragment(s)")
    pos = 0
    for i, size in enumerate(d["fragments"]):
        left, right = x0 + pos * scale, x0 + (pos + size) * scale
        canvas.create_rectangle(left, y - 14, right, y + 14,
                                fill=FRAGMENT_COLORS[i % 2], outline="")
        if right - left > 48:                 # label only where it fits
            canvas.create_text((left + right) / 2, y, text=f"{size} bp", fill=INK, font=FONT)
        pos += size
    lane_end = [-1.0, -1.0, -1.0]             # right edge of the last label per lane
    for cut, site in zip(d["cuts"], d["sites"]):
        x = x0 + min(cut, d["length"]) * scale
        canvas.create_line(x, y - 22, x, y + 22, fill=BASE_COLORS["T"], width=2)
        for lane, end in enumerate(lane_end):
            if x - 38 > end:
                top = y - 34 - 18 * lane
                canvas.create_line(x, top + 8, x, y - 22, fill=GRID)
                canvas.create_text(x, top, text=f"site {site}", fill=INK, font=FONT)
                lane_end[lane] = x + 38
                break
    canvas.create_text(x0, y + 34, anchor="w", text="0", fill=MUTED, font=FONT)
    canvas.create_text(x1, y + 34, anchor="e", text=str(d["length"]), fill=MUTED, font=FONT)
    shown = ", ".join(map(str, d["fragments"][:40]))
    more = len(d["fragments"]) - 40
    canvas.create_text(x0, y + 66, anchor="nw", width=x1 - x0, fill=INK, font=FONT,
                       text="Fragment lengths (bp): " + shown
                       + (f" ... and {more} more" if more > 0 else ""))


def _paint_gc(canvas, w, h, points, window):
    x0, x1, y0, y1 = 56, w - 28, 62, h - 48
    best = max(points, key=lambda p: p[1])
    _title(canvas, f"GC content, window of {window} bp",
           f"highest {best[1]:.3f} at window start {best[0]} (1-based)")
    for frac in (0, 0.25, 0.5, 0.75, 1):
        y = y1 - frac * (y1 - y0)
        canvas.create_line(x0, y, x1, y, fill=GRID)
        canvas.create_text(x0 - 8, y, anchor="e", text=f"{frac:.2f}", fill=MUTED, font=FONT)
    first, last = points[0][0], points[-1][0]
    span = max(last - first, 1)

    def xy(point):
        return x0 + (point[0] - first) / span * (x1 - x0), y1 - point[1] * (y1 - y0)

    coords = [v for p in downsample(points, max(int(x1 - x0), 1)) for v in xy(p)]
    if len(coords) >= 4:
        canvas.create_line(*coords, fill=ACCENT, width=2)
    bx, by = xy(best)
    canvas.create_oval(bx - 4, by - 4, bx + 4, by + 4, fill=BASE_COLORS["T"], outline="")
    canvas.create_text(x0, y1 + 14, anchor="w", text=str(first), fill=MUTED, font=FONT)
    canvas.create_text(x1, y1 + 14, anchor="e", text=str(last), fill=MUTED, font=FONT)
    canvas.create_text((x0 + x1) / 2, y1 + 30, text="window start (1-based)",
                       fill=MUTED, font=FONT)


def _paint_logo(canvas, w, h, cols, source):
    x0, y0, base = 56, 62, h - 40
    _title(canvas, "Motif logo (greedy motif search)", source)
    unit = (base - y0) / 2.0                  # 2 bits = full height
    width = min(70, (w - x0 - 24) / len(cols))
    for bits in (0, 1, 2):
        y = base - bits * unit
        canvas.create_line(x0, y, x0 + width * len(cols), y, fill=GRID)
        canvas.create_text(x0 - 8, y, anchor="e", text=f"{bits} bit", fill=MUTED, font=FONT)
    for k, col in enumerate(cols):
        x, y = x0 + k * width, base
        for b, height in col:
            px = height * unit
            if px <= 0.5:
                continue
            canvas.create_rectangle(x + 2, y - px, x + width - 2, y,
                                    fill=BASE_COLORS[b], outline="white")
            size = int(min(px * 0.55, width * 0.55))
            if size >= 7:
                canvas.create_text(x + width / 2, y - px / 2, text=b, fill="white",
                                   font=("TkDefaultFont", size, "bold"))
            y -= px
        canvas.create_text(x + width / 2, base + 14, text=str(k + 1), fill=MUTED, font=FONT)


def _paint_perm(canvas, w, h, states, summary):
    n = len(states[0][1])
    cell = max(14, min(44, (w - 130) / n))
    row = 30
    _title(canvas, "Simple reversal sort", summary)
    for r, (mv, p) in enumerate(states):
        y = 58 + r * row
        label = "start" if mv is None else f"p({mv[0]},{mv[1]})"
        canvas.create_text(24, y + 12, anchor="w", text=label, fill=MUTED, font=FONT)
        for k, value in enumerate(p):
            x = 90 + k * cell
            moved = mv is not None and mv[0] <= k + 1 <= mv[1]
            canvas.create_rectangle(x, y, x + cell - 3, y + row - 6, outline="",
                                    fill="#ffd66b" if moved else "#e9eef4")
            canvas.create_text(x + (cell - 3) / 2, y + 12, text=str(value), fill=INK, font=FONT)


class BioKitApp:
    W, H = 760, 420
    VIEWS = (("map", "Restriction map"), ("gc", "GC plot"),
             ("logo", "Motif logo"), ("perm", "Permutation"))
    FIELDS = (("fasta", "FASTA file", ""), ("enzyme", "Enzyme site", "GAATTC"),
              ("offset", "Cut offset", "1"), ("window", "GC window", "20"),
              ("motif", "Motif length", "4"),
              ("perm", "Permutation", " ".join(map(str, PL.DEFAULT_PERMUTATION))))

    def __init__(self, root=None):
        tk, ttk, self._fd = _tk()
        self.root = root or tk.Tk()
        self.root.title("BioKit")
        self.root.minsize(900, 500)
        ttk.Style().theme_use("clam")

        side = ttk.Frame(self.root, padding=12)
        side.pack(side="left", fill="y")
        self.v = {}
        for key, label, default in self.FIELDS:
            self.v[key] = tk.StringVar(value=default)
            ttk.Label(side, text=label).pack(anchor="w", pady=(8, 2))
            ttk.Entry(side, textvariable=self.v[key], width=24).pack(fill="x")
            if key == "fasta":
                ttk.Button(side, text="Browse...", command=self.browse).pack(fill="x", pady=(4, 0))
        ttk.Button(side, text="Draw  (Enter)", command=self.draw_all).pack(fill="x", pady=(16, 0))

        self.status = tk.StringVar()
        ttk.Label(self.root, textvariable=self.status, padding=(8, 4)).pack(side="bottom", fill="x")
        tabs = ttk.Notebook(self.root)
        tabs.pack(side="left", fill="both", expand=True, padx=(0, 8), pady=8)

        self.canvas, self._painters = {}, {}
        for key, title in self.VIEWS:
            page = ttk.Frame(tabs)
            tabs.add(page, text=title)
            canvas = tk.Canvas(page, width=self.W, height=self.H, bg="white",
                               highlightthickness=0)
            bar = ttk.Scrollbar(page, orient="vertical", command=canvas.yview)
            bar.pack(side="right", fill="y")
            canvas.pack(side="left", fill="both", expand=True)
            canvas.configure(yscrollcommand=bar.set)
            canvas.bind("<Configure>", lambda _e, k=key: self.redraw(k))
            for event, step in (("<Button-4>", -2), ("<Button-5>", 2)):   # Linux wheel
                canvas.bind(event, lambda _e, c=canvas, s=step: self._scroll(c, s))
            canvas.bind("<MouseWheel>",                                   # Windows/macOS
                        lambda e, c=canvas: self._scroll(c, -2 if e.delta > 0 else 2))
            self.canvas[key] = canvas
        self.root.bind("<Return>", lambda _e: self.draw_all())

    # -- helpers
    @staticmethod
    def _scroll(canvas, step):
        top, bottom = canvas.yview()
        if (top, bottom) != (0.0, 1.0):
            canvas.yview_scroll(step, "units")

    def browse(self):
        path = self._fd.askopenfilename(filetypes=[("FASTA", "*.fasta *.fa *.txt"), ("All", "*")])
        if path:
            self.v["fasta"].set(path)
            self.draw_all()

    def redraw(self, key):
        """Repaint one view from its stored data, at the current canvas size."""
        canvas, painter = self.canvas[key], self._painters.get(key)
        canvas.delete("all")
        if painter is None:
            return
        painter(canvas, *_size(canvas, self.W, self.H))
        box = canvas.bbox("all")
        if box:
            _, h = _size(canvas, self.W, self.H)
            canvas.configure(scrollregion=(0, 0, 0, max(h, box[3] + 16)))

    def _show(self, key, painter):
        self._painters[key] = painter
        self.redraw(key)

    def _build(self, key, make):
        """Compute one view. A failure is shown on that tab only."""
        try:
            self._show(key, make())
        except ERRORS as error:
            text = f"error: {error}"
            self._show(key, lambda c, w, h: _message(c, text, BASE_COLORS["T"]))
            return text
        return None

    def _int(self, key, label):
        text = self.v[key].get().strip()
        try:
            return int(text)
        except ValueError:
            raise ValueError(f"{label} must be a whole number, got {text!r}") from None

    # -- the four views: each returns a painter
    def _make_map(self, seq):
        enzyme = self.v["enzyme"].get().upper().strip()
        data = restriction_map_data(seq, enzyme, self._int("offset", "Cut offset"))
        return lambda c, w, h: _paint_map(c, w, h, data, enzyme)

    def _make_gc(self, seq):
        window = self._int("window", "GC window")
        points = gc_plot_data(seq, window)
        if not points:
            raise ValueError(f"GC window must be from 1 to the sequence length ({len(seq)})")
        return lambda c, w, h: _paint_gc(c, w, h, points, window)

    def _make_logo(self, seqs):
        length = self._int("motif", "Motif length")
        if PL.USE_INPUT_FASTA_FOR_MOTIFS and len(seqs) >= 2:
            dna, source = seqs, f"source: your FASTA ({len(seqs)} sequences)"
        else:
            dna = PL.MOTIF_EXAMPLE
            source = f"source: built-in example {PL.MOTIF_LABEL} (needs 2+ FASTA records)"
        shortest = min(map(len, dna))
        if not 1 <= length <= shortest:
            raise ValueError(f"Motif length must be from 1 to {shortest} (shortest sequence)")
        if len(dna) > 1 and (len(dna[0]) - length + 1) * (len(dna[1]) - length + 1) > MAX_GREEDY_PAIRS:
            raise ValueError("sequences are too long for the live logo; use `toolkit` for them")
        cols = motif_logo_data(dna, length)
        return lambda c, w, h: _paint_logo(c, w, h, cols, source)

    def _make_perm(self):
        perm = tuple(PL.parse_int_list(self.v["perm"].get()))
        if not 1 <= len(perm) <= MAX_DIAGRAM_N:
            raise ValueError(f"permutation needs 1 to {MAX_DIAGRAM_N} numbers")
        states = permutation_diagram_data(perm)
        summary = f"{len(states) - 1} reversal(s)"
        if len(perm) <= PL.MAX_BFS_N:
            summary += f"  |  exact distance {L7.bfs_distances(len(perm))[perm]}"
        summary += f"  |  pancake flips {L7.pancake_sort(perm)}"
        return lambda c, w, h: _paint_perm(c, w, h, states, summary)

    def draw_perm(self):
        return self._build("perm", self._make_perm)

    def draw_all(self):
        records, load_error = {}, None
        path = self.v["fasta"].get().strip()
        if path:
            try:
                records = L1.parse_fasta(PL.read_text(path))
                if not records:
                    load_error = "no FASTA records in this file"
            except ERRORS as error:
                load_error = str(error)
        seqs = list(records.values())
        errors = []
        for key, make in (("map", self._make_map), ("gc", self._make_gc)):
            if seqs:
                errors.append(self._build(key, lambda m=make: m(seqs[0])))
            else:
                text = f"error: {load_error}" if load_error else "Choose a FASTA file (Browse...)"
                self._show(key, lambda c, w, h, t=text: _message(c, t))
        if load_error:
            self._show("logo", lambda c, w, h: _message(c, f"error: {load_error}"))
            errors.insert(0, f"error: {load_error}")
        else:
            errors.append(self._build("logo", lambda: self._make_logo(seqs)))
        errors.append(self.draw_perm())
        first = next((e for e in errors if e), None)
        if first:
            self.status.set(first)
        elif seqs:
            self.status.set(f"sequence length {len(seqs[0])}")
        else:
            self.status.set("no FASTA file loaded")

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