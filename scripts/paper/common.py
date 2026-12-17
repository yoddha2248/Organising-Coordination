"""Shared style and caption bookkeeping for the RA paper figures (D103).
Every figure script draws only from released result files and records each number its caption quotes, with the file
and JSON path it came from, in docs/papers/ra/figures/fig_<n>.json. tests/test_paper_numbers.py re-reads each source and
checks the value, so a caption cannot drift from the data."""
from __future__ import annotations

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "docs/papers/ra/figures")
# reference palette (dataviz skill, light mode): fixed slot order; slot 1 always means "coordinator / the tested arm"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#dcdad5"
S1, S2, S3, S4 = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6"
SEQ = "Blues"

plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "lines.linewidth": 2.0, "lines.markersize": 4.5, "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none",
                     "savefig.bbox": "tight", "savefig.dpi": 200, "font.family": "DejaVu Sans"})


def seal_list():
    """Seals: the public docs/seals.yaml in the export, docs/roadmap.yaml in the repository."""
    import yaml
    pub = os.path.join(ROOT, "docs/seals.yaml")
    src = pub if os.path.exists(pub) else os.path.join(ROOT, "docs/roadmap.yaml")
    return yaml.safe_load(open(src, encoding="utf-8"))["seals"]


def gate_criteria():
    """{gate: (sealed criterion, seal)}: the public docs/gates.yaml in the export (names already public), else the
    gate definitions in docs/roadmap.yaml and docs/studies/*/study.yaml (first definition wins)."""
    import glob
    import yaml
    pub = os.path.join(ROOT, "docs/gates.yaml")
    if os.path.exists(pub):
        return {g["id"]: (g["criterion"], g["seal"]) for g in yaml.safe_load(open(pub, encoding="utf-8"))["gates"]}
    out = {}
    for f in [os.path.join(ROOT, "docs/roadmap.yaml")] + sorted(glob.glob(os.path.join(ROOT, "docs/studies/*/study.yaml"))):
        for g in yaml.safe_load(open(f, encoding="utf-8")).get("gates", []) or []:
            if isinstance(g, dict) and "id" in g:
                out.setdefault(g["id"], (g.get("criterion", ""), g.get("lock", "")))
    return out


def load(rel):
    return json.load(open(os.path.join(ROOT, rel), encoding="utf-8"))


def get(rel, path):
    """Follow a path of keys / indices / {key: value} selectors into a JSON file."""
    d = load(rel)
    for p in path:
        if isinstance(p, dict):
            (k, v), = p.items(); d = next(x for x in d if x.get(k) == v)
        else:
            d = d[p]
    return d


class Caption:
    def __init__(self, n):
        self.n, self.numbers = n, {}

    def num(self, name, rel, path, fmt="{:.2f}"):
        v = get(rel, path); self.numbers[name] = {"value": v, "source": rel, "path": path, "fmt": fmt}
        return fmt.format(v) if fmt else v

    def save(self, fig, text, title):
        os.makedirs(OUT, exist_ok=True)
        fig.savefig(os.path.join(OUT, f"fig_{self.n}.pdf")); fig.savefig(os.path.join(OUT, f"fig_{self.n}.png"))
        json.dump({"figure": self.n, "title": title, "caption": text, "numbers": self.numbers}, open(os.path.join(OUT, f"fig_{self.n}.json"), "w", encoding="utf-8", newline="\n"),
                  indent=1, ensure_ascii=False)
        plt.close(fig); print(f"fig_{self.n}: {title}")
