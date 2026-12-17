"""Every number a figure caption quotes must equal its source (D103): re-read each source file and JSON path recorded by
scripts/paper/*.py in docs/papers/ra/figures/fig_<n>.json, and check the value and its printed form."""
import glob
import json
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "paper"))


def test_caption_numbers_match_sources():
    from common import get
    figs = sorted(glob.glob(os.path.join(ROOT, "docs/papers/ra/figures/fig_*.json")))
    assert figs, "no figure records; run scripts/paper/fig_*.py"
    for f in figs:
        rec = json.load(open(f, encoding="utf-8"))
        for name, n in rec["numbers"].items():
            v = get(n["source"], n["path"])
            assert v == n["value"], f"{os.path.basename(f)} {name}: source now {v}, caption recorded {n['value']}"
            if n["fmt"]:
                assert n["fmt"].format(v) in rec["caption"], f"{os.path.basename(f)} {name}: printed value missing from caption"


# Literal numbers allowed in the text: protocol constants (grid points, costs, sealed criteria, statistics settings) and
# derived ratios checked here. Everything measured comes from \n macros in numbers.tex.
ALLOWED = {"0.01": "step / lock tolerance", "0.5": "spread, crossing level, grid", "95\\%": "interval level", "0.02": "link cost",
           "0.1": "link cost", "0.90": "sealed robustness bar", "90\\%": "sealed robustness bar", "1.0": "grid point", "1.125": "grid point",
           "1.19": "grid point 1.1875", "1.5": "grid point", "1.25": "grid point", "0.05": "BX4a collapse criterion",
           "0.64": "0.75 / K_c (G2e grid)", "0.79": "early K / K_c", "0.85": "1.0 / K_c (G2e grid)", "0.2": "BF5b criterion",
           "10\\%": "BX6b isotonic criterion", "1.96": "normal quantile of the 95\\% binomial band (Appendix E)"}
NOT_NUMBERS = r"Apache-2\.0|CC BY 4\.0|\d*\.\d+\\(?:line|text)width"  # licence names and column widths, not measurements


def test_text_numbers_are_traced():
    import re
    import text_numbers  # scripts/paper (on sys.path above); build() regenerates in memory, nothing is written
    ra = os.path.join(ROOT, "docs/papers/ra")
    before = open(os.path.join(ra, "numbers.tex"), encoding="utf-8").read()
    assert text_numbers.build() == before, "numbers.tex is stale: rerun scripts/paper/text_numbers.py"
    defined = set(re.findall(r"\\newcommand\{(\\n[A-Za-z]+)\}", before))
    for f in glob.glob(os.path.join(ra, "sections", "*.tex")):
        s = open(f, encoding="utf-8").read()
        used = {u for u in re.findall(r"\\n[a-z][A-Za-z]*", s)}
        assert used <= defined, f"{os.path.basename(f)}: undefined {sorted(used - defined)}"
        bare = set(re.findall(r"(?<![\\\w])(\d+\.\d+|\d+\\%)", re.sub(r"\\n[A-Za-z]+", "", re.sub(NOT_NUMBERS, "", s))))
        assert bare <= set(ALLOWED), f"{os.path.basename(f)}: untraced literal numbers {sorted(bare - set(ALLOWED))}"
