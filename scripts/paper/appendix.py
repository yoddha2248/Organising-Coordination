"""Generate the RA paper's appendix tables from the repository (D106): the seal table (Appendix A) and the gate table
(Appendix C: every gate in scope, its sealed criterion, seal and verdict). Nothing in these tables is typed by hand."""
from __future__ import annotations

import glob
import os
import re

import importlib.util

import yaml

from common import ROOT, gate_criteria, load, seal_list

_RX = os.path.join(ROOT, "scripts/release/ra_export.py")  # in the repository only; the export's criteria are already public
if os.path.exists(_RX):
    _spec = importlib.util.spec_from_file_location("ra_export", _RX)
    _rx = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_rx)
    RENAMES = _rx.RENAMES  # one source for public names; Appendix F lists each internal name a sealed file keeps
else:
    RENAMES = []

SCOPE = r"^(G1|G1r|G2|G2c|G2cF|G2e|G2eF|G4[a-z]*|X\d+F?|Y\d|Z\d|M\d|V|BX\d+[a-c]?|BF\d[a-b]|PL9[ab]|PL12[ab])\.json$"  # = ra_export GATES
SEALS = ["S1"] + [f"S{i}" for i in range(9, 30)]


def public(s):
    for a, b in RENAMES:
        s = re.sub(a, b, s)
    return s


def tex(s):
    s = public(str(s))
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#"), ("$", r"\$")):
        s = s.replace(a, b)
    for a, b in (("≥", r"$\geq$"), ("≤", r"$\leq$"), ("×", r"$\times$"), ("−", "-"), ("–", "--"), ("—", "---"), ("α", r"$\alpha$"), ("σ", r"$\sigma$"),
                 ("Δ", r"$\Delta$"), ("λ", r"$\lambda$"), ("κ", r"$\kappa$"), ("ρ", r"$\rho$"), ("γ", r"$\gamma$"), ("β", r"$\beta$"), ("Ω", r"$\Omega$"),
                 ("χ", r"$\chi$"), ("τ", r"$\tau$"), ("ℓ", r"$\ell$"), ("½", "1/2"), ("·", r"$\cdot$"), ("⟨", r"$\langle$"), ("⟩", r"$\rangle$"), ("²", r"$^2$"),
                 ("₀", r"$_0$"), ("₂", r"$_2$"), ("→", r"$\to$"), ("±", r"$\pm$"), ("≈", r"$\approx$"), ("π", r"$\pi$"), ("φ", r"$\phi$"), ("θ", r"$\theta$"),
                 ("ψ", r"$\psi$"), ("δ", r"$\delta$"), ("ś", r"\'{s}"), ("ω", r"$\omega$"), ("η", r"$\eta$"), ("μ", r"$\mu$"), ("Ψ", r"$\Psi$"), ("∝", r"$\propto$"), ("′", "'"), ("“", "``"), ("”", "''"), ("’", "'")):
        s = s.replace(a, b)
    for a, b in (("<", r"$<$"), (">", r"$>$"), ("|", r"$|$")):  # OT1 text fonts have no glyphs for these
        s = s.replace(a, b)
    return s


def find(d, key):
    """Every value stored under `key` anywhere in a protocol, in file order."""
    out = []
    if isinstance(d, dict):
        for k, v in d.items():
            if k == key:
                out.append(v)
            out += find(v, key)
    elif isinstance(d, list):
        for v in d:
            out += find(v, key)
    return out


def seed_ranges(d):
    """Seed ranges as (lo, hi). An integer n means seeds 0..n-1 (the runners iterate range(n))."""
    return [(0, v - 1) if isinstance(v, int) else (v[0], v[1]) for v in find(d, "seeds")]


def fmt_set(vals):
    flat = []
    for v in vals:
        for x in (v if isinstance(v, list) else [v]):
            if isinstance(x, float) and x.is_integer():
                x = int(x)
            if not isinstance(x, dict) and x not in flat:
                flat.append(x)
    return ", ".join(str(x) for x in flat) if flat else "--"


def protocols(rm):
    """(seal id, protocol path, parsed protocol) for every protocol file of a seal in scope."""
    out = []
    for s in rm["seals"]:
        if s["id"] in SEALS:
            for f in s["files"]:
                if os.path.basename(f).startswith("protocol_") and f.endswith(".yaml"):
                    out.append((s["id"], f, yaml.safe_load(open(os.path.join(ROOT, f), encoding="utf-8"))))
    return out


def params_table(ps):
    rows = [r"\begin{longtable}{@{}lllp{0.22\linewidth}lll@{}}\toprule Seal & Protocol & Team sizes $N$ & Seeds & Step & Length & Draws \\\midrule\endhead"]
    for sid, f, d in ps:
        n = find(d, "N") + find(d, "n"); dt = find(d, "dt"); tu = find(d, "run_tu"); rd = find(d, "rounds"); dr = find(d, "draws")
        seeds = "; ".join(f"{a}--{b}" for a, b in seed_ranges(d)) or "--"
        length = (fmt_set(tu) + " tu") if tu else ((fmt_set(rd) + " rounds") if rd else "--")
        rows.append(f"{sid} & {tex(os.path.basename(f))} & {tex(fmt_set(n))} & {seeds} & {fmt_set(dt) if dt else ('round' if rd else '--')} & {tex(length)} & {fmt_set(dr)} \\\\")
    rows.append(r"\bottomrule\end{longtable}")
    return "\n".join(rows)


def overlaps(ps):
    """Pairs of different protocols whose seed ranges intersect (seed values reused in another study)."""
    out = []
    for i, (s1, f1, d1) in enumerate(ps):
        for s2, f2, d2 in ps[i + 1:]:
            if s1 == s2:
                continue
            for a, b in seed_ranges(d1):
                for c, e in seed_ranges(d2):
                    lo, hi = max(a, c), min(b, e)
                    if lo <= hi:
                        out.append((s1, os.path.basename(f1), s2, os.path.basename(f2), lo, hi))
    merged = {}
    for s1, b1, s2, b2, lo, hi in out:  # one entry per pair of protocols: the widest shared range
        k = (s1, b1, s2, b2); merged[k] = (min(lo, merged.get(k, (lo, hi))[0]), max(hi, merged.get(k, (lo, hi))[1]))
    return [k + v for k, v in merged.items()]


def arms_table(ps):
    """Arm codes of the coordinator studies, as sealed (CE1 = S15: one family member each; CE2 = S16: body-and-reflection arms)."""
    by = {sid: d for sid, f, d in ps}
    ce1 = by["S15"]["arms"]; ce2, body = by["S16"]["arms"], by["S16"]["body"]
    v = lambda x: "--" if x is None else tex(x)
    rows = [r"\begin{tabular}{@{}llllll@{}}\toprule \multicolumn{6}{@{}l}{CE1 (S15): members of the family, eq.~(\ref{eq:centre})}\\ Arm & Sensing & Period (tu) & $K_P$ & $K_I$ & $\ell$ \\\midrule"]
    for k, a in ce1.items():
        rows.append(f"{k} & {a['sensing']} & {v(a['obs_tu'])} & {v(a['K_P'])} & {v(a['K_I'])} & {v(a['leak'])} \\\\")
    rows.append(r"\midrule \multicolumn{6}{@{}l}{CE2 (S16): body-and-reflection arms}\\ Arm & Member & Anchor pull $\gamma$ & Body friction & Body & \\\midrule")
    for k, a in ce2.items():
        rows.append(f"{k} & {tex(a.get('member', '--'))} & {v(a.get('gamma'))} & {'--' if a.get('body') == 'none' else v(a.get('beta_c', body['beta_c']))} & {tex(a.get('body', 'mass ' + str(body['M'])))} & \\\\")
    rows.append(r"\bottomrule\end{tabular}")
    return "\n".join(rows)


def main():
    rm = {"seals": seal_list()}
    rows = [r"\begin{longtable}{@{}llp{0.52\linewidth}l@{}}\toprule Seal & Date & Protocol files & Digest (first 12) \\\midrule\endhead"]
    for s in rm["seals"]:
        if s["id"] in SEALS:
            rows.append(f"{s['id']} & {s['date']} & {tex(', '.join(os.path.basename(x) for x in s['files']))} & \\texttt{{{s['digest'][:12]}}} \\\\")
    rows.append(r"\bottomrule\end{longtable}")
    open(os.path.join(ROOT, "docs/papers/ra/appendix_seals.tex"), "w", encoding="utf-8", newline="\n").write("% generated by scripts/paper/appendix.py\n" + "\n".join(rows) + "\n")
    cr = gate_criteria(); gs = sorted(os.path.basename(f)[:-5] for f in glob.glob(os.path.join(ROOT, "results/gates/*.json")) if re.match(SCOPE, os.path.basename(f)))
    rows = [r"\begin{longtable}{@{}lp{0.66\linewidth}ll@{}}\toprule Gate & Sealed criterion & Seal & Verdict \\\midrule\endhead"]
    for g in gs:
        c, lock = cr.get(g, ("", "")); v = load(f"results/gates/{g}.json")["pass"]
        rows.append(f"{g} & {tex(c)} & {tex(lock)} & {'pass' if v else '\\textbf{fail}'} \\\\")
    rows.append(r"\bottomrule\end{longtable}")
    open(os.path.join(ROOT, "docs/papers/ra/appendix_gates.tex"), "w", encoding="utf-8", newline="\n").write("% generated by scripts/paper/appendix.py\n" + "\n".join(rows) + "\n")
    ps = protocols(rm)
    open(os.path.join(ROOT, "docs/papers/ra/appendix_arms.tex"), "w", encoding="utf-8", newline="\n").write("% generated by scripts/paper/appendix.py\n" + arms_table(ps) + "\n")
    open(os.path.join(ROOT, "docs/papers/ra/appendix_params.tex"), "w", encoding="utf-8", newline="\n").write("% generated by scripts/paper/appendix.py\n" + params_table(ps) + "\n")
    ov = overlaps(ps)
    items = "; ".join(f"{a} ({tex(b)}) and {c} ({tex(d)}) share seeds {lo}--{hi}" for a, b, c, d, lo, hi in ov)
    open(os.path.join(ROOT, "docs/papers/ra/appendix_overlaps.tex"), "w", encoding="utf-8", newline="\n").write("% generated by scripts/paper/appendix.py\n" + (items or "none") + "\n")
    print(f"appendix: {len(ps)} protocols, {len(ov)} seed overlaps")
    print(f"appendix: {len([s for s in rm['seals'] if s['id'] in SEALS])} seals, {len(gs)} gates")


if __name__ == "__main__":
    main()
