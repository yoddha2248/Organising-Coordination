"""BX.6 (D88): imperfect channels between agents and their centre.

Reports (agent -> centre). Under any report spec, the centre reads a report table refreshed in rounds of `round_tu`
(Tier B agents report in rounds). Kinds:
  sampled   : round reports, nothing else wrong (the clean reference for the others)
  quantize  : phase rounded to `level` steps per cycle
  noise     : Gaussian error of sd `level` rad, fresh each round
  bias      : a fixed share `frac` of agents (drawn per seed) report phase + `level` rad, every round
  drop      : each agent's report is lost with probability `level` per round; the centre keeps its last report
  delay     : reports arrive `level` tu late (rounded to whole rounds)
Views (centre -> agent). Kind:
  async     : each agent refreshes its copy of the centre's phase at random times, mean interval `level` tu (Poisson,
              per step probability dt/level), and acts on the held copy in between.
  shared    : (BF.2, D96) the whole team refreshes together at random times, mean interval `level` tu (one Poisson clock
              per seed): the same mean age as async, with no spread between agents ("everyone reads the same late board").
spec None means the original, ideal channel (the models then take their unchanged code path).
"""
from __future__ import annotations

from collections import deque

import numpy as np

REPORT_KINDS = ("sampled", "quantize", "noise", "bias", "drop", "delay")
VIEW_KINDS = ("async", "shared")


class Reports:
    def __init__(self, spec, theta0, seeds, dt):
        self.kind = spec["kind"]; self.level = float(spec.get("level", 0.0))
        assert self.kind in REPORT_KINDS, self.kind
        self.round = max(int(round(spec.get("round_tu", 0.5) / dt)), 1)
        S, n = theta0.shape
        self.rngs = [np.random.default_rng(30_000_001 + 7907 * int(sd)) for sd in seeds]
        frac = float(spec.get("frac", 0.25))
        self.biased = np.zeros((S, n), bool)
        if self.kind == "bias":
            for j, g in enumerate(self.rngs):
                self.biased[j, g.choice(n, size=int(round(frac * n)), replace=False)] = True
        k = max(int(round(self.level / spec.get("round_tu", 0.5))), 0) if self.kind == "delay" else 0
        self.hist = deque([theta0.copy()] * (k + 1), maxlen=k + 1)
        self.table = theta0.copy()

    def _rand(self, fn):
        return np.stack([fn(g) for g in self.rngs])

    def step(self, s_, theta):
        """Call once per integration step (s_ = 0, 1, ...). Returns the report table (S, n) the centre acts on."""
        if (s_ + 1) % self.round:
            return self.table
        S, n = theta.shape
        self.hist.append(theta.copy())
        base = self.hist[0] if self.kind == "delay" else theta
        if self.kind == "quantize":
            q = 2 * np.pi / self.level
            new = np.round(base / q) * q
        elif self.kind == "noise":
            new = base + self.level * self._rand(lambda g: g.normal(size=n))
        elif self.kind == "bias":
            new = base + self.level * self.biased
        elif self.kind == "drop":
            lost = self._rand(lambda g: g.random(n)) < self.level
            new = np.where(lost, self.table, base)
        else:                                                   # sampled, delay
            new = base.copy()
        self.table = new
        return self.table


class Views:
    def __init__(self, spec, c0, seeds, dt):
        self.kind = spec["kind"]; self.level = float(spec["level"])
        assert self.kind in VIEW_KINDS, self.kind
        self.p = min(dt / self.level, 1.0)
        self.rngs = [np.random.default_rng(40_000_003 + 7919 * int(sd)) for sd in seeds]
        self.view = np.array(c0, float).copy()

    def step(self, c_now):
        """c_now (S, n): the centre's phase as each agent would see it now. Returns the held views (S, n)."""
        S, n = c_now.shape
        if self.kind == "shared":
            upd = np.stack([np.full(n, g.random() < self.p) for g in self.rngs])
        else:
            upd = np.stack([g.random(n) for g in self.rngs]) < self.p
        self.view = np.where(upd, c_now, self.view)
        return self.view
