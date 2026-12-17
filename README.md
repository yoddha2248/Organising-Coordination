# Organising coordination: code, sealed protocols and results

This repository accompanies the working paper *Organising coordination: thresholds, coordinators and the clock in
minimal agent teams* (version 0.2). It holds the code, the sealed protocols, every result file and gate record the
paper cites, and the scripts that draw each figure and print each measured value.

## Layout
- `src/mct/`: the continuous-agent simulator.
- `scripts/`: one runner per study; each verifies its seal before it runs. `scripts/paper/` redraws the figures and
  regenerates the measured values, captions and appendix tables from the result files.
- `docs/prereg/`, `docs/gate_thresholds.yaml`: the sealed protocols, byte for byte as sealed.
- `docs/seals.yaml`, `docs/gates.yaml`: the seal list and the gate criteria.
- `results/`: result files; `results/gates/` holds one record per gate.
- `docs/papers/ra/`: the paper source.

## Seals
Each protocol was sealed before its first run: `docs/seals.yaml` gives, per seal, the sha256 over its files in order,
and every runner recomputes it and refuses to start if it differs. `.gitattributes` stops git from converting line
endings in the sealed files and results on checkout (Windows included), so the digests verify in any clone.

This public repository starts from a fresh history: it is a curated copy of the private working repository.
docs/seals.yaml lists, for each seal, the commit and date at which it was sealed in that working repository. Gate BX8,
which checks that the predictions for language-model agent teams (S23) were sealed before any agent data, was run there
and passed; its record is in results/gates/. The full working history can be shown on request.

## Running
```
pip install -r requirements.txt
PYTHONPATH=src python -m pytest -q tests
```
Reproduction is stated at two levels (paper, Appendix E): bit-identical on the reference platform (Linux x86-64,
Python 3.13), and on any other platform every test and verdict holds while chaotic long integrations differ at
round-off. In the working repository, 2 tests (bit-exact replays of a companion study, not part of this release) differ
in the last decimal digits on Windows, as that standard allows at level 2; the tests shipped here pass on Windows.

## Licences
Code is licensed under Apache-2.0 (`LICENSE`). Result files and the paper are licensed under CC BY 4.0
(`LICENSE-results`).
