#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
06_allocate_animals.py  --  Direction 01, in-vivo allocation table (deterministic).

Allocation rules (fixed before any animal is ordered):
  * Randomisation unit = CAGE, not animal. Cage effects (microbiome, position,
    handling) are large; leaving them unbalanced is a classic way to manufacture
    a "surgery effect".
  * Within each cage, arms are assigned so that no cage repeats an arm whenever
    the cage can hold all arms (complete block); otherwise a greedy balance rule
    keeps arm counts within +/-1 globally.
  * Surgery day and within-day order are randomised separately, so time-of-day
    and order effects do not load onto an arm.
  * Stage V1 (pilot) exists only to estimate sigma_bio / sigma_cell / ICC. It is
    never used for hypothesis testing.

Outputs (all deterministic, seed from config):
  results/invivo_allocation_V1_pilot.tsv
  results/invivo_allocation_V2_main.tsv
  results/invivo_allocation_V3_extension.tsv
  results/invivo_allocation_V4_behaviour.tsv
  results/invivo_cage_cards.tsv          (printable; no fasting info -> analyst blind)
  results/invivo_allocation_summary.json

Run: python pipeline/06_allocate_animals.py config/direction01_config.yaml
"""
from __future__ import annotations

import json
import string
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent

FASTING = [0, 6, 12, 16]
SURGERY = [("sham", 0), ("lap30", 30), ("lap90", 90)]


def cells_for(stage: str) -> list[tuple[int, str, int]]:
    """Return list of (fasting_h, surgery_label, surgery_min) for a stage."""
    if stage in ("V1_pilot", "V2_main", "V4_behaviour"):
        return [(f, s[0], s[1]) for f in (0, 16) for s in SURGERY if s[0] in ("sham", "lap90")]
    if stage == "V3_extension":
        core = {(0, "sham"), (0, "lap90"), (16, "sham"), (16, "lap90")}
        out = []
        for f in (6, 12):
            for s in SURGERY:
                out.append((f, s[0], s[1]))
        for f in (0, 16):
            out.append((f, "lap30", 30))
        assert len(out) == 8 and not (set((c[0], c[1]) for c in out) & core)
        return out
    raise ValueError(stage)


def code_for(rng: np.random.Generator, used: set[str]) -> str:
    while True:
        c = "".join(rng.choice(list(string.ascii_uppercase), size=3)) + f"{rng.integers(0, 100):02d}"
        if c not in used:
            used.add(c)
            return c


def allocate(stage: str, n_per_cell: int, cage_size: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    cells = cells_for(stage)
    pool: list[tuple[int, str, int]] = []
    for c in cells:
        pool.extend([c] * n_per_cell)
    # remaining count per cell drives the greedy balance
    remaining = {c: n_per_cell for c in cells}
    order = rng.permutation(len(pool))
    pool = [pool[i] for i in order]

    n_cages = int(np.ceil(len(pool) / cage_size))
    cages: list[list[tuple[int, str, int]]] = [[] for _ in range(n_cages)]
    # animals are dealt to cages in a shuffled order; within a cage prefer cells
    # with the largest remaining count that are not already present in that cage
    for idx, _ in enumerate(pool):
        cage = idx % n_cages
        present = {(a, b) for a, b, _ in cages[cage]}
        candidates = [c for c in cells if remaining[c] > 0 and (c[0], c[1]) not in present]
        if not candidates:
            candidates = [c for c in cells if remaining[c] > 0]
        best = max(remaining[c] for c in candidates)
        cand = [c for c in candidates if remaining[c] == best]
        pick = cand[int(rng.integers(0, len(cand)))]
        cages[cage].append(pick)
        remaining[pick] -= 1

    rows = []
    used_codes: set[str] = set()
    for ci, cage in enumerate(cages, start=1):
        for f, s, smin in cage:
            rows.append(
                dict(
                    animal_id=f"{stage.split('_')[0]}-{len(rows) + 1:03d}",
                    stage=stage,
                    cage=f"C{ci:02d}",
                    fasting_h=f,
                    surgery=s,
                    surgery_min=smin,
                    weight_g="",
                    ear_tag="",
                    blinding_code=code_for(rng, used_codes),
                )
            )
    df = pd.DataFrame(rows)

    # surgery day: balanced within arm
    n_days = max(2, int(np.ceil(len(df) / 8)))
    df["surgery_day"] = 1
    for arm, g in df.groupby(["fasting_h", "surgery"], sort=True):
        idx = g.index.to_numpy()
        days = np.arange(len(idx)) % n_days + 1
        rng.shuffle(days)
        df.loc[idx, "surgery_day"] = days
    # within-day order
    df["surgery_order"] = 0
    for d, g in df.groupby("surgery_day"):
        idx = g.index.to_numpy()
        order = rng.permutation(len(idx)) + 1
        df.loc[idx, "surgery_order"] = order
    df["sacrifice_h"] = 24
    df = df.sort_values(["cage", "animal_id"]).reset_index(drop=True)
    return df


def main(cfg_path: str) -> None:
    cfg = yaml.safe_load(Path(cfg_path).read_text(encoding="utf-8"))
    plan = cfg["in_vivo_plan"]
    cage_size = int(plan["cage_size"])
    seed = int(plan["seed"])

    summary = {"cage_size": cage_size, "seed": seed, "stages": {}}
    cards = []
    for stage, spec in plan["stages"].items():
        n = int(spec["n_per_cell"])
        df = allocate(stage, n, cage_size, seed)
        out = ROOT / "results" / f"invivo_allocation_{stage}.tsv"
        df.to_csv(out, sep="\t", index=False)

        arm_counts = df.groupby(["fasting_h", "surgery"]).size().reset_index(name="n")
        cage_arm = df.groupby(["cage", "fasting_h", "surgery"]).size().unstack(fill_value=0)
        summary["stages"][stage] = dict(
            n_animals=int(len(df)),
            n_animals_expected=int(len(cells_for(stage)) * n),
            n_cells=int(len(cells_for(stage))),
            n_per_cell=int(n),
            n_cages=int(df.cage.nunique()),
            min_per_cell=int(arm_counts.n.min()),
            max_per_cell=int(arm_counts.n.max()),
            days=int(df.surgery_day.nunique()),
            cage_size_used=sorted(df.groupby("cage").size().unique().tolist()),
            balanced=(int(arm_counts.n.min()) == int(arm_counts.n.max()) == n),
        )
        cards.append(df[["stage", "cage", "animal_id", "blinding_code", "surgery", "surgery_min", "surgery_day", "surgery_order", "sacrifice_h"]])

    card = pd.concat(cards, ignore_index=True).sort_values(["stage", "cage", "surgery_day", "surgery_order"])
    card.to_csv(ROOT / "results" / "invivo_cage_cards.tsv", sep="\t", index=False)

    totals = {k: v["n_animals"] for k, v in summary["stages"].items()}
    summary["totals"] = dict(
        stage_totals=totals,
        base=totals["V1_pilot"] + totals["V2_main"],
        maximum=sum(totals.values()),
        conditional_stages=[k for k, v in plan["stages"].items() if "conditional" in v],
    )
    summary["note"] = (
        "Animal IDs and blinding codes are deterministic given the seed. Weights and ear tags are "
        "left blank on purpose: they must be entered after arrival, before the first surgery day."
    )
    (ROOT / "results" / "invivo_allocation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary["stages"], indent=2, ensure_ascii=False))
    print(json.dumps(summary["totals"], indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "config/direction01_config.yaml")
