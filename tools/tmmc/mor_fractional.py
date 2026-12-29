#!/usr/bin/env python3
"""Measure fractional-site occupancy and MC residence in the orthorhombic MOR setting.

Use on short, completed ParallelTMMC runs with TMMCTraceFractionalMolecule.
The regions are geometric diagnostics for the supplied MOR CIF orientation.
They do not change the simulation. NumPy is the only dependency.
"""
import argparse
import csv
import json
from pathlib import Path
import re

import numpy as np


RECORD = np.dtype([("n", "=u4"), ("bin", "=u4"), ("event", "=u4"), ("xyz", "=f4", 3)])
REGIONS = ("other", "channel", "pocket")
LENGTHS = np.array([18.256, 20.534, 7.542])


def locate(xyz, cells, radius):
    """Return region and physical site IDs, retaining the cell of each periodic image."""
    x, y, z = (xyz.astype(float) * cells).T
    # Channel axes at (0,0) and (1/2,1/2). Each has two neighbouring
    # pocket centres, displaced by +/-0.302 b, at z = 3/4 and 1/4.
    ix = np.rint(2*x).astype(int)
    shift = (ix % 2) * 0.5
    iy = np.rint(y - shift).astype(int)
    dx = (x - 0.5*ix) * LENGTHS[0]
    dy = y - shift - iy
    sign = np.where(dy >= 0, 1, -1)
    dz = z - (0.5 + sign*0.25)
    iz = np.rint(dz).astype(int)
    pocket = dx**2 + ((dy - sign*0.302)*LENGTHS[1])**2 + ((dz - iz)*LENGTHS[2])**2 <= radius**2
    channel = dx**2 + (dy*LENGTHS[1])**2 <= 3.0**2
    axis = 1 + (ix % (2*cells[0])) * cells[1] + iy % cells[1]
    cavity = (2*axis + (sign > 0)) * cells[2] + iz % cells[2]
    region = np.where(pocket, 2, np.where(channel, 1, 0))
    return region, np.where(pocket, -cavity, np.where(channel, axis, 0))


def durations(site, n, k, event, split_bin):
    """Observed stays in MC steps. Track truncation separately from spatial exits."""
    reset = event[1:] == 0
    boundary = n[1:] != n[:-1]
    change = reset | boundary | (site[1:] != site[:-1])
    if split_bin:
        change |= k[1:] != k[:-1]
    edges = np.r_[0, np.flatnonzero(change) + 1, len(n)]
    starts, ends = edges[:-1], edges[1:]
    # A reset and the final record have no outgoing MC move in the old segment.
    stop = np.r_[reset, True][ends - 1]
    lengths = ends - starts - stop
    keep = (site[starts] != 0) & (lengths > 0)
    truncated = np.r_[True, reset][starts] | stop
    carrier = np.r_[boundary & ~reset, False][ends - 1]
    return starts[keep], lengths[keep], truncated[keep], carrier[keep]


def describe(spans, mask):
    _, lengths, truncated, carrier = spans
    stays = lengths[mask]
    counts = dict(stays=len(stays), truncated=int(truncated[mask].sum()), ends_at_N_change=int(carrier[mask].sum()))
    if not len(stays):
        return dict(**counts, mean_steps=None, p95_steps=None, max_steps=None)
    return dict(**counts, mean_steps=float(stays.mean()),
                p95_steps=float(np.percentile(stays, 95)), max_steps=int(stays.max()))


def analyze(path, cells, grid, radius, steps):
    mapped = np.memmap(path, mode="r", dtype=RECORD)
    try:
        # An earlier segment can extend past a restart checkpoint. A reset
        # record after an accepted window swap consumes no production step.
        moves = np.flatnonzero(mapped["event"])
        if len(moves) < steps:
            raise ValueError(f"Missing production steps in {path}")
        trace = np.array(mapped[:moves[steps-1] + 1], copy=True)
        del moves
    finally:
        if getattr(mapped, "_mmap", None) is not None:
            mapped._mmap.close()
        del mapped
    n, k, event = trace["n"], trace["bin"], trace["event"]
    if event[0] != 0 or event.max() > 5 or k.max() >= len(grid):
        raise ValueError(f"Bad trace format or grid for {path}")
    region, site = locate(trace["xyz"], cells, radius)
    # A row after the initial state describes the END of a step. Count trial
    # probabilities against the starting state, including rejected proposals.
    action = event[1:]
    trial = action != 0
    same_n = n[1:] == n[:-1]
    changed = (site[1:] != site[:-1]) & same_n
    spans = durations(site, n, k, event, True)
    ids = ((n - n.min()) * len(grid) + k) * len(REGIONS) + region
    ids_at_starts = ids[spans[0]]
    size = int(ids.max()) + 1

    def count(mask):
        return np.bincount(ids[:-1][trial & mask], minlength=size)

    counts = dict(visits=count(True), reinsertion_trials=count((action == 2) | (action == 3)),
                  reinsertion_accepted=count(action == 3),
                  exchange_trials=count((action == 4) | (action == 5)), exchange_accepted=count(action == 5),
                  site_changes=count(changed), to_channel=count(changed & (region[1:] == 1)),
                  to_pocket=count(changed & (region[1:] == 2)), to_other=count(changed & (region[1:] == 0)),
                  via_exchange=count(changed & (action == 5)), via_reinsertion=count(changed & (action == 3)),
                  carrier_changes=count(~same_n), lambda_up=count(same_n & (k[1:] > k[:-1])),
                  lambda_down=count(same_n & (k[1:] < k[:-1])))
    rows = []
    for group in np.flatnonzero(counts["visits"]):
        state, reg = divmod(group, len(REGIONS))
        offset, b = divmod(state, len(grid))
        data = dict(N=int(offset+n.min()), bin=b, coupling=grid[b], region=REGIONS[reg])
        data.update({name: int(arr[group]) for name, arr in counts.items()})
        data.update(describe(spans, ids_at_starts == group))
        rows.append(data)

    spans = durations(site, n, k, event, False)
    starts = spans[0]
    residence = []
    for reg in (1, 2):
        for number in np.unique(n):
            sel = (region[starts] == reg) & (n[starts] == number)
            residence.append(dict(N=int(number), region=REGIONS[reg], **describe(spans, sel)))
    # Projection along c, resolved by lambda bin. Fractional coordinates
    # are folded into one unit cell only for the occupancy map.
    xy = ((trace["xyz"][:-1, :2] * cells[:2]) % 1 * 96).astype(int) % 96
    pixel = (k[:-1] * 96 + xy[:, 1]) * 96 + xy[:, 0]
    maps = np.bincount(pixel[trial], minlength=len(grid)*96*96).reshape((-1, 96, 96))
    return rows, residence, maps


def write_csv(path, rows):
    if not rows:
        raise ValueError(f"No rows to write for {path}")
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--radius", type=float, default=2.3, help="Pocket radius in angstroms")
    args = parser.parse_args()
    if not 0 < args.radius <= 3:
        parser.error("Choose a pocket radius in (0, 3] angstroms")
    args.out.mkdir(parents=True, exist_ok=True)
    states, residence = [], []
    for run in args.run:
        deck = json.loads((run / "simulation.json").read_text(encoding="utf-8"))
        config = deck["Systems"][0]
        if config["Name"] != "MOR" or config.get("NumberOfUnitCells") == "auto":
            parser.error("Expected the MOR framework with explicit replication counts")
        cells = np.array(config["NumberOfUnitCells"])
        out = json.loads((run / "output/output.parallel_tmmc.json").read_text(encoding="utf-8"))
        stats = out["output"]["tmmc"]
        grids = stats["lambdaGrids"]
        per_temp = out["initialization"]["logicalWalkers"] // len(grids)
        traces = sorted((run / "tmmc").glob("fractional_w*_from*.bin"))
        if not traces:
            parser.error(f"No fractional traces in {run}")
        ends = [w["cycles"] * out["initialization"]["numberOfStepsPerCycle"] for w in stats["productionTravel"]]
        segments = [(tuple(map(int, re.findall(r"\d+", path.stem))), path) for path in traces]
        for (walker, start), path in sorted(segments, reverse=True):
            steps = ends[walker] - start
            if steps <= 0:
                continue
            ends[walker] = start
            grid = grids[walker // per_temp]["grid"]
            info = dict(run=run.name, walker=walker, start=start, pocket_radius=args.radius)
            rows, spans, maps = analyze(path, cells, grid, args.radius, steps)
            states.extend(dict(**info, **row) for row in rows)
            residence.extend(dict(**info, **row) for row in spans)
            np.savez_compressed(args.out / f"{run.name}_{path.stem}.npz", visits=maps, coupling=grid)
    write_csv(args.out / "states.csv", states)
    write_csv(args.out / "residence.csv", residence)


if __name__ == "__main__":
    main()
