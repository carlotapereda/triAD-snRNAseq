#!/usr/bin/env python3
# Purpose: pixel-trace (autotrace) the hippocampus drawing from the submitted Fig 1a so
#          fig1a_schematic.R can redraw it faithfully as vector art. For each color layer
#          (black ink, blue CA1, red CA3 + circles, green DG, cyan connector) a marching
#          squares pass extracts every closed contour of the ink; R fills them with the
#          even-odd rule, which reproduces the drawing stroke for stroke, holes included.
# Input:   scratchpad fig1_hi-1.png (pdftoppm -r 300 of Fig1.pdf), crop (1230,180)-(1530,420),
#          upscaled 4x; hippocampus occupies x < 0.75*W, above the caption (y < 600).
# Output:  results/figures/fig1a_hippocampus_trace.csv (element, part, order, x, y in [0,1],
#          y up)

import csv
import os
from PIL import Image

SCRATCH = "results/figures"  # holds fig1_hi-1.png: `pdftoppm -r 300 Fig1.pdf fig1_hi` of the submitted Fig. 1
ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

im = Image.open(f"{SCRATCH}/fig1_hi-1.png").convert("RGB").crop((1230, 180, 1530, 420))
im = im.resize((im.width * 4, im.height * 4), Image.LANCZOS)
W, H = im.size
px = im.load()
YLIM = 600
XLIM = int(W * 0.75)


def mask_of(pred, xmax=XLIM):
    m = set()
    for y in range(YLIM):
        for x in range(xmax):
            if pred(px[x, y]):
                m.add((x, y))
    return m


# marching squares: segments between edge midpoints of the 2x2 cell lattice
SEGS = {1: [("L", "T")], 2: [("T", "R")], 3: [("L", "R")], 4: [("R", "B")],
        5: [("L", "T"), ("R", "B")], 6: [("T", "B")], 7: [("L", "B")],
        8: [("L", "B")], 9: [("T", "B")], 10: [("T", "R"), ("L", "B")],
        11: [("R", "B")], 12: [("L", "R")], 13: [("T", "R")], 14: [("L", "T")]}

def edge_pt(e, i, j):
    return {"T": (i + 0.5, j), "B": (i + 0.5, j + 1),
            "L": (i, j + 0.5), "R": (i + 1, j + 0.5)}[e]

def contours(mask):
    adj = {}
    xs = [p[0] for p in mask]; ys = [p[1] for p in mask]
    for i in range(min(xs) - 1, max(xs) + 1):
        for j in range(min(ys) - 1, max(ys) + 1):
            case = ((1 if (i, j) in mask else 0) + (2 if (i + 1, j) in mask else 0) +
                    (4 if (i + 1, j + 1) in mask else 0) + (8 if (i, j + 1) in mask else 0))
            for e1, e2 in SEGS.get(case, []):
                a, b = edge_pt(e1, i, j), edge_pt(e2, i, j)
                adj.setdefault(a, []).append(b)
                adj.setdefault(b, []).append(a)
    out = []
    used = set()
    for start in adj:
        if start in used:
            continue
        path = [start]; used.add(start)
        cur = start; prev = None
        while True:
            nxts = [q for q in adj[cur] if q != prev and (q not in used or q == start)]
            if not nxts:
                break
            nxt = nxts[0]
            if nxt == start:
                break
            path.append(nxt); used.add(nxt)
            prev, cur = cur, nxt
        if len(path) > 30:
            out.append(path)
    out.sort(key=len, reverse=True)
    return out

layers = [
    ("black", mask_of(lambda p: max(p) < 140)),
    ("blue",  mask_of(lambda p: p[2] > p[0] + 12 and p[2] > p[1] + 8 and p[2] > 90
                      and max(p) >= 140)),
    ("red",   mask_of(lambda p: p[0] > p[1] + 25 and p[0] > p[2] + 18 and p[0] > 120)),
    ("green", mask_of(lambda p: p[1] > p[0] + 12 and p[1] > p[2] + 12 and p[1] > 90)),
    ("cyan",  mask_of(lambda p: p[1] > 140 and p[2] > 140 and p[0] < p[2] - 30,
                      xmax=int(W * 0.45))),
]

out = os.path.join(ROOT, "results", "figures", "fig1a_hippocampus_trace.csv")
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["element", "part", "order", "x", "y"])
    for name, mask in layers:
        cs = contours(mask)
        if name == "black":  # drop stray ink (arrow fragments caught by the crop)
            cs = [c for c in cs if len(c) >= 300]
        kept = 0
        for k, c in enumerate(cs):
            if kept >= 40:
                break
            c = c[::3]
            for i, (x, y) in enumerate(c):
                w.writerow([name, k, i, round(x / W, 4), round(1 - y / H, 4)])
            kept += 1
        print(name, "ink px:", len(mask), "contours kept:", kept,
              "sizes:", [len(c) for c in cs[:8]])
print("wrote", out)
