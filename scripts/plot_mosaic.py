#!/usr/bin/env python3
"""Draw a mosaic haplotype from `minorcall reconstruct` against the haplotypes it copies (SVG).

The `mosaic` column, such as `H1/H3:1132-1332`, says that a mosaic copies H1 up to position 1132
and H3 from 1332; the switch falls somewhere between those two called positions. The figure has a
row for each haplotype it copies and one for the mosaic, with a tick at each site where they
differ: above the row's line if that haplotype has the alternate allele (ALT in the VCF), below it
if it has the reference allele. The mosaic's ticks take the colour of the haplotype whose allele it
has, and a ring marks a site where that is not the haplotype it copies there. Below, a bar shows
the stretch copied from each, with the switch intervals in grey. Hover over a tick for the alleles.
Past three parents, some colours are hard to tell apart for colour-blind readers; the rows and
labels still name each one.

Use the table with mosaics marked (haplotypes.tsv), not the split one.

Usage: plot_mosaic.py haplotypes.tsv H15 [--block 1] [-o H15.svg]

Standard library only. Open the SVG in a browser, or insert it in a document or slide.
"""
import argparse
import csv
import sys
from html import escape

# Light and dark steps. The parents take the categorical slots in this order; the first three stay
# distinct for colour-blind readers (validated, all pairs), and no fourth does. Light colours are
# written as attributes, which any SVG reader draws; a browser in dark mode swaps them through the
# classes.
PARENT_COLOURS = [
    ("#257de0", "#338ced"),  # blue
    ("#f47230", "#e76624"),  # orange
    ("#00b894", "#00a888"),  # aqua
    ("#f2a600", "#d28e05"),  # yellow
    ("#ee7fac", "#e24d8b"),  # magenta
    ("#008a17", "#0aac23"),  # green
    ("#6a4ce2", "#9887ef"),  # violet
    ("#ec4647", "#eb6263"),  # red
]
DISTINCT = 3
COLOURS = {f"p{k}": c for k, c in enumerate(PARENT_COLOURS)} | {
    "neither": ("#8c8c8c", "#8c8c8c"),
    "switch": ("#bdbdbd", "#5a5a5a"),
    "text": ("#191919", "#efefef"),
    "muted": ("#666666", "#9c9c9c"),
    "rule": ("#d9d9d9", "#3a3a3a"),
    "surface": ("#ffffff", "#191919"),
}
TICK = 13


def load(path, name, block):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or "mosaic" not in rows[0]:
        sys.exit(f"{path}: not a haplotype table from `minorcall reconstruct`")
    matches = [r for r in rows if r["haplotype"] == name and (block is None or r["block"] == block)]
    if not matches:
        sys.exit(f"{name} is not in {path}" + (f" (block {block})" if block else ""))
    if len(matches) > 1:
        blocks = ", ".join(r["block"] for r in matches)
        sys.exit(f"{name} is in several phase blocks ({blocks}): choose one with --block")
    row = matches[0]
    if row["mosaic"] == ".":
        if any(r["absorbed"] != "." for r in rows):
            sys.exit(f"{path} is a split table, which has no mosaics: use the one with mosaics marked")
        sys.exit(f"{name} is not a mosaic (its mosaic column is '.')")
    same_block = {r["haplotype"]: r for r in rows if r["block"] == row["block"]}
    return row, same_block


def parse_label(label):
    """`H1/H2/H1:2272-2278,6364-6412` -> (['H1', 'H2', 'H1'], [(2272, 2278), (6364, 6412)])."""
    names, at = label.split(":")
    switches = [tuple(int(p) for p in s.split("-")) for s in at.split(",")]
    return names.split("/"), switches


def nice_ticks(lo, hi, count=6):
    span = max(1, hi - lo)
    step = 10 ** (len(str(max(1, span // count))) - 1)
    for mult in (1, 2, 5, 10):
        if span / (step * mult) <= count:
            step *= mult
            break
    first = -(-lo // step) * step
    return list(range(first, hi + 1, step))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("table", help="haplotype table from `minorcall reconstruct` (mosaics marked)")
    ap.add_argument("haplotype", help="the mosaic to draw, e.g. H15")
    ap.add_argument("--block", help="phase block, when the name is in several")
    ap.add_argument("-o", "--output", help="SVG path [default: HAPLOTYPE.svg]")
    args = ap.parse_args()

    row, block = load(args.table, args.haplotype, args.block)
    copies, switches = parse_label(row["mosaic"])
    parents = list(dict.fromkeys(copies))
    if len(parents) > DISTINCT:
        print(f"note: {args.haplotype} copies {len(parents)} haplotypes; past {DISTINCT}, some colours are hard "
              "to tell apart for colour-blind readers (the rows and the 'copied from' labels name each one)",
              file=sys.stderr)
    missing = [p for p in parents if p not in block]
    if missing:
        sys.exit(f"{', '.join(missing)} not in phase block {row['block']}")
    # Past the eight slots, the rest are grey; the rows and labels still name them.
    colour = {p: f"p{k}" if k < len(PARENT_COLOURS) else "neither" for k, p in enumerate(parents)}

    sites = row["sites"].split(",")
    pos = [int(s.split(":")[0]) for s in sites]
    mosaic = row["pattern"]
    pattern = {p: block[p]["pattern"] for p in parents}

    def allele(i, bits):
        ref, alt = sites[i].split(":")[1].split(">")
        return alt if bits[i] == "1" else ref

    def copied(i):
        """The haplotype the mosaic copies at site i."""
        return copies[sum(1 for a, _ in switches if pos[i] > a)]

    # Sites where the haplotypes it copies differ, or where the mosaic differs from the one it
    # copies there: the colour of its tick, and whether it differs from the one it copies.
    shown = []
    for i in range(len(sites)):
        differ = len({pattern[p][i] for p in parents}) > 1
        own = copied(i)
        if mosaic[i] == pattern[own][i]:
            if differ:
                shown.append((i, colour[own], False))
            continue
        other = next((p for p in parents if pattern[p][i] == mosaic[i]), None)
        shown.append((i, colour[other] if other else "neither", True))

    first, last = int(row["first_pos"]), int(row["last_pos"])
    width, left, right = 960, 150, 44
    plot = width - left - right
    x = lambda p: left + (p - first) / max(1, last - first) * plot
    freq = lambda r: f"{float(r['frequency']) * 100:.1f}%"
    # The legend takes a second line when the parents' colours leave no room on the first.
    legend_wrap = 20 + 92 * len(parents) + 610 > width - 20
    top = 122 + (22 if legend_wrap else 0)
    row_y = {p: top + 46 * k for k, p in enumerate(parents)}
    mosaic_y = top + 46 * len(parents) + 10
    band_y = mosaic_y + 38
    axis_y = band_y + 46
    height = axis_y + 40

    out = []
    w = out.append

    def filled(key):
        return f'class="f-{key}" fill="{COLOURS[key][0]}"'

    def stroked(key, width=1.0):
        return f'class="s-{key}" stroke="{COLOURS[key][0]}" stroke-width="{width}" fill="none"'

    def text(tx, ty, body, size=12, key="text", anchor="start", bold=False):
        weight = ' font-weight="600"' if bold else ""
        w(f'<text x="{tx:.1f}" y="{ty:.1f}" font-size="{size}" text-anchor="{anchor}"{weight} {filled(key)}>{escape(body)}</text>')

    def tick(px, y, alt, key):
        """Up from the line for the alternate allele, down for the reference allele."""
        w(f'<rect x="{px - 1:.1f}" y="{y - TICK if alt else y}" width="2" height="{TICK}" rx="1" {filled(key)}/>')

    def hover(px, y, tip):
        w(f'<rect x="{px - 5:.1f}" y="{y - TICK - 10}" width="10" height="{2 * TICK + 12}" fill="#000" fill-opacity="0"><title>{escape(tip)}</title></rect>')

    def track(y, label, sub_label):
        w(f'<line x1="{left}" x2="{left + plot}" y1="{y}" y2="{y}" {stroked("rule")}/>')
        text(left - 12, y - 3, label, 13, anchor="end", bold=True)
        text(left - 12, y + 11, sub_label, 11, "muted", anchor="end")
        text(left + plot + 6, y - 3, "ALT", 9, "muted")
        text(left + plot + 6, y + 10, "REF", 9, "muted")

    dark = "".join(f".f-{k}{{fill:{v[1]}}}.s-{k}{{stroke:{v[1]}}}" for k, v in COLOURS.items())
    w(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" font-family="system-ui, -apple-system, Segoe UI, Helvetica, Arial, sans-serif">')
    w(f"<style>@media (prefers-color-scheme: dark){{{dark}}}</style>")
    w(f'<rect width="{width}" height="{height}" {filled("surface")}/>')

    text(20, 30, f"{args.haplotype} ({freq(row)}) copies {' then '.join(copies)}", 17, bold=True)
    switch_text = ", ".join(f"{a:,} and {b:,}" for a, b in switches)
    sub = f"Phase block {row['block']}, {first:,}–{last:,} · switch between {switch_text}"
    odd = [pos[i] for i, _, differs in shown if differs]
    if odd:
        sub += f" · differs from the haplotype it copies at {', '.join(f'{p:,}' for p in odd)}"
    text(20, 52, sub, 13, "muted")

    # Legend: whose allele, which way the ticks point, and the ring.
    lx, ly = 20, 79
    for p in parents:
        w(f'<rect x="{lx}" y="{ly - 7}" width="4" height="14" rx="1" {filled(colour[p])}/>')
        text(lx + 10, ly + 5, f"{p}'s allele")
        lx += 92
    if legend_wrap:
        lx, ly = 20, ly + 22
    w(f'<line x1="{lx}" x2="{lx + 16}" y1="{ly}" y2="{ly}" {stroked("muted")}/>')
    w(f'<rect x="{lx + 3}" y="{ly - 8}" width="2" height="8" rx="1" {filled("muted")}/>')
    w(f'<rect x="{lx + 11}" y="{ly}" width="2" height="8" rx="1" {filled("muted")}/>')
    text(lx + 24, ly + 5, "up: alternate allele (ALT), down: reference allele (REF)")
    lx += 360
    w(f'<circle cx="{lx + 5}" cy="{ly}" r="4.5" {stroked("text", 1.5)}/>')
    text(lx + 15, ly + 5, "not the haplotype it copies there")

    for p in parents:
        y = row_y[p]
        track(y, p, freq(block[p]))
        for i, _, _ in shown:
            if len({pattern[q][i] for q in parents}) == 1:
                continue
            px = x(pos[i])
            tick(px, y, pattern[p][i] == "1", colour[p])
            hover(px, y, f"{pos[i]:,} {sites[i].split(':')[1]}: {p} has {allele(i, pattern[p])}")

    track(mosaic_y, args.haplotype, f"{freq(row)} mosaic")
    for i, key, differs in shown:
        px = x(pos[i])
        tick(px, mosaic_y, mosaic[i] == "1", key)
        if differs:
            ring_y = mosaic_y - TICK - 7 if mosaic[i] == "1" else mosaic_y + TICK + 7
            w(f'<circle cx="{px:.1f}" cy="{ring_y}" r="4.5" {stroked("text", 1.5)}/>')
        alleles = ", ".join(f"{q} {allele(i, pattern[q])}" for q in parents)
        hover(px, mosaic_y, f"{pos[i]:,} {sites[i].split(':')[1]}: {args.haplotype} has {allele(i, mosaic)} ({alleles})")

    # The stretch copied from each, with the switch intervals between them.
    edges = [first] + [v for s in switches for v in s] + [last]
    for k, p in enumerate(copies):
        a, b = edges[2 * k], edges[2 * k + 1]
        w(f'<rect x="{x(a):.1f}" y="{band_y}" width="{max(1.0, x(b) - x(a)):.1f}" height="8" rx="2" {filled(colour[p])}><title>{p}: {a:,} to {b:,}</title></rect>')
        if x(b) - x(a) > 24:
            label = f"from {p}" if x(b) - x(a) > 50 else p
            text((x(a) + x(b)) / 2, band_y + 22, label, 11, "muted", anchor="middle")
    for a, b in switches:
        w(f'<rect x="{x(a):.1f}" y="{band_y - 3}" width="{max(2.0, x(b) - x(a)):.1f}" height="14" {filled("switch")}><title>switch between {a:,} and {b:,}</title></rect>')
    text(left - 12, band_y + 8, "copied from", 11, "muted", anchor="end")

    w(f'<line x1="{left}" x2="{left + plot}" y1="{axis_y}" y2="{axis_y}" {stroked("muted")}/>')
    for t in nice_ticks(first, last):
        w(f'<line x1="{x(t):.1f}" x2="{x(t):.1f}" y1="{axis_y}" y2="{axis_y + 4}" {stroked("muted")}/>')
        text(x(t), axis_y + 17, f"{t:,}", 11, "muted", anchor="middle")
    text(left + plot, axis_y + 33, f"position on {row['contig']}", 11, "muted", anchor="end")
    w("</svg>")

    path = args.output or f"{args.haplotype}.svg"
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"wrote {path}: {len(shown)} sites", file=sys.stderr)


if __name__ == "__main__":
    main()
