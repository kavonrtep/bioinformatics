#!/usr/bin/env python3
"""Draw an IQ-TREE .treefile as a rooted phylogram - used to make the solution pictures
in docs/img/ (hiv_tree.png, hiv_origin.png).

The students look at these trees in Dendroscope; this script only regenerates the pictures
for the exercise texts, so that they show the current IQ-TREE results (SH-aLRT support in
percent, 0-100) instead of the older PhyML trees (aLRT, 0-1).

Needs python3 with matplotlib. Example:

    python3 scripts/plot_iqtree_solution.py tree.treefile out.png \
        --outgroup isolate_ELI --color 'Dentist=#AA0000' --color 'Patient=#00AA00'

Support values are carried by SPLIT, not by node, so they stay on the correct branch after
the tree is rerooted on the outgroup.
"""
import argparse
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# --------------------------------------------------------------------- tree
class Node:
    def __init__(self, name="", length=0.0, children=None, label=None):
        self.name, self.length, self.label = name, length, label
        self.children = children or []
        self.parent = None
        for c in self.children:
            c.parent = self

    @property
    def is_leaf(self):
        return not self.children

    def walk(self):
        yield self
        for c in self.children:
            yield from c.walk()

    def leaves(self):
        return [v for v in self.walk() if v.is_leaf]

    def leaf_names(self):
        return [v.name for v in self.leaves()]


def parse_newick(text):
    """Newick with branch lengths and internal labels (support, possibly 'aLRT/bootstrap')."""
    tokens = re.findall(r"[(),;]|[^(),;:]+|:[^(),;]+", text.strip())
    pos = 0

    def node():
        nonlocal pos
        children = []
        if tokens[pos] == "(":
            pos += 1
            while True:
                children.append(node())
                if tokens[pos] == ",":
                    pos += 1
                    continue
                assert tokens[pos] == ")", f"expected ) at {tokens[pos]!r}"
                pos += 1
                break
        name = ""
        if pos < len(tokens) and tokens[pos] not in "(),;:" and not tokens[pos].startswith(":"):
            name, pos = tokens[pos].strip(), pos + 1
        length = 0.0
        if pos < len(tokens) and tokens[pos].startswith(":"):
            length, pos = float(tokens[pos][1:]), pos + 1
        if children:
            return Node("", length, children, label=name or None)
        return Node(name, length)

    t = node()
    assert tokens[pos] == ";", "newick must end with ;"
    return t


def reroot(t, outgroup):
    """New tree rooted in the middle of the branch above the outgroup clade."""
    names = set(outgroup)
    target = next((v for v in t.walk() if set(v.leaf_names()) == names), None)
    assert target is not None and target is not t, f"{outgroup} is not a clade of the tree"

    def rebuild(v, came_from):
        """Copy of v seen from `came_from` (its new parent in the rerooted tree)."""
        kids = [c for c in v.children if c is not came_from]
        if v.parent is not None and v.parent is not came_from:
            kids.append(v.parent)
        new = []
        for c in kids:
            if c is v.parent:                       # walking upwards: the parent's branch
                new.append(rebuild(c, v))
                new[-1].length = v.length
                new[-1].label = v.label
            else:
                n = rebuild(c, v)
                n.length, n.label = c.length, c.label
                new.append(n)
        return Node(v.name, 0.0, new, label=v.label if v.children else None)

    half = target.length / 2
    a = rebuild(target, target.parent)
    a.length, a.label = half, target.label
    b = rebuild(target.parent, target)
    b.length, b.label = half, None
    return Node("", 0.0, [b, a])


def splits(t):
    """{frozenset of one side of a split: support} for every internal branch."""
    names = frozenset(t.leaf_names())
    ref = min(names)

    def key(v):
        s = frozenset(v.leaf_names())
        return names - s if ref in s else s

    out = {}
    for v in t.walk():
        if v.children and v is not t and v.label not in (None, ""):
            out[key(v)] = float(str(v.label).split("/")[0])
    return out, names, ref


def ladderize(t):
    for v in t.walk():
        v.children.sort(key=lambda c: (-len(c.leaves()), c.leaf_names()))
    return t


# --------------------------------------------------------------------- drawing
def draw(t, out, colors, title=None, support_min=0.0, width=16.0, tip_pt=8.0,
         sup_pt=6.5, scale_label="0.05"):
    tips = t.leaves()
    n = len(tips)
    height = max(4.0, 0.17 * n + 1.1)
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")

    depth = {}
    for v in t.walk():
        depth[v] = (depth[v.parent] + v.length) if v.parent is not None else 0.0
    ypos, step = {}, 1.0
    for i, lf in enumerate(tips):
        ypos[lf] = n - i
    for v in reversed(list(t.walk())):
        if v.children:
            ypos[v] = sum(ypos[c] for c in v.children) / len(v.children)

    xmax = max(depth.values())
    ax.set_xlim(-0.02 * xmax, xmax * 1.52)
    ax.set_ylim(-1.5, n + 2.5)
    for v in t.walk():
        if v.parent is not None:
            ax.plot([depth[v.parent], depth[v]], [ypos[v], ypos[v]], color="#333333", lw=0.9,
                    solid_capstyle="round", zorder=2)
        if v.children:
            ys = [ypos[c] for c in v.children]
            ax.plot([depth[v]] * 2, [min(ys), max(ys)], color="#333333", lw=0.9, zorder=2)

    def color_of(name):
        for pat, col in colors:
            if re.search(pat, name):
                return col
        return "#222222"

    for lf in tips:
        ax.text(depth[lf] + 0.006 * xmax, ypos[lf], " " + lf.name, va="center", ha="left",
                fontsize=tip_pt, color=color_of(lf.name))
    placed = []                      # keep the numbers off each other on short branches
    for v in t.walk():
        if not (v.children and v is not t and v.label is not None and v.label >= support_min):
            continue
        x = depth[v]
        if v.length < 0.02 * xmax and v.parent is not None:
            x = depth[v.parent]
        if any(abs(x - px) < 0.02 * xmax and abs(ypos[v] - py) < 0.7 for px, py in placed):
            continue
        placed.append((x, ypos[v]))
        ax.text(x - 0.004 * xmax, ypos[v] + 0.12, f"{v.label:.0f}", va="bottom",
                ha="right", fontsize=sup_pt, color="#555555")

    bar = float(scale_label)
    ax.plot([0, bar], [-0.9, -0.9], color="#555555", lw=1.4)
    ax.text(bar + 0.01 * xmax, -0.9, f" {scale_label} substitutions per site", va="center",
            fontsize=sup_pt + 1, color="#555555")
    if title:
        ax.text(0, n + 1.8, title, fontsize=tip_pt + 2, fontweight="bold", color="#222222")
    fig.savefig(out, dpi=150, facecolor="white")
    print(f"{out}: {n} tips")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("treefile")
    ap.add_argument("png")
    ap.add_argument("--outgroup", action="append", required=True,
                    help="leaf name of the outgroup (repeat for a clade)")
    ap.add_argument("--color", action="append", default=[],
                    help="REGEX=#RRGGBB for the tip labels, first match wins")
    ap.add_argument("--title")
    ap.add_argument("--support-min", type=float, default=0.0)
    ap.add_argument("--width", type=float, default=16.0)
    ap.add_argument("--tip-pt", type=float, default=8.0)
    ap.add_argument("--scale", default="0.05")
    a = ap.parse_args()

    t = parse_newick(open(a.treefile).read())
    sup, names, ref = splits(t)
    r = ladderize(reroot(t, a.outgroup))
    for v in r.walk():
        v.label = None
        if v.children and v is not r:
            s = frozenset(v.leaf_names())
            v.label = sup.get(names - s if ref in s else s)
    for c in r.children:                     # the two root branches are the same split
        if set(c.leaf_names()) == set(a.outgroup):
            c.label = None
    colors = [tuple(c.split("=", 1)) for c in a.color]
    draw(r, a.png, colors, a.title, a.support_min, a.width, a.tip_pt, scale_label=a.scale)


if __name__ == "__main__":
    main()
