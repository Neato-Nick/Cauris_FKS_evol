#!/usr/bin/env python3
"""
Resolve non-seed polytomies in a Newick tree for RECUR compatibility.

RECUR requires a fully bifurcating tree (every non-root internal node has
exactly two children).  FastTree can produce polytomies when sequences are
identical.  This script iteratively splits any non-seed polytomy by grouping
its last two children into a new zero-length internal node until every
non-seed internal node is bifurcating.

The seed (root) node is deliberately left untouched: FastTree outputs unrooted
trees as a root trifurcation (seed with 3 children), which is a valid
representation of an unrooted tree and must not be resolved or RECUR's
bifurcation check fails.

Usage:
    python3 scripts/resolve_polytomies.py <input.nwk> <output.bifurcating.nwk>
"""

import argparse
import dendropy


def resolve_polytomies(input_path: str, output_path: str) -> None:
    t = dendropy.Tree.get(path=input_path, schema="newick")
    seed = t.seed_node

    changed = True
    steps = 0
    while changed:
        changed = False
        for nd in list(t.preorder_node_iter()):
            if nd is seed:
                continue
            children = nd.child_nodes()
            if len(children) > 2:
                c1, c2 = children[-1], children[-2]
                nd.remove_child(c1)
                nd.remove_child(c2)
                new_nd = dendropy.Node(edge_length=0.0)
                new_nd.add_child(c1)
                new_nd.add_child(c2)
                nd.add_child(new_nd)
                steps += 1
                changed = True
                break

    n_int = sum(1 for _ in t.internal_nodes())
    n_lv  = sum(1 for _ in t.leaf_nodes())
    status = "OK" if n_int == n_lv - 2 else "MISMATCH"
    print(f"resolve_polytomies: {steps} steps, {n_int} internal nodes, "
          f"{n_lv} leaves [{status}]")
    t.write(path=output_path, schema="newick")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input",  help="Input Newick tree")
    ap.add_argument("output", help="Output bifurcating Newick tree")
    args = ap.parse_args()
    resolve_polytomies(args.input, args.output)


if __name__ == "__main__":
    main()
