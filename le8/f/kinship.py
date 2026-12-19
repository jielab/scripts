#!/usr/bin/env python3
"""Rebuild YGB family groups when no precomputed map is available."""
from __future__ import annotations
import hashlib
import math
import statistics
from collections import Counter

KINSHIP_PROTOCOL = "2026-11-20.ygb-king-components-v2"
GROUPING_SOURCE = "YGB KING kinship connected components"
KINSHIP_ALGORITHM = (
    "full released graph connected components, then project onto all.rds; singleton unrelated IDs"
)
KINSHIP_SEMANTICS = "all released KING edges; no kinship-threshold filtering"


def eid_hash(ids):
    return hashlib.sha256(
        "".join(x + "\n" for x in sorted(set(map(str, ids)))).encode()
    ).hexdigest()


def _validate_ids(values, context, unique=False):
    import re

    ids = [str(v) for v in values]
    if not ids or any(not re.fullmatch(r"[A-Z]{5}", v) for v in ids):
        raise ValueError(f"{context}: participant IDs must be five uppercase letters")
    if unique and len(set(ids)) != len(ids):
        raise ValueError(f"Duplicate participant IDs in {context}")
    return ids


def read_pairs(path):
    with open(path) as f:
        names = next(f).split()
        required = {"ID1", "ID2", "HetHet", "IBS0", "Kinship"}
        if not required <= set(names):
            raise ValueError("YGB KING file requires ID1 ID2 HetHet IBS0 Kinship")
        rows = []
        for line in f:
            values = line.split()
            if not values:
                continue
            if len(values) != len(names):
                raise ValueError("Malformed YGB KING row")
            rows.append(dict(zip(names, values)))
        return rows


def build_kinship_groups(pairs, analysis_ids):
    """Use every released edge, including paths through people outside all.rds."""
    if not pairs:
        raise ValueError("YGB relatedness source is empty")
    ids = _validate_ids(analysis_ids, "all.rds", unique=True)
    source_ids = _validate_ids(
        [v for row in pairs for v in (row["ID1"], row["ID2"])], "KING source"
    )
    parent, size, seen, kinship = {}, {}, set(), []

    def find(x):
        if x not in parent:
            parent[x], size[x] = x, 1
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for row in pairs:
        a, b = row["ID1"], row["ID2"]
        edge = tuple(sorted((a, b)))
        if a == b or edge in seen:
            raise ValueError("Self/duplicate canonical YGB relatedness pair")
        seen.add(edge)
        numbers = [float(row[k]) for k in ("HetHet", "IBS0", "Kinship")]
        if not all(math.isfinite(v) for v in numbers):
            raise ValueError("Nonfinite KING coefficient")
        if numbers[2] < 0.0442:
            raise ValueError(
                "Unexpected KING coefficient below 0.0442; review source, do not discard edges"
            )
        kinship.append(numbers[2])
        a, b = find(a), find(b)
        if a != b:
            if (size[a], a) < (size[b], b):
                a, b = b, a
            parent[b] = a
            size[a] += size[b]
    minima = {}
    for x in parent:
        root = find(x)
        minima[root] = min(x, minima.get(root, x))
    groups = [
        {"eid": x, "group": "KIN_" + minima[find(x)] if x in parent else "IND_" + x}
        for x in sorted(ids)
    ]
    counts = Counter(row["group"] for row in groups)
    related = sum(x in parent for x in ids)
    stats = dict(
        pair_rows=len(pairs),
        unique_related_ids_in_source=len(set(source_ids)),
        kinship_min=min(kinship),
        kinship_median=statistics.median(kinship),
        kinship_max=max(kinship),
        kinship_below_0_0442_N=0,
        all_rds_N=len(ids),
        all_rds_eid_hash=eid_hash(ids),
        all_rds_related_N=related,
        all_rds_singleton_N=len(ids) - related,
        component_N=len(counts),
        largest_analysis_component_size=max(counts.values()),
        connected_components_with_at_least_2_analysis_participants=sum(
            n >= 2 for n in counts.values()
        ),
        component_size_1_N=sum(n == 1 for n in counts.values()),
        component_size_2_N=sum(n == 2 for n in counts.values()),
        component_size_3_N=sum(n == 3 for n in counts.values()),
        component_size_4plus_N=sum(n >= 4 for n in counts.values()),
    )
    return groups, stats
