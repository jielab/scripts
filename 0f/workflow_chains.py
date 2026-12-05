"""Group serial stages without delaying independently runnable work."""

def job_chains(graph, can_append=None):
    """Collapse one-parent, one-consumer edges; keep every fork and join visible to LSF."""
    from graphlib import TopologicalSorter
    from collections import Counter
    order = list(TopologicalSorter(graph).static_order())
    # Ignore redundant scheduling edges, retaining all scientific parents in worker receipts.
    ancestors = {}
    direct = {}
    for stage in order:
        parents = graph[stage]
        indirect = set().union(*(ancestors[p] for p in parents))
        direct[stage] = [p for p in parents if p not in indirect]
        ancestors[stage] = indirect.union(parents)
    consumers = Counter(p for parents in direct.values() for p in parents)
    chains = []
    owner = {}
    for stage in order:
        parents = direct[stage]
        if (len(parents) == 1 and consumers[parents[0]] == 1
                and (can_append is None or can_append(owner[parents[0]], stage))):
            chain = owner[parents[0]]
        else:
            chain = []
            chains.append(chain)
        chain.append(stage)
        owner[stage] = chain
    return chains
