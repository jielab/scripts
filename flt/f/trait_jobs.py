"""Run the pooled screen, then one concurrent food-pair and beverage job per outcome."""
from local_dag import run_ready


def group_jobs(jobs, cores, node_slots):
    groups, owners = {}, {}
    for name, job in jobs.items():
        stage = job["stage"]
        if stage.startswith("pair-") or stage in {"sweet-fit", "sweet-collect", "sweet-genetics"}:
            key = "flt-followup-" + job["env"]["FLT_OUTCOME"]
        elif stage in {"sweet-clean", "complete"}:
            key = "flt-finish"
        else:
            key = "flt-pooled-screen"
        groups.setdefault(key, {})[name] = job
        owners[name] = key

    result = {}
    for key, tasks in groups.items():
        deps = list(dict.fromkeys(owners[d] for t in tasks.values()
                                  for d in t["deps"] if owners[d] != key))
        if key == "flt-finish":
            # Sweet export cleanup precedes writing the completion marker.
            budget = 1
        else:
            budget = min(cores, sum(t["cores"] for t in tasks.values()))
        slots = max(budget, max(t["slots"] for t in tasks.values())) if node_slots else budget
        # Start the long assay scans as soon as their exported inputs are ready.
        order = sorted(tasks, key=lambda name: tasks[name]["stage"] != "sweet-fit")
        result[key] = dict(stage="task-group", deps=deps, env={}, cores=budget,
                           slots=slots, tasks=tasks, task_order=order)
    return result


def run_group(job, run_task):
    tasks = job["tasks"]
    budget = job["cores"]
    graph = [dict(key=n, depends=[(d, "done") for d in tasks[n]["deps"] if d in tasks])
             for n in job["task_order"]]
    memory_heavy = {"pair-overlap", "pair-placo", "pair-smr", "pair-coloc"}
    # These stages read full GWAS tables; run one shard at a time per trait job.
    # The task still receives its declared CPU budget; this is admission control.
    weights = {n: budget if t.get("stage") in memory_heavy else t["cores"]
               for n, t in tasks.items()}
    return run_ready(graph, weights, budget, budget, run_task)
