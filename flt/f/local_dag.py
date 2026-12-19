"""Execute ready jobs within the local process and CPU budgets."""
import subprocess
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED


def dispatch_local(tasks, weights, logs, max_jobs, cores):
    def execute(name, job):
        with (logs / (name + ".out")).open("w") as out, (logs / (name + ".err")).open("w") as err:
            return subprocess.run(["bash", str(job["path"])], stdout=out, stderr=err).returncode

    return run_ready(tasks, weights, max_jobs, cores, execute)


def run_ready(tasks, weights, max_jobs, cores, execute):
    if min(max_jobs, cores) < 1:
        raise ValueError("Local worker limits must be positive")
    pending = {job["key"]: job for job in tasks}
    running, succeeded, failed = {}, set(), set()

    with ThreadPoolExecutor(max_workers=max_jobs) as pool:
        while pending or running:
            capacity = cores - sum(weight for _, weight in running.values())
            for name, job in list(pending.items()):
                prerequisites = {dep for dep, condition in job["depends"] if condition == "done"}
                if prerequisites & failed:
                    failed.add(name)
                    del pending[name]
                    print("[BLOCKED]", name, flush=True)
                    continue
                weight = weights[name]
                if weight > cores:
                    raise ValueError(f"{name} requests {weight} CPUs, local budget is {cores}")
                if not prerequisites <= succeeded or weight > capacity or len(running) >= max_jobs:
                    continue
                running[pool.submit(execute, name, job)] = name, weight
                del pending[name]
                capacity -= weight
                print("[START]", name, flush=True)
            if running:
                done, _ = wait(running, return_when=FIRST_COMPLETED)
                for future in done:
                    name, _ = running.pop(future)
                    rc = future.result()
                    (failed if rc else succeeded).add(name)
                    print("[FAILED]" if rc else "[DONE]", name, flush=True)
            elif pending and not any(any(dep in failed for dep, _ in job["depends"]) for job in pending.values()):
                raise ValueError(f"Unresolvable prerequisites: {sorted(pending)}")
    return int(bool(failed))
