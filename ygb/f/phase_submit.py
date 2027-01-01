"""Choose chromosome resources before invoking the existing phase planner."""
import subprocess
import sys

import phase


def resources(chrom):
    if chrom.isdigit() and 1 <= int(chrom) <= 9:
        return 16, "2t50c" if chrom == "1" or int(chrom) % 2 == 0 else "1t75c"
    return 8, "v4-3t" if chrom in {"10", "14", "18", "20", "MT"} else "v3-6t"


def commands(args, argv):
    """Resolve the whole selection before submitting any independent jobs."""
    threads = any(x.split("=", 1)[0] in ("--threads", "--cores") for x in argv)
    queue = any(x.split("=", 1)[0] == "--queue" for x in argv)
    if args.mode == "audit" or (threads and (queue or args.submit == "local")):
        return [argv]
    requested = phase.chromosomes(args.chr) if args.chr is not None else phase.AUTOSOMES + ["X", "XY", "Y", "MT"]
    batches = {}
    for chrom in requested:
        if not phase.locate(args.dir_in, chrom):
            if args.chr is not None:
                if chrom not in ("Y", "MT"):
                    raise ValueError(f"Missing requested typed chromosome {chrom}")
                print(f"SKIP chr{chrom} (absent)")
            continue
        n, q = resources(chrom)
        key = (args.threads if threads else n, args.queue if queue or args.submit == "local" else q)
        batches.setdefault(key, []).append(chrom)
    if not batches:
        raise ValueError(f"None of the requested typed chromosomes is available in {args.dir_in}")
    return [[*argv, "--chr", ",".join(chroms), "--threads", str(n), "--queue", q]
            for (n, q), chroms in batches.items()]


def main():
    original = sys.argv
    try:
        args = phase.arguments()
        groups = commands(args, original[1:])
        if args.mode in ("prepare", "run") and args.dir_work.is_dir():
            from ygb_lsf_retry import reconcile
            selected = phase.chromosomes(args.chr) if args.chr is not None else phase.AUTOSOMES + ["X", "XY", "Y", "MT"]
            with phase.lock(args.dir_work / ".submit.lock"):
                for chrom in selected:
                    reconcile(args.dir_work / ("chr" + chrom) / "submission.json")
        for cmd in groups:
            sys.argv = [original[0], *cmd]
            phase.main()
    finally:
        sys.argv = original


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        sys.exit(f"[phase] {exc}")
