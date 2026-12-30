"""Logical chromosome selectors and validation of PLINK X/XY partitions (1-based POS)."""
import re
import sys

AUTOSOMES = tuple(str(i) for i in range(1, 23))
PAR = {
    "37": ((60001, 2699520), (154931044, 155260560)),
    "38": ((10001, 2781479), (155701383, 156030895)),
    "hs1": ((1, 2394410), (153925835, 154259566)),
}


def select(value, extra=("X", "XY")):
    out = []
    for raw in value.split(","):
        token = re.sub(r"^CHR", "", raw.strip().upper())
        if token == "AUTOSOME":
            token = "1-22"
        match = re.fullmatch(r"([1-9][0-9]?)-(?:CHR)?([1-9][0-9]?)", token)
        if match and 1 <= int(match[1]) <= int(match[2]) <= 22:
            out.extend(AUTOSOMES[int(match[1])-1:int(match[2])])
        elif token in AUTOSOMES or token in extra:
            out.append(token)
        else:
            raise ValueError(f"Invalid --chr {raw!r}. Use autosome, 1-22, subsets or {','.join(extra)}")
    if len(out) != len(set(out)):
        raise ValueError(f"Duplicate chromosomes in --chr {value}")
    return out


def segment(build, pos):
    for i, (lo, hi) in enumerate(PAR[str(build)], 1):
        if lo <= pos <= hi:
            return "PAR" + str(i)
    return "X"


def validate(stream, build, label):
    count = 0
    for i, line in enumerate(stream, 1):
        if line.startswith("#"):
            continue
        ch, pos, *_ = line.split(None, 2)
        ch = re.sub("^CHR", "", ch.upper())
        pos = int(pos)
        region = segment(build, pos)
        allowed = {"X", "23"} if label == "X" else {"XY", "25", region}
        if pos < 1 or ch not in allowed or (label == "X") != (region == "X"):
            raise ValueError(f"chr{label} GRCh{build} row {i}: {ch}:{pos} is inconsistent with {label} ({region}). Split X and XY before analysis.")
        count += 1
    if not count:
        raise ValueError(f"Empty chr{label} PVAR")


if __name__ == "__main__":
    try:
        if sys.argv[1] == "validate":
            validate(sys.stdin, sys.argv[2], sys.argv[3])
        else:
            print(",".join(select(sys.argv[1], ("X","XY","Y","MT"))))
    except (ValueError, KeyError, IndexError) as e:
        sys.exit(f"ERROR: {e}")
