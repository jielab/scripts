"""Reserved for connecting disease pairs in a future project version."""


def run(out):
    out.mkdir()
    (out / "STATUS.txt").write_text("PLACEHOLDER. No network inference or mediation performed.\n")
