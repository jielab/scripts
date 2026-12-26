"""Entry points shared by BRiCS model and publication jobs."""
import sys


def main():
    entry = sys.argv.pop(1)
    if entry == "paper":
        from brics_driver import main as publish
        publish(paper=True)
    elif entry in ("csx", "disco", "pca", "prsformer"):
        from driver2 import entry_main
        entry_main(entry)
    else:
        raise SystemExit("Unknown BRiCS entry " + entry)


if __name__ == "__main__":
    main()
