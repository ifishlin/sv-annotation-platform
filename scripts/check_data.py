#!/usr/bin/env python3
"""Report whether the configured callset and alignments are actually there.

Neither is in the repository, and a fresh machine points at paths that do not
exist yet, so bootstrap.sh asks this before claiming to be finished.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "flask"))

from config import Config  # noqa: E402

GREEN, YELLOW, PLAIN = "\033[32m", "\033[33m", "\033[0m"


def main():
    missing = 0
    for name in ("FULL_VDS_PATH", "BAM_DIR"):
        path = Path(getattr(Config, name))
        if path.exists():
            print(f"    {GREEN}ok{PLAIN}      {name:12} {path}")
        else:
            print(f"    {YELLOW}missing{PLAIN} {name:12} {path}")
            missing += 1

    # The gene tracks are not required to render: without them the plots come out
    # the same minus their gene panels, which is a loss and not a failure. One
    # per tool, because the two read different formats.
    for name in ("TRANSCRIPTS", "REFGENE"):
        track = Path(getattr(Config, name) or "")
        state = f"{GREEN}ok     " if track.name and track.exists() else f"{YELLOW}absent "
        print(f"    {state}{PLAIN} {name:12} {track if track.name else '(not set)'}")

    samples = 0
    bam_dir = Path(Config.BAM_DIR)
    if bam_dir.is_dir():
        # A shared alignment directory holds more than samples, and some of it
        # may not be readable: Path.exists() raises on a permission error rather
        # than answering no, which is enough to end the whole check.
        def readable(directory):
            try:
                return (directory / f"{directory.name}.bam.bai").exists()
            except OSError:
                return False

        samples = sum(1 for d in bam_dir.iterdir() if readable(d))
        print(f"    {GREEN}ok{PLAIN}      {'samples':12} {samples} with an indexed BAM")
        if not samples:
            missing += 1
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
