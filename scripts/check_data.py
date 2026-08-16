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

    # The gene track is optional: without it samplot draws the same plot with no
    # transcript panel, which is a loss but not a failure.
    track = Path(Config.TRANSCRIPTS)
    print(f"    {GREEN + 'ok     ' if track.exists() else YELLOW + 'absent '}{PLAIN} "
          f"{'TRANSCRIPTS':12} {track}")

    samples = 0
    bam_dir = Path(Config.BAM_DIR)
    if bam_dir.is_dir():
        samples = sum(1 for d in bam_dir.iterdir()
                      if (d / f"{d.name}.bam.bai").exists())
        print(f"    {GREEN}ok{PLAIN}      {'samples':12} {samples} with an indexed BAM")
        if not samples:
            missing += 1
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
