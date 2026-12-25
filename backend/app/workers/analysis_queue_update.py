"""Refresh the 待分析清單 cache (after a secondary or tertiary run)."""
import argparse
from datetime import datetime

from ..services import analysis_queue


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", action="store_true",
                        help="rescan the shared FASTQ/BAM/VCF index first (new secondary outputs)")
    args = parser.parse_args(argv)
    stamp = datetime.now(analysis_queue.TAIPEI).strftime("%Y-%m-%d %H:%M:%S")
    if args.index:
        from ..services import file_index
        file_index.refresh(force=True)
    data = analysis_queue.refresh()
    print(f"[{stamp}] analysis queue refreshed: secondary={len(data['secondary'])} "
          f"tertiary={len(data['tertiary'])} duplicates={len(data['duplicates'])} "
          f"in {data['scan_seconds']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
