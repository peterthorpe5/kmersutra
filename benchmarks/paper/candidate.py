"""Run the current checkout's CLI under the original environment's isolated Python."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from kmersutra.cli.screen_reads_for_clade_kmers import main

if __name__ == "__main__":
    main()
