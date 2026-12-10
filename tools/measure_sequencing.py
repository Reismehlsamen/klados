"""Measure how long sequencing primers for a large construct take, with and without a list
of primers the lab already has.

    python tools/measure_sequencing.py [--length 200000] [--shares 0,0.1,0.3,1]

The construct is a made-up random circular sequence (seed 7). The primers of the shelf are
primers of a first walk over it, as many as each share says, so that they bind where a walk
would want them; a share of 0 is a list that binds nowhere (100 other random primers), which
shows what looking at an unhelpful list costs. Reported: seconds, primers designed by
primer3, primers taken from the list. Numbers vary between machines.
"""

from __future__ import annotations

import argparse
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from core.analysis.sequencing_primers import design_sequencing_primers
from core.model import Primer


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--length", type=int, default=200_000)
    parser.add_argument("--shares", default="0,0.1,0.3,1")
    args = parser.parse_args()
    rng = random.Random(7)
    template = "".join(rng.choice("ACGT") for _ in range(args.length))
    start = time.perf_counter()
    first = design_sequencing_primers(template, 0, 0, circular=True)
    print(
        f"no list: {time.perf_counter() - start:6.1f} s, {len(first.primers)} designed, 0 from list"
    )
    stock = [Primer(f"p{i}", p.primer.sequence) for i, p in enumerate(first.primers)]
    stock_rng = random.Random(11)
    for share in (float(value) for value in args.shares.split(",")):
        if share == 0:
            shelf = [
                Primer(f"x{i}", "".join(stock_rng.choice("ACGT") for _ in range(20)))
                for i in range(100)
            ]
        else:
            shelf = stock_rng.sample(stock, round(share * len(stock)))
        start = time.perf_counter()
        plan = design_sequencing_primers(template, 0, 0, circular=True, existing=shelf)
        print(
            f"list of {len(shelf):3d} ({share:4.0%} of the walk): "
            f"{time.perf_counter() - start:6.1f} s, {len(plan.to_order)} designed, "
            f"{len(plan.from_list)} from list, complete {plan.is_complete}"
        )


if __name__ == "__main__":
    main()
