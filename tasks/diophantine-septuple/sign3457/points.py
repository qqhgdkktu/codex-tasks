"""Compute a single local point for all the marks at a given prime."""

import sys
from second import ll  # isort: skip
import localpts
from cases import requests
from prepoints import store_points

p, extra = map(int, sys.argv[1:])
ll.install()


def point(q, high):
    assert q == p
    if p == 2:
        return ll.dyadic(1400 + extra)
    return localpts.lp.oddpoint(
        p, {13: 1460, 229: 655, 23: 880, 283: 880}.get(p, 425) + extra
    )


localpts.points_at = point
store_points(p, requests()[p], 2)
