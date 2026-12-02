"""The tests in this folder import `generallucj` from here. This used to be a separate, older copy of
dlucj/generallucj.py that still had the unsigned QPD recombination and the alpha/beta ordering bug,
so it was replaced on 2026-12-01 by a re-export of the maintained module."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from dlucj.generallucj import *  # noqa: E402,F401,F403
from dlucj.generallucj import LUCJ  # noqa: E402,F401
