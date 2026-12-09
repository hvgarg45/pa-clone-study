import sys
from pathlib import Path

_PIPELINE = str(Path(__file__).resolve().parents[1])
if _PIPELINE not in sys.path:
    sys.path.insert(0, _PIPELINE)
