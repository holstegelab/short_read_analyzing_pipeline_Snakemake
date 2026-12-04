import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import fastq_stats  # noqa: E402


def test_python_fallback_normalises_after_phred64_shift():
    assert fastq_stats._shift_qual("BhBh", -31) == "!I!I"
    assert fastq_stats._shift_qual("#I", 0) == "#I"
