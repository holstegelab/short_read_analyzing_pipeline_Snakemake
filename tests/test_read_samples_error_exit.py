import pytest

import read_samples


def test_error_exits_nonzero():
    with pytest.raises(SystemExit) as exc:
        read_samples.error(False, "boom")
    assert exc.value.code == 1


def test_error_passes_when_test_true():
    assert read_samples.error(True, "fine") is False
