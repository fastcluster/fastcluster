import subprocess
import sys

import fastcluster as fc
import numpy as np
import pytest


class RaisingRows(np.ndarray):
    def __getitem__(self, key):
        raise KeyError("no item access")


def test_user_metric_propagates_row_access_error():
    X = np.random.rand(5, 2).view(RaisingRows)
    with pytest.raises(KeyError, match="no item access"):
        fc.linkage_vector(X, method="single", metric=lambda u, v: 1.0)


@pytest.mark.parametrize("expr", ["np.ones((4, 2, 3))", "np.arange(5.0)"])
def test_linkage_vector_rejects_non_2d_input_under_optimized_mode(expr):
    code = (
        "import numpy as np, fastcluster as fc\n"
        f"try:\n"
        f"    fc.linkage_vector({expr})\n"
        "except ValueError as exc:\n"
        "    assert 'two-dimensional' in str(exc), exc\n"
        "    print('clean ValueError')\n"
    )
    proc = subprocess.run([sys.executable, "-O", "-c", code],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert "clean ValueError" in proc.stdout
