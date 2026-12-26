from unittest.mock import patch

import numpy as np

from cobra.util.array import nullspace


def test_nullspace_svd_size():
    tall = np.array([[1, 2], [2, 4], [3, 6]])
    with patch.object(np.linalg, "svd", wraps=np.linalg.svd) as svd:
        basis = nullspace(tall)
    assert not svd.call_args.kwargs.get("full_matrices", True)
    assert basis.shape == (2, 1)
    np.testing.assert_allclose(tall @ basis, 0, atol=1e-12)
    assert nullspace(tall.T).shape == (3, 2)
