"""Philox4x64-10, vectorised in NumPy, and the contract's uniform and normal maps.

Why a counter-based generator matters to a validator: a draw is a pure function of
(stream, replication, path, step, dimension). Two programs in two languages can therefore be
compared path by path, so a difference is a bug and never "just Monte Carlo noise".
"""
from __future__ import annotations

import numpy as np
from scipy.special import ndtri

_M0, _M1 = 0xD2E7470EE14C6C93, 0xCA5A826395121157
_W0, _W1 = 0x9E3779B97F4A7C15, 0xBB67AE8584CAA73B
_MASK = (1 << 64) - 1
_LO32 = np.uint64(0xFFFFFFFF)
_S32 = np.uint64(32)


def _mulhilo(a: int, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """128-bit product of a constant and a uint64 array, from four 32-bit products."""
    a_lo, a_hi = np.uint64(a & 0xFFFFFFFF), np.uint64(a >> 32)
    b_lo, b_hi = b & _LO32, b >> _S32
    ll, lh, hl = a_lo * b_lo, a_lo * b_hi, a_hi * b_lo
    mid = (ll >> _S32) + (lh & _LO32) + (hl & _LO32)
    hi = a_hi * b_hi + (lh >> _S32) + (hl >> _S32) + (mid >> _S32)
    return hi, np.uint64(a) * b


def philox(c0, c1, c2, c3, k0: int, k1: int):
    """Ten rounds. Counter words broadcast against each other; the key is scalar."""
    c0, c1, c2, c3 = np.broadcast_arrays(*(np.atleast_1d(np.asarray(c, np.uint64)) for c in (c0, c1, c2, c3)))
    for _ in range(10):
        h0, l0 = _mulhilo(_M0, c0)
        h1, l1 = _mulhilo(_M1, c2)
        c0, c1, c2, c3 = h1 ^ c1 ^ np.uint64(k0), l1, h0 ^ c3 ^ np.uint64(k1), l0
        k0, k1 = (k0 + _W0) & _MASK, (k1 + _W1) & _MASK
    return c0, c1, c2, c3


def uniforms(seed: int, stream: int, paths, step: int, dims: int, replication: int = 0) -> np.ndarray:
    """Array (len(paths), dims) of uniforms strictly inside (0, 1)."""
    paths = np.asarray(paths, np.uint64)
    blocks = np.arange((dims + 3) // 4, dtype=np.uint64)
    words = philox(blocks[None, :], np.uint64(step), paths[:, None], np.uint64(0),
                   seed, stream + 256 * replication)
    x = np.stack(words, axis=-1).reshape(len(paths), -1)[:, :dims]
    # 52 bits, not 53: with 53 the added half is rounded away for large x and u can equal 1
    return ((x >> np.uint64(12)).astype(np.float64) + 0.5) * 2.0**-52


def normals(*args, **kwargs) -> np.ndarray:
    return ndtri(uniforms(*args, **kwargs))
