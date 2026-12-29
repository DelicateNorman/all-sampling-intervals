from pathlib import Path
import numpy as np
from scipy.special import k0, roots_legendre, roots_laguerre
import json


def pieces():
    for a, b, n, r, cap in json.loads(Path("bounds.json").read_text()):
        yield a, b, n, r, cap


def K(r, a):
    x, w = roots_legendre(100)
    return np.einsum(
        "i,ij->j",
        w / 2,
        np.exp(x[:, None] * np.ravel(r) + a * (1 - x[:, None] ** 2) / 2),
    ).reshape(r.shape)


def U(x):
    z = np.sqrt(2) * np.exp(x / 2)
    return np.where(x > 5, np.sqrt(2 * np.pi / z) * np.exp(-z), 2 * k0(z))


def test(a, b, N, R):
    B = 1.3 - a - 2 * np.euler_gamma + np.log(2)
    F = np.exp((b - a) / 2)
    c = np.exp(-1 / (8 * N * N))
    r = np.arange(R * N + 1)[:, None] / N
    t = np.arange(20 * N + 1)[None, :] / N
    m = B - t
    A = K(r, a)
    coeff = np.array(
        [
            U(m - r),
            U(m + r),
            np.maximum(0, F * A * t - c * np.cosh(r)),
            np.exp(m - (r**2 - 1 / (4 * N * N)) / (2 * b)) / np.sqrt(2 * np.pi * a),
            np.exp(-a * c**2 * A * np.exp(m)),
        ]
    )
    z, w = roots_legendre(4)
    s = 0
    for i, x in enumerate((1 + z) / 2):
        v = (1 - x) * coeff[:, 1:] + x * coeff[:, :-1]
        for j, y in enumerate((1 + z) / 2):
            s += (
                w[i]
                * w[j]
                * np.prod((1 - y) * v[:, :, 1:] + y * v[:, :, :-1], axis=0).sum()
                / (4 * N * N)
            )

    def tails(l):
        z, w = roots_laguerre(12)
        return np.exp(-l) * np.sum(w * (z + l) * (1 - B + z + l) ** 2)

    tail = (
        (tails(20) + 2 * np.exp(-((R - b) ** 2) / (2 * b)) * tails(0))
        * F
        * np.exp(B + b / 2)
        * np.sqrt(b / a)
        / 2
    )
    r, w = roots_legendre(112)
    r = (r + 1) * 18
    w *= 18
    z, p = roots_laguerre(144)
    A = K(r, a)
    m0 = B - np.cosh(r) / (A * F)
    m = m0 - z[:, None]
    exact = np.sum(
        w
        * (p * z)[:, None]
        * np.exp(m0 - r * r / (2 * b))
        / np.sqrt(2 * np.pi * a)
        * U(r + m)
        * U(m - r)
        * A
        * F
        * np.exp(-a * A * np.exp(m))
    )
    return (s + tail, a, s, tail, exact)


ans = []
for a, b, n, r, cap in pieces():
    out = test(a / 100, b / 100, n, r)
    if not 0 < cap / 1e6 - out[0] < 3e-6 or not 0 < out[-1] < out[0]:
        raise ArithmeticError("quadrature comparison")
    ans.append(out)
print(
    "Cross checks",
    len(ans),
    "largest envelope %.7f, largest shifted integral %.7f"
    % (max(x[0] for x in ans), max(x[-1] for x in ans)),
)
