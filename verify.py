from flint import arb as R, ctx

ctx.prec = 96


def check(x, msg="bound"):
    if not x:
        raise ArithmeticError(msg)


T = R(23) / 10
b0 = 2 * R.const_euler() - R(2).log()


def checksmall():
    n = 256
    a = R(7) / 4

    def f(i):
        return (-a * i * i / n**2).exp()

    lhs = sum(f(i) * ((a * (n - i) / (n + i)).exp() - 1) for i in range(n))
    rhs = a * sum(f(i + 1) for i in range(n))
    print("Bridge ratio upper", (lhs / rhs).str(14))
    check(lhs < rhs * 98 / 100)


def U(x):
    if x > 5:
        # Gaussian upper bound from cosh(t) >= 1+t^2/2
        z = (2 * x.exp()).sqrt()
        return (-z).exp() * (2 * R.pi() / z).sqrt()
    return 2 * (2 * x.exp()).sqrt().bessel_k(0)


g = (R(3) / 5).sqrt()
pts = [((1 - g) / 2, R(5) / 18), (R(1) / 2, R(8) / 18), ((1 + g) / 2, R(5) / 18)]


def strip(a, b, N, Rmax, L=20):
    a, b = R(a), R(b)
    B = T - 1 - b0 - a
    F = ((b - a) / 2).exp()
    # v changes in r and t, spacing step=1/N
    c = (-R(1) / (8 * N * N)).exp()
    H = (R(1) / (8 * b * N * N)).exp()
    M = L * N
    J = Rmax * N
    vals = [U(B + R(i) / N) for i in range(-M - J, J + 1)]
    E = [(B - R(j) / N).exp() for j in range(M + 1)]
    norm = 1 / (2 * R.pi() * a).sqrt()
    alpha = (R.pi() / (2 * a)).sqrt() / 2

    def row(i):
        r = R(i) / N
        A = (
            alpha
            * ((a + r * r / a) / 2).exp()
            * (((a + r) / (2 * a).sqrt()).erf() + ((a - r) / (2 * a).sqrt()).erf())
        )
        check(A > 0)
        G = norm * H * (-r * r / (2 * b)).exp()
        D = c * r.cosh()
        V = a * A * c * c
        JF = F * A / N
        return [
            (
                vals[M + J + i - j],
                vals[M + J - i - j],
                (JF * j - D).max(R(0)),
                G * E[j],
                (-V * E[j]).exp(),
            )
            for j in range(M + 1)
        ]

    def interp(x, y, l):
        return tuple(s + l * (t - s) for s, t in zip(x, y))

    def quad(U, V, q=pts):
        p = R(0)
        for l, w in q:
            v = [interp(x, y, l) for x, y in zip(U, V)]
            for k, d in q:
                s = R(0)
                for m, n in zip(v, v[1:]):
                    x, y, z, u, t = interp(m, n, k)
                    s += x * y * z * u * t
                p += s * w * d
        return p

    last = row(0)
    total = R(0)
    for i in range(1, J + 1):
        curr = row(i)
        total += quad(last, curr)
        last = curr

    def tail(l):
        d = 1 - B
        return (-R(l)).exp() * (
            l**3 + 3 * l * l + 6 * l + 6 + 2 * d * (l * l + 2 * l + 2) + d * d * (l + 1)
        )

    check(Rmax > b)
    tails = (
        F
        * (B + b / 2).exp()
        * (b / a).sqrt()
        / 2
        * (tail(L) + 2 * (-((Rmax - b) ** 2) / (2 * b)).exp() * tail(0))
    )

    return total / N**2 + tails


def accept(rows, compute):
    boundary = 175
    count = 0
    for a, b, n, r, cap in rows:
        check(
            a == boundary
            and a < b
            and 1 <= n <= 20
            and r * 100 > b
            and 0 < cap < 2300000,
            "coverage or cap",
        )
        if compute:
            val = strip(R(a) / 100, R(b) / 100, n, r)
            check(val < R(cap) / 10**6, "upper certificate")
        boundary = b
        count += 1
    check(boundary == 1000, "terminal coverage")
    return count


def replay():
    from pathlib import Path
    import json

    checksmall()
    check(R(3) / 10 < b0 and b0 < 1 and U(R(0)) < 1)
    h = R(10)
    d = h + 1
    big = ((1 - h / 2).exp() / 2) * (6 + 4 * d + d**2)
    check(big < R(157) / 100)
    print("Large spacing bound", big.str(10))
    rows = json.loads(Path("bounds.json").read_text())
    check(all(type(i) is int for row in rows for i in row), "noninteger")
    print(
        accept(rows, True),
        "verified strips, largest cap",
        max(r[-1] for r in rows),
        "millionths",
    )
    for i in range(4):
        bad = [r[:] for r in rows]
        if i == 0:
            bad[0][-1] = 2100000
        if i == 1:
            bad[0][-1] = 2300000
        if i == 2:
            bad[2][0] += 1
        if i == 3:
            bad.pop()
        try:
            accept(bad, i == 0)
        except ArithmeticError:
            pass
        else:
            raise AssertionError("altered data accepted")
    print("Four altered certificates rejected")


if __name__ == "__main__":
    replay()
