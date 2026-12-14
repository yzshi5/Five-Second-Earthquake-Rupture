"""Paired half-second release histories for synthetic diagnostic checks.

All constants are illustrative. The artifact is a peak-relative resolution
test with conserved area. It does not calibrate any SCARDEC procedure.
"""

import numpy as np

FLOOR = 0.015
# Relative future bin masses for the rising class, after the 5 s window.
RISING_TAIL = np.array([3, 4, 5, 4, 3, 2, 1], dtype=float)
RISING_TAIL /= RISING_TAIL.sum()


def simulate(case, seed=9623, n=5000):
    """Return one table with both views. The group label is for diagnostics only.

    Conditional on (Q, q9, q10, P), the direction of the last two bins is
    known. In the decaying class, P/Q also identifies the earlier peak level.
    This state determines every term in final size except a fair independent
    sign. Under the null the first four seconds vary independently of this
    sign. The planted case encodes the sign in those early bins. The artifact
    case acts on exactly the same latent releases as the null.
    """
    if case not in ("null", "planted", "artifact") or n < 2:
        raise ValueError("Choose null, planted or artifact, and at least two events")
    rng = np.random.default_rng(seed)
    year = rng.integers(1992, 2025, n)
    lat = rng.uniform(-65, 65, n)
    lon = rng.uniform(-180, 180, n)
    rising = rng.permutation(n) < n // 2
    size, peak_level, nuisance = rng.choice([-1.0, 1.0], (3, n))
    total = 10.0 ** rng.uniform(17.6, 19.1, n)
    tail = rng.uniform(0.30, 0.32, n)
    ninth = tail * np.where(rising, 0.44, 0.56)
    tenth = tail - ninth
    seventh = 0.245 + 0.025 * peak_level
    eighth = 0.60 * tail

    # Final scalar moment = five-second moment times a class-dependent ratio.
    # At fixed (Q, q9+q10) the two classes have different mean magnitudes.
    ratio = np.where(
        rising, np.where(size > 0, 12.0, 3.5), 2.0 ** (1.0 + 0.5 * size - 0.25 * peak_level)
    )
    y = (np.log10(total * ratio) - 9.1) * (2.0 / 3.0)
    shape = size if case == "planted" else nuisance

    # All entries are initially fractions of Q. Each perturbation sums to zero
    # and preserves the maximum bin. The two views share event-level factors.
    q = np.empty((n, 2, 10))
    for view in range(2):
        u = shape[:, None] + rng.uniform(-0.05, 0.05, (n, 1))
        up = np.array([0.030, 0.070, 0.105, 0.125, 0.150, 0.160, 0.175, 0.185])
        up = up + u * np.array([0.015, 0.010, -0.009, -0.016, 0, 0, 0, 0])
        down = np.array([0.040, 0.090, 0.140, 0.180, 0.235, 0.315])
        down = down + u * np.array([0.018, 0.015, -0.012, -0.021, 0, 0])
        p = np.column_stack(
            [down * (1 - tail - seventh - eighth)[:, None], seventh, eighth, ninth, tenth]
        )
        p[rising, :8] = (up * (1 - tail)[:, None])[rising]

        if case == "artifact":
            # The rising continuation releases (ratio-1)*Q in RISING_TAIL.
            # For a declining continuation q10*r^k, k=1,2,..., choose r so
            # the geometric series releases the same remaining moment.
            remainder = ratio - 1
            r = remainder / (tenth + remainder)
            future_peak = np.where(rising, remainder * RISING_TAIL.max(), tenth * r)
            floor = FLOOR * np.maximum(p.max(axis=1), future_peak)
            # The chosen floor may censor only the first half-second bin.
            # Spread its unresolved moment equally over bins 2 to 6. This
            # preserves Q and the three other state coordinates by design.
            if np.any(p[:, 1:] < floor[:, None]):
                raise ValueError("Resolution floor no longer confined to bin 1")
            lost = np.where(p[:, 0] < floor, p[:, 0], 0)
            p[:, 0] -= lost
            p[:, 1:6] += lost[:, None] / 5

        if not np.all(np.diff(p[rising], axis=1) > 0) or not np.all(
            np.diff(p[~rising, 6:], axis=1) < 0
        ):
            raise ValueError("Unexpected growth or decay pattern")
        if not np.all(np.argmax(p, axis=1) == np.where(rising, 9, 6)):
            raise ValueError("Unexpected peak bin")
        np.testing.assert_allclose(p.sum(axis=1), 1.0, atol=2e-15, rtol=0)
        q[:, view] = total[:, None] * p
    return {
        "id": np.array([f"S{i:06d}" for i in range(n)]),
        "year": year,
        "lat": lat,
        "lon": lon,
        "q": q,
        "y": y,
        "group": np.where(rising, "rising", "decaying"),
    }
