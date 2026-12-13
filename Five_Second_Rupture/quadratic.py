"""Quadratic ridge comparator. Fits each view and feature set independently."""
import numpy as np

PENALTIES = (1e-4, 1e-3, 1e-2, 1e-1, 1.0)


def _standardize(x, z):
    center = x.mean(0)
    scale = x.std(0)
    scale[scale < 1e-12] = 1.
    return (x-center)/scale, (z-center)/scale


def _predict(x, y, z, penalties):
    x, z = _standardize(x, z)
    i, j = np.triu_indices(x.shape[1])
    x, z = _standardize(np.column_stack((x, x[:, i]*x[:, j])),
                        np.column_stack((z, z[:, i]*z[:, j])))
    # Minimize mean squared error plus lambda times the squared coefficient norm.
    # The intercept is unpenalized. No test data enter either scaling step.
    gram = x.T @ x / len(x)
    rhs = x.T @ (y-y.mean()) / len(x)
    eye = np.eye(gram.shape[0])
    coef = np.column_stack([np.linalg.solve(gram+lam*eye, rhs) for lam in penalties])
    return y.mean() + z @ coef


def fit_predict(xt, yt, xv, yv, xe):
    val = _predict(xt, yt, xv, PENALTIES)
    lam = PENALTIES[int(np.argmin(((val-yv[:, None])**2).mean(axis=0)))]
    return _predict(np.vstack((xt, xv)), np.r_[yt,yv], xe, [lam])[:, 0]
