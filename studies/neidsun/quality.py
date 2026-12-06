"""neidsun amendment 1: day / night quality cuts."""
import numpy as np

import partP as P

MAX_RMS = 1.0


def good_days(S):
    r = P.highpass(S["jd"], S["v"], S["day"])
    du = np.unique(S["day"])
    ok = {d for d in du if np.std(r[S["day"] == d]) <= MAX_RMS}
    k = np.array([d in ok for d in S["day"]])
    return {key: val[k] for key, val in S.items()}


def good_nights(T):
    nu = np.unique(T["night"])
    ok = {u for u in nu if np.std(T["v"][T["night"] == u]) <= MAX_RMS}
    k = np.array([u in ok for u in T["night"]])
    return {key: val[k] for key, val in T.items()}
