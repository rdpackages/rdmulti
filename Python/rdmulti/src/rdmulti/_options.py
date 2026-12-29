"""Input handling shared by the multi-cutoff and multi-score wrappers."""
import ast
from collections.abc import Mapping

import numpy as np
import pandas as pd


def _column(value, data):
    if data is not None and isinstance(value, str):
        return data[value]
    return value


def _vector(value, data, n=None):
    if value is None:
        return None
    a = np.asarray(_column(value, data))
    if a.ndim == 2 and a.shape[1] == 1:
        a = a[:, 0]
    if a.ndim != 1 or (n is not None and len(a) != n):
        raise ValueError("Observation vectors must have one value per observation")
    return a


def _matrix(value, data, n):
    if value is None:
        return None
    if data is not None and isinstance(value, (list, tuple)) and all(
            isinstance(v, str) for v in value):
        value = data[list(value)]
    a = np.asarray(_column(value, data))
    if a.ndim == 1:
        a = a[:, None]
    if a.ndim != 2 or a.shape[0] != n:
        raise ValueError("Covariates and weights must have one row per observation")
    return a


def _weights(value, cnum):
    if value is None:
        return None
    if value.shape[1] not in (1, cnum):
        raise ValueError("Supply one weight column or one per cutoff")
    return np.broadcast_to(value, (len(value), cnum))


def _left_right(value, cnum):
    """Return one row per cutoff and one column per side."""
    if value is None:
        return np.repeat(None, cnum)
    value = np.asarray(value)
    if value.ndim == 1 and len(value) == cnum:
        value = value.reshape(-1, 1)
    return np.broadcast_to(value, (cnum, 2)).copy()


def _pooled_options(value, level, cluster, data, subset, n):
    """Accept named literal options or a mapping for array-valued arguments."""
    if value is None:
        options = {}
    elif isinstance(value, Mapping):
        options = dict(value)
    elif isinstance(value, str):
        call = ast.parse(f"options({value})", mode="eval").body
        if (not isinstance(call, ast.Call) or not isinstance(call.func, ast.Name)
                or call.func.id != "options" or call.args):
            raise ValueError("Use named pooled options")
        options = {}
        for item in call.keywords:
            if item.arg is None or item.arg in options:
                raise ValueError("Use distinct named pooled options")
            if (item.arg == "cluster" and isinstance(item.value, ast.Name)
                    and item.value.id == "cluster"):
                options[item.arg] = cluster
                continue
            options[item.arg] = ast.literal_eval(item.value)
    else:
        raise TypeError("pooled_opt must be a string or a mapping")
    for key in ("cluster", "weights", "covs"):
        arg = options.get(key)
        if arg is None or (key == "cluster" and arg is cluster):
            continue
        a = _matrix(arg, data, n) if key == "covs" else _vector(arg, data, n)
        options[key] = a if subset is None else a[subset]
    options.setdefault("level", level)
    options.setdefault("cluster", cluster)
    return options


def _cutoff_pairs(c, c2, data):
    # A repeated coordinate may be part of a different cutoff pair.
    if data is not None and isinstance(c, str) and isinstance(c2, str):
        pairs = data[[c, c2]].dropna().drop_duplicates().to_numpy(dtype=float)
        return pairs[:, 0], pairs[:, 1]

    def coordinates(value):
        if value is None:
            return None
        if data is not None and isinstance(value, str):
            value = pd.unique(data[value].dropna())
        a = np.atleast_1d(np.asarray(value, dtype=float))
        if a.ndim != 1 or not np.isfinite(a).all():
            raise ValueError("Supply finite cutoff coordinates")
        return a

    return coordinates(c), coordinates(c2)


def _per_cutoff(value, cnum, default):
    """Repeat a common option, but never silently fit a subset of cutoffs."""
    if value is None:
        value = default
    if np.ndim(value) == 0:
        return [value] * cnum
    if len(value) == 1:
        return list(value) * cnum
    if len(value) != cnum:
        raise ValueError("Expected one common option or one value per cutoff")
    return list(value)
