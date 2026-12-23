"""Map the published standardized windows back to the intensity scale of an image."""

import csv
import difflib
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

import numpy as np

OPERATORS = (1, 2, 3)


class WindowError(ValueError):
    """A window cannot be predicted from the given input."""


class Window(NamedTuple):
    level: float
    width: float


def _parameter_dir():
    here = Path(__file__).resolve().parent
    installed = here / "parameters"
    # In a source checkout the parameters sit next to the package.
    return installed if installed.is_dir() else here.parent / "parameters"


@lru_cache(maxsize=None)
def _standardized_windows():
    path = _parameter_dir() / "standardized_windowing_parameters.csv"
    with open(path, newline="", encoding="utf-8") as f:
        return {
            (row["imaging_condition"], int(row["operator"])): Window(
                float(row["standardized_mean_window_level"]),
                float(row["standardized_mean_window_width"]),
            )
            for row in csv.DictReader(f)
        }


def conditions():
    """Names of all available imaging conditions."""
    return sorted({condition for condition, _ in _standardized_windows()})


def is_usable(condition, operator):
    """False for published values that cannot be a real window.

    The width has to be positive, and the window has to overlap the standard scale
    (1 to 100). Otherwise nearly the whole image would be black or white.
    """
    level, width = _standardized_windows()[condition, operator]
    return width > 0 and level - width / 2 < 100 and level + width / 2 > 1


def check_selection(condition, operator):
    """Raise WindowError unless there is a usable window for the selection."""
    names = conditions()
    if condition not in names:
        close = difflib.get_close_matches(condition, names, n=5, cutoff=0.5)
        hint = f" Did you mean: {', '.join(close)}?" if close else ""
        raise WindowError(f"Unknown imaging condition '{condition}'.{hint}")
    if operator not in OPERATORS:
        raise WindowError(f"Unknown operator {operator}. Choose 1, 2 or 3.")
    if not is_usable(condition, operator):
        level, width = _standardized_windows()[condition, operator]
        raise WindowError(
            f"The published parameters for {condition}, operator {operator} are not "
            f"a valid window (standardized WL {level:.1f}, WW {width:.1f})."
        )


def _interpolate(x, xp, fp):
    """Piecewise-linear interpolation, extended linearly beyond both ends."""
    i = np.clip(np.searchsorted(xp, x, side="right") - 1, 0, len(xp) - 2)
    return fp[i] + (x - xp[i]) * (fp[i + 1] - fp[i]) / (xp[i + 1] - xp[i])


def predict(image, condition, operator, mask=None):
    """Predict the optimal window for an image, on the image's own scale.

    image: array of any shape. Pass the whole series, not a single slice, if you can.
    mask: foreground voxels. Defaults to image > 0.
    """
    check_selection(condition, operator)
    image = np.asarray(image, dtype=float)
    foreground = image[image > 0 if mask is None else np.asarray(mask) > 0]
    if foreground.size == 0:
        raise WindowError("The image has no foreground voxels.")

    path = _parameter_dir() / "standardized_histograms" / f"{condition}_standard_histogram.npy"
    standard_scale, percentiles = np.load(path)
    landmarks = np.percentile(foreground, percentiles)

    level, width = _standardized_windows()[condition, operator]
    edges = np.array([level - width / 2, level + width / 2])
    lower, upper = _interpolate(edges, standard_scale, landmarks)
    if not (np.isfinite([lower, upper]).all() and upper > lower):
        raise WindowError("The image has too little contrast to predict a window.")
    return Window(float((lower + upper) / 2), float(upper - lower))
