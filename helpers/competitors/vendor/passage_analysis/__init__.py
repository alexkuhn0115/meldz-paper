"""Compatibility names required by the unchanged vendored PASSAGE files."""

import copy as cp
import math
import matplotlib.pyplot as plt
import numpy as np
from scipy import interpolate
import scipy.signal as si


def gaussian(x, mu, sigma):
    """Exact compatibility copy of upstream ``utilities.gaussian``."""
    return np.exp(-np.power(x - mu, 2.0) / (2.0 * np.power(sigma, 2.0)))
