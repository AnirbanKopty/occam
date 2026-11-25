"""OCCAM: the normalized cross-correlation statistic of two gravitational-wave events.

Computes rho_CC for one detector and rho_multi-det for several detectors (arXiv:2601.22138).
"""

__version__ = "0.1.0.dev0"

from .multidet import DetectorStrain, Event, correlate
