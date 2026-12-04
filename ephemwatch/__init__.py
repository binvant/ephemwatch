"""ephemwatch: keep transiting-exoplanet ephemerides fresh, automatically.

Routine updates run hands-off. Anything unusual (cycle-count ambiguity,
suspicious jumps, period changes, TTV-like signals, time-system offsets)
is routed to a human review queue instead of being published blindly.
"""

__version__ = "0.1.0"
PIPELINE_VERSION = __version__
