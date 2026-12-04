"""ephemwatch: keep the transit ephemerides of exoplanets up to date automatically.

The pipeline publishes routine updates without a person. It does not publish
unusual results. It sends them to a review queue. Examples of unusual results
are a cycle-count ambiguity, a sudden jump, a period change, a TTV signal and a
time-system offset.
"""

__version__ = "0.1.0"
PIPELINE_VERSION = __version__
