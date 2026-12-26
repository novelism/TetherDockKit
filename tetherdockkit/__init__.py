"""TetherDockKit tethered-docking package.

Imports are kept lazy so development modules such as ``tdock_conf`` and
``tdock_ezrs`` can still be executed directly with ``python -m`` without
preloading themselves through the package initializer.
"""

TDOCK_VERSION = "1.0.0b1"
__version__ = TDOCK_VERSION

def load_tether_config(*args, **kwargs):
    from .tdock_config import load_tether_config as _impl
    return _impl(*args, **kwargs)


def select_score_results(*args, **kwargs):
    from .tdock_engine import select_score_results as _impl
    return _impl(*args, **kwargs)


def tether_dock(*args, **kwargs):
    from .tdock_engine import tether_dock as _impl
    return _impl(*args, **kwargs)


__all__ = [
    "TDOCK_VERSION",
    "load_tether_config",
    "select_score_results",
    "tether_dock",
]
