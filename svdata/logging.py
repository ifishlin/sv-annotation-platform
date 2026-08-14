"""Logging for the annotation platform.

Stdlib only — colour is nice but not worth a dependency for a package whose job
is to be droppable into any environment.
"""

import logging
import os
import sys

_LOGGER_NAME = "sv-annotation"
_configured = False


def get_logger():
    """The shared logger, configured on first use."""
    global _configured
    logger = logging.getLogger(_LOGGER_NAME)

    if not _configured:
        handler = logging.StreamHandler(sys.stderr)
        handler.setFormatter(logging.Formatter(
            "[%(asctime)s %(levelname)-7s] %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        ))
        logger.addHandler(handler)
        logger.setLevel(os.environ.get("SV_LOG_LEVEL", "INFO").upper())
        logger.propagate = False
        _configured = True

    return logger


def set_level(level):
    get_logger().setLevel(level.upper() if isinstance(level, str) else level)
