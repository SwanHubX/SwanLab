"""Training resource links and server-side experiment identity."""

from ..cmd.link import link
from ..internal.eval.resources import run_info
from ..typings.eval import RunInfo

__all__ = ["link", "run_info", "RunInfo"]
