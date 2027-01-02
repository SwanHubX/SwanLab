"""Only sanitized messages may leave a reporting boundary."""

from __future__ import annotations

from contextlib import contextmanager
from functools import lru_cache, wraps
from typing import Callable, TypeVar, cast

import requests

from swanlab.exceptions import ApiError, AuthenticationError
from swanlab.sdk.internal.pkg import console, fork, safe
from swanlab.sdk.internal.pkg.throttle import WarningThrottle

from .validation import Invalid


@lru_cache(maxsize=128)
def _warnings(message: str) -> WarningThrottle:
    return WarningThrottle(60)


fork.register(_warnings.cache_clear)


def warn(operation: str, error: BaseException) -> str:
    # Service responses, validation inputs and custom exception text can all contain secrets.
    if isinstance(error, Invalid):
        reason = str(error)
    elif isinstance(error, AuthenticationError):
        reason = "SwanLab authentication failed. Check your API host and key."
    elif isinstance(error, ApiError):
        status = getattr(error.response, "status_code", 0)
        reason = {
            401: "SwanLab authentication failed.",
            403: "Check project permissions.",
            404: "Check the project, run and resource identifiers and server support for this API.",
            409: "Resource conflict. Check the evaluation ID, source, dataset, scoring rule and metrics.",
        }.get(status, "Request rejected by the service.")
    elif isinstance(error, (requests.RequestException, TimeoutError)):
        reason = "Check the network connection and service availability."
    else:
        reason = "Check the arguments and service configuration."
    message = f"SwanLab {operation} failed. {reason}"
    with safe.block(message=None), console.skip_capture():
        if _warnings(message).should_emit():
            console.warning(message)
    return message


@contextmanager
def safe_cleanup(operation: str):
    """A failed status update or session close must not mask a caller exception."""
    try:
        yield
    except Exception as error:
        warn(operation, error)


F = TypeVar("F", bound=Callable)


def declaration(init: F) -> F:
    """Include Python argument binding in the non-throwing constructor boundary."""

    @wraps(init)
    def create(obj, /, *args, **kwargs):
        try:
            init(obj, *args, **kwargs)
        except Exception as exc:
            object.__setattr__(obj, "error", warn(type(obj).__name__, exc))

    return cast(F, create)
