"""GTE reference operations; canonical state and execution belong to the host."""

__version__ = "0.2.0"

from .operation import GTERefusal, project_request
from .operation_v2 import project_request_v2

__all__ = ["GTERefusal", "project_request", "project_request_v2", "__version__"]
