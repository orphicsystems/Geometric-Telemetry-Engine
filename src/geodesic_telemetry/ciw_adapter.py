"""One-request bounded JSON subprocess transport, independent of CIW imports."""
from __future__ import annotations

import json
import math
import sys

from .operation import GTERefusal, OPERATION_ID, project_request
from .operation_v2 import OPERATION_ID_V2, REQUEST_SCHEMA_V2, project_request_v2

MAX_INPUT_BYTES = 4 * 1024 * 1024
OPERATIONS = {OPERATION_ID: project_request, OPERATION_ID_V2: project_request_v2}
REQUEST_SCHEMAS = {"gte.circle-request.v1": OPERATION_ID, REQUEST_SCHEMA_V2: OPERATION_ID_V2}


def parse_json(payload: bytes) -> dict:
    if len(payload) > MAX_INPUT_BYTES:
        raise GTERefusal("input_limit", "Request exceeds 4 MiB")

    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError(f"Duplicate JSON key: {key}")
            result[key] = value
        return result

    def constant(value):
        raise ValueError(f"Nonfinite JSON constant: {value}")

    def finite(value):
        if isinstance(value, float) and not math.isfinite(value):
            raise ValueError("Nonfinite JSON number")
        if isinstance(value, dict):
            for child in value.values():
                finite(child)
        elif isinstance(value, list):
            for child in value:
                finite(child)

    try:
        result = json.loads(payload.decode("utf-8"), object_pairs_hook=pairs, parse_constant=constant)
        finite(result)
        return result
    except (ValueError, UnicodeError, RecursionError) as exc:
        raise GTERefusal("input_json", "Require finite UTF-8 JSON with unique object keys") from exc


def respond(request: dict) -> dict:
    envelope = {"schema": "ciw.adapter-response.v1"}
    try:
        if (not isinstance(request, dict) or request.keys() != {"schema", "operation_id", "inputs"}
                or request["schema"] != "ciw.adapter-request.v1"):
            raise GTERefusal("input_schema", "Unsupported adapter request")
        operation = OPERATIONS.get(request["operation_id"])
        if operation is None:
            raise GTERefusal("operation_unavailable",
                             f"Supported operations are {sorted(OPERATIONS)}")
        envelope.update(status="ok", data=operation(request["inputs"]))
    except GTERefusal as exc:
        envelope.update(status="refused", refusal=exc.to_dict())
    return envelope


def main() -> int:
    try:
        request = parse_json(sys.stdin.buffer.read(MAX_INPUT_BYTES + 1))
        response = respond(request)
    except GTERefusal as exc:
        response = {"schema": "ciw.adapter-response.v1", "status": "refused", "refusal": exc.to_dict()}
    sys.stdout.write(json.dumps(response, allow_nan=False, separators=(",", ":")) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
