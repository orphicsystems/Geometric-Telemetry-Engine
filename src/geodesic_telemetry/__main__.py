"""Terminal reference operation: gte project REQUEST.json [--output RESULT.json]."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from .ciw_adapter import MAX_INPUT_BYTES, REQUEST_SCHEMAS, parse_json, respond
from .operation import GTERefusal, OPERATION_ID


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    project = commands.add_parser("project", help="Project under an explicit circle constraint")
    project.add_argument("request", type=Path)
    project.add_argument("--output", type=Path)
    args = parser.parse_args()
    try:
        same_file = args.output and (args.output.resolve() == args.request.resolve()
                                    or (args.output.exists() and args.request.exists()
                                        and args.output.samefile(args.request)))
    except (OSError, RuntimeError) as exc:
        parser.exit(2, f"Cannot resolve input/output paths: {exc}\n")
    if same_file:
        parser.exit(2, "Output must not replace the observation request\n")
    try:
        with args.request.open("rb") as source:
            data = parse_json(source.read(MAX_INPUT_BYTES + 1))
        # The declared request schema selects its operation; nothing is upgraded.
        declared = data.get("schema") if isinstance(data, dict) else None
        operation = REQUEST_SCHEMAS.get(declared, OPERATION_ID)
        response = respond({"schema": "ciw.adapter-request.v1", "operation_id": operation, "inputs": data})
    except (GTERefusal, OSError) as exc:
        refusal = exc.to_dict() if isinstance(exc, GTERefusal) else {"code": "input_io", "message": str(exc)}
        response = {"schema": "ciw.adapter-response.v1", "status": "refused", "refusal": refusal}
    output = json.dumps(response, indent=2, allow_nan=False) + "\n"
    if args.output:
        try:
            args.output.write_text(output, encoding="utf-8")
        except OSError as exc:
            parser.exit(2, f"Cannot write output: {exc}\n")
    else:
        print(output, end="")
    return 0 if response["status"] == "ok" else 2


if __name__ == "__main__":
    raise SystemExit(main())
