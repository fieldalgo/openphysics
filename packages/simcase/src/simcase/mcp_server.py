# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""MCP server for AI agents: the simcase command line as Model Context Protocol tools.

``simcase-mcp [--root DIR]`` serves eight tools over stdio, one per subcommand of the
``simcase`` command line, with the same options: ``simcase_validate``, ``simcase_explain``,
``simcase_fix``, ``simcase_run``, ``simcase_example``, ``simcase_geometry``, ``simcase_derive``
and ``simcase_optimize``. Each call
runs ``python -X utf8 -P -m simcase <argv>`` as a child process in the workspace root, so a
tool returns exactly the bytes the command line prints, and a call over its time limit is
killed.

Security model (docs/packages/simcase/mcp_server.md):

* One workspace root, resolved once at start. Every path argument is relative and must
  resolve, following symlinks, inside it; absolute paths, drive paths and NUL bytes are
  refused before any process starts.
* Argument values never become options: a path that starts with ``-`` is passed as
  ``./<path>``, ``out`` and ``component`` as ``--out=<v>`` and ``--component=<v>``, and an
  example name must be one of the examples.
* Limits: the model file size, the wall time of a call (``run`` has its own), the captured
  output (over the cap the call is refused, never truncated) and one call at a time.
* stdio transport only; the server opens no network connection.

The SDK is the optional extra ``simcase[mcp]``. This module imports it only in
:func:`main`, so ``import simcase.mcp_server`` and the tool logic work without it, and the
entry point says how to install it when it is missing.
"""

from __future__ import annotations

import argparse
import json
import os
import signal
import subprocess
import sys
import threading
from dataclasses import dataclass
from pathlib import Path, PurePosixPath, PureWindowsPath

#: what the entry point prints, and exits 2 with, when the SDK is not installed
INSTALL_HINT = ('error: the simcase MCP server needs the optional MCP SDK; install it with\n'
                '    pip install "simcase[mcp]"')

MAX_MODEL_BYTES = 16 * 2**20        #: largest model file a tool reads
MAX_OUTPUT_BYTES = 8 * 2**20        #: largest stdout, and largest stderr, a call may print
TIMEOUT = 120.0                     #: wall time of a call, in seconds (all tools but run)
RUN_TIMEOUT = 1800.0                #: wall time of simcase_run, in seconds

_MODEL = {"type": "string", "description": "the document's path, relative to the workspace root"}


def _flag(text: str) -> dict:
    return {"type": "boolean", "default": False, "description": text}


def example_names() -> list[str]:
    from .examples import EXAMPLES
    return sorted(EXAMPLES)


def tool_specs() -> list[dict]:
    """The nine tools: name, description, JSON input schema and behaviour hints."""
    def tool(name, description, properties, required, read_only):
        return {"name": name, "description": description,
                "inputSchema": {"type": "object", "properties": properties, "required": required,
                                "additionalProperties": False},
                "readOnly": read_only}
    return [
        tool("simcase_validate",
             "Check a simulation document and print its summary and diagnostics (simcase validate). "
             "Exit code 0 valid, 2 document errors, 3 refused only because of strict.",
             {"model": _MODEL,
              "json": _flag("print the result as JSON (--json)"),
              "strict": _flag("refuse unacknowledged warnings of a format 0.3 document (--strict)")},
             ["model"], True),
        tool("simcase_explain",
             "List every input of a format 0.3 document with its authored text and SI value (simcase explain).",
             {"model": _MODEL, "json": _flag("print the rows as JSON (--json)")},
             ["model"], True),
        tool("simcase_fix",
             "Apply the value-preserving fixes of a format 0.3 document (simcase fix). Prints the fixed "
             "document; with in_place it rewrites the file instead.",
             {"model": _MODEL, "in_place": _flag("rewrite the model file (--in-place)")},
             ["model"], False),
        tool("simcase_run",
             "Run a document end to end and write its results folder (simcase run). Exit code 0 success, "
             "1 run failure, 2 document errors, 3 refused only because of strict.",
             {"model": _MODEL,
              "out": {"type": ["string", "null"], "default": None,
                      "description": "output folder relative to the workspace root (--out); "
                                     "default <model>_results next to the model"},
              "strict": _flag("refuse a format 0.3 document with unacknowledged warnings (--strict)"),
              "quiet": _flag("print less (--quiet)")},
             ["model"], False),
        tool("simcase_example",
             "Print an example document (simcase example). Reads no file.",
             {"name": {"type": "string", "enum": example_names(), "description": "the example's name"}},
             ["name"], True),
        tool("simcase_geometry",
             "Print the region complex of a version 1 geometry document (simcase geometry), a diagnostic.",
             {"model": _MODEL,
              "component": {"type": ["string", "null"], "default": None,
                            "description": "component name (--component); default the only one"}},
             ["model"], True),
        tool("simcase_derive",
             "Evaluate derived values (probes, integrals, averages, extrema, fluxes, sections) on a saved "
             "results folder (simcase derive). Exit code 0 success, 2 refused request or unreadable input.",
             {"result": {"type": "string", "description": "results folder relative to the workspace root"},
              "requests": {"type": "string",
                           "description": "JSON file of requests (as in results.derived) relative to the root"},
              "json": _flag("print the values as JSON (--json)")},
             ["result", "requests"], False),
        tool("simcase_material",
             "Print a library material (physmat:<name>, with for), or the saved result of a 3D homogenization "
             "document, as a materials entry of another document, or write a copy of a document with it added "
             "(simcase material). Exit code 0 success, 2 a record or cell that does not give the material, a missing "
             "condition or unreadable input. into, name and out go together.",
             {"result": {"type": "string",
                         "description": "physmat:<name>, or several separated by spaces, or a results folder relative to "
                                        "the workspace root"},
              "for": {"type": ["string", "null"], "default": None,
                      "description": "the physics type whose properties to take from the library (--for)"},
              "keys": {"type": ["string", "null"], "default": None,
                       "description": "only these of the properties it reads, separated by commas (--keys)"},
              "temperature": {"type": ["string", "null"], "default": None,
                              "description": "where to read what depends on temperature, such as 350 K (--temperature)"},
              "wavelength": {"type": ["string", "null"], "default": None,
                             "description": "vacuum wavelength of a refractive index, such as 1550 nm (--wavelength)"},
              "frequency": {"type": ["string", "null"], "default": None,
                            "description": "frequency of a permittivity or loss tangent, such as 1 GHz (--frequency)"},
              "direction": {"type": ["string", "null"], "default": None,
                            "description": "the record's own word, such as in_plane: take a directed value as isotropic "
                                           "(--direction)"},
              "into": {"type": ["string", "null"], "default": None,
                       "description": "the document to copy with the material added (--into); default none: print"},
              "name": {"type": ["string", "null"], "default": None,
                       "description": "the material's name in that document (--name)"},
              "out": {"type": ["string", "null"], "default": None,
                      "description": "the new document file relative to the workspace root (--out)"}},
             ["result"], False),
        tool("simcase_optimize",
             "Run a design optimization spec (simcase optimize): document parameters as bounded variables, "
             "summary values as objective and constraints. The spec's model path is relative to the spec. "
             "Exit code 0 converged, 1 not converged, infeasible or a failed run, 2 refused spec.",
             {"spec": {"type": "string", "description": "the spec's path, relative to the workspace root"},
              "out": {"type": ["string", "null"], "default": None,
                      "description": "folder for optimization.json and the optimum's model.json (--out); "
                                     "default none"},
              "json": _flag("print the result as JSON (--json)")},
             ["spec"], False),
    ]


class Refusal(Exception):
    """A call the server refuses before starting a process."""


@dataclass
class Outcome:
    """What one tool call gave: the child's exit code and output bytes, or a refusal."""
    argv: list[str] | None = None
    exit_code: int | None = None
    stdout: bytes = b""
    stderr: bytes = b""
    refusal: str | None = None
    pid: int | None = None          #: the child's process id (its process group on POSIX)

    @property
    def is_error(self) -> bool:
        return self.refusal is not None or self.exit_code != 0

    def texts(self) -> list[str]:
        """The text contents: the refusal, or stdout then stderr when stderr is not empty."""
        if self.refusal is not None:
            return [self.refusal]
        texts = [self.stdout.decode("utf-8")]
        if self.stderr:
            texts.append(self.stderr.decode("utf-8"))
        return texts

    def structured(self) -> dict:
        return {"exit_code": self.exit_code, "stdout": self.stdout.decode("utf-8"),
                "stderr": self.stderr.decode("utf-8"), "argv": self.argv, "refusal": self.refusal}


def _is_absolute(text: str) -> bool:
    win = PureWindowsPath(text)
    return (PurePosixPath(text).is_absolute() or win.is_absolute() or bool(win.drive)
            or text.startswith(("/", "\\")))


class Workspace:
    """The workspace root, its path checks and its limits; :meth:`call` runs one tool."""

    def __init__(self, root, *, timeout: float = TIMEOUT, run_timeout: float = RUN_TIMEOUT,
                 max_model_bytes: int = MAX_MODEL_BYTES, max_output_bytes: int = MAX_OUTPUT_BYTES,
                 python: str | None = None):
        root = Path(root).resolve(strict=True)
        if not root.is_dir():
            raise NotADirectoryError(f"the workspace root is not a folder: {root}")
        self.root = root
        self.timeout = float(timeout)
        self.run_timeout = float(run_timeout)
        self.max_model_bytes = int(max_model_bytes)
        self.max_output_bytes = int(max_output_bytes)
        self.python = python or sys.executable
        self._lock = threading.Lock()
        self._examples = frozenset(example_names())

    # -- path checks ------------------------------------------------------------------------------

    def _inside(self, value, what: str) -> Path:
        if not isinstance(value, str) or not value:
            raise Refusal(f"{what} must be a non-empty relative path")
        if "\x00" in value:
            raise Refusal(f"{what} contains a NUL byte")
        if _is_absolute(value):
            raise Refusal(f"{what} must be relative to the workspace root {self.root}; got an absolute path")
        resolved = (self.root / value).resolve()
        if resolved != self.root and not resolved.is_relative_to(self.root):
            raise Refusal(f"{what} {value!r} resolves outside the workspace root {self.root}")
        return resolved

    def model_argument(self, value, what: str = "model") -> str:
        """Check a model path and return it as the command line gets it."""
        resolved = self._inside(value, what)
        if not resolved.exists():
            raise Refusal(f"{what} {value!r} does not exist in the workspace root {self.root}")
        if not resolved.is_file():
            raise Refusal(f"{what} {value!r} is not a file")
        size = resolved.stat().st_size
        if size > self.max_model_bytes:
            raise Refusal(f"{what} {value!r} has {size} bytes; the limit is {self.max_model_bytes}")
        return "./" + value if value.startswith("-") else value

    def derive_arguments(self, arguments) -> list[str]:
        """The results folder and requests file of ``simcase_derive``; a section's ``output`` (relative to
        the results folder) must stay inside the workspace too."""
        result = self._inside(arguments["result"], "result")
        if not result.is_dir():
            raise Refusal(f"result {arguments['result']!r} is not a folder in the workspace root {self.root}")
        requests = self._inside(arguments["requests"], "requests")
        if not requests.is_file():
            raise Refusal(f"requests {arguments['requests']!r} is not a file in the workspace root {self.root}")
        size = requests.stat().st_size
        if size > self.max_model_bytes:
            raise Refusal(f"requests {arguments['requests']!r} has {size} bytes; the limit is {self.max_model_bytes}")
        try:
            raw = json.loads(requests.read_text(encoding="utf-8"))
        except (UnicodeDecodeError, ValueError):
            raw = None                                   # the command line reports it
        for entry in raw if isinstance(raw, list) else []:
            output = entry.get("output") if isinstance(entry, dict) else None
            if isinstance(output, str) and output:
                if _is_absolute(output):
                    raise Refusal(f"section output {output!r} must be relative to the results folder")
                self._inside((Path(arguments["result"]) / output).as_posix(), "section output")
        dash = lambda text: "./" + text if text.startswith("-") else text   # noqa: E731
        return [dash(arguments["result"]), dash(arguments["requests"])]

    def material_arguments(self, arguments) -> list[str]:
        """The library name or results folder of ``simcase_material``, and the document and new file it may name."""
        if not (isinstance(arguments["result"], str) and arguments["result"].startswith("physmat:")):
            folder = self._inside(arguments["result"], "result")
            if not folder.is_dir():
                raise Refusal(f"result {arguments['result']!r} is not a folder in the workspace root {self.root}")
            for name in ("summary.json", "fields.npz"):          # a link in the folder could lead out
                self._inside((Path(arguments["result"]) / name).as_posix(), f"result file {name}")
        elif "\x00" in arguments["result"]:
            raise Refusal("result contains a NUL byte")
        extra = []
        for option in ("for", "keys", "temperature", "wavelength", "frequency", "direction"):
            if arguments.get(option) is not None:
                if "\x00" in arguments[option]:
                    raise Refusal(f"{option} contains a NUL byte")
                extra.append(f"--{option}={arguments[option]}")
        if arguments.get("into") is not None:
            extra.append(f"--into={self.model_argument(arguments['into'], 'into')}")
        if arguments.get("name") is not None:
            if "\x00" in arguments["name"]:
                raise Refusal("name contains a NUL byte")
            extra.append(f"--name={arguments['name']}")
        if arguments.get("out") is not None:
            extra.append(f"--out={self.out_argument(arguments['out'])}")
        result = arguments["result"]
        if result.startswith("physmat:"):
            names = result.split()
            if not all(n.startswith("physmat:") for n in names):
                raise Refusal(f"result {result!r}: every library material is written physmat:<name>")
            return [*extra, *names]
        return [*extra, "./" + result if result.startswith("-") else result]

    def spec_argument(self, value) -> str:
        """Check an optimization spec and the model file it names, which must be in the root too."""
        argument = self.model_argument(value, "spec")
        try:
            spec = json.loads((self.root / value).read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, ValueError):
            return argument                     # the command line refuses it and says why
        model = spec.get("model") if isinstance(spec, dict) else None
        if isinstance(model, str):
            if "\x00" in model or _is_absolute(model):
                raise Refusal(f"spec model {model!r} must be relative to the spec, inside the workspace root "
                              f"{self.root}")
            self.model_argument(str(PurePosixPath(Path(value).parent.as_posix()) / model), "spec model")
        return argument

    def out_argument(self, value) -> str:
        self._inside(value, "out")
        return value

    # -- tools ------------------------------------------------------------------------------------

    def argv(self, name: str, arguments) -> tuple[list[str], float]:
        """The command line of one call and its time limit, or :class:`Refusal`."""
        if not isinstance(arguments, dict):
            raise Refusal("the arguments must be an object")
        spec = next((s for s in tool_specs() if s["name"] == name), None)
        if spec is None:
            raise Refusal(f"unknown tool {name!r}")
        schema = spec["inputSchema"]
        unknown = sorted(set(arguments) - set(schema["properties"]))
        if unknown:
            raise Refusal(f"{name}: unknown argument(s) {', '.join(unknown)}")
        missing = [key for key in schema["required"] if key not in arguments]
        if missing:
            raise Refusal(f"{name}: missing argument(s) {', '.join(missing)}")
        for key, value in arguments.items():
            kind = schema["properties"][key]["type"]
            if kind == "boolean" and not isinstance(value, bool):
                raise Refusal(f"{name}: {key} must be true or false")
            if kind == ["string", "null"] and value is not None and not isinstance(value, str):
                raise Refusal(f"{name}: {key} must be a string or null")
        flag = lambda key, option: [option] if arguments.get(key, False) else []   # noqa: E731
        if name == "simcase_example":
            example = arguments["name"]
            if not isinstance(example, str) or example not in self._examples:
                raise Refusal(f"unknown example {example!r}; one of: {', '.join(sorted(self._examples))}")
            return ["example", example], self.timeout
        if name == "simcase_derive":
            return ["derive", *flag("json", "--json"), *self.derive_arguments(arguments)], self.run_timeout
        if name == "simcase_material":
            return ["material", *self.material_arguments(arguments)], self.timeout
        if name == "simcase_optimize":
            spec = self.spec_argument(arguments["spec"])
            out = arguments.get("out")
            extra = [] if out is None else [f"--out={self.out_argument(out)}"]
            return ["optimize", *flag("json", "--json"), *extra, spec], self.run_timeout
        model = self.model_argument(arguments["model"])
        if name == "simcase_validate":
            return ["validate", *flag("json", "--json"), *flag("strict", "--strict"), model], self.timeout
        if name == "simcase_explain":
            return ["explain", *flag("json", "--json"), model], self.timeout
        if name == "simcase_fix":
            return ["fix", *flag("in_place", "--in-place"), model], self.timeout
        if name == "simcase_geometry":
            component = arguments.get("component")
            extra = [] if component is None else [f"--component={component}"]
            return ["geometry", *extra, model], self.timeout
        # simcase_run: the CLI's default folder is checked too, since a symlink there could lead out
        out = arguments.get("out")
        if out is None:
            given = Path(arguments["model"])
            self.out_argument(str(given.with_suffix("").with_name(given.stem + "_results")))
            extra = []
        else:
            extra = [f"--out={self.out_argument(out)}"]
        return ["run", *flag("quiet", "--quiet"), *flag("strict", "--strict"), *extra, model], self.run_timeout

    def call(self, name: str, arguments) -> Outcome:
        """Run one tool call; one at a time."""
        try:
            argv, limit = self.argv(name, arguments)
        except Refusal as exc:
            return Outcome(refusal=f"refused: {exc}")
        with self._lock:
            return self._execute(argv, limit)

    def command(self, argv: list[str]) -> list[str]:
        return [self.python, "-X", "utf8", "-P", "-m", "simcase", *argv]

    def _execute(self, argv: list[str], limit: float) -> Outcome:
        env = dict(os.environ, PYTHONUTF8="1")
        kwargs = {"start_new_session": True} if os.name != "nt" else \
            {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
        proc = subprocess.Popen(self.command(argv), cwd=self.root, env=env, stdin=subprocess.DEVNULL,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, **kwargs)
        buffers = {"stdout": bytearray(), "stderr": bytearray()}
        overflow: list[str] = []

        def drain(stream, key):
            while chunk := stream.read(65536):
                buffers[key] += chunk
                if len(buffers[key]) > self.max_output_bytes and not overflow:
                    overflow.append(key)
                    _kill(proc)

        threads = [threading.Thread(target=drain, args=(proc.stdout, "stdout"), daemon=True),
                   threading.Thread(target=drain, args=(proc.stderr, "stderr"), daemon=True)]
        for thread in threads:
            thread.start()
        try:
            code = proc.wait(timeout=limit)
            timed_out = False
        except subprocess.TimeoutExpired:
            _kill(proc)
            code = proc.wait()
            timed_out = True
        for thread in threads:
            thread.join()
        proc.stdout.close()
        proc.stderr.close()
        if timed_out:
            return Outcome(argv=argv, pid=proc.pid, refusal=f"refused: simcase {argv[0]} exceeded its time "
                                                             f"limit of {limit:g} s and was stopped")
        if overflow:
            return Outcome(argv=argv, pid=proc.pid, refusal=f"refused: simcase {argv[0]} printed more than "
                                                             f"{self.max_output_bytes} bytes on {overflow[0]} "
                                                             "and was stopped")
        out, err = bytes(buffers["stdout"]), bytes(buffers["stderr"])
        try:
            out.decode("utf-8")
            err.decode("utf-8")
        except UnicodeDecodeError:
            return Outcome(argv=argv, pid=proc.pid,
                           refusal=f"refused: simcase {argv[0]} printed bytes that are not UTF-8")
        return Outcome(argv=argv, exit_code=code, stdout=out, stderr=err, pid=proc.pid)


def _kill(proc: subprocess.Popen) -> None:
    """Stop the child and, on POSIX, every process of its session."""
    try:
        if os.name != "nt":
            os.killpg(proc.pid, signal.SIGKILL)
        else:
            proc.kill()
    except (ProcessLookupError, PermissionError, OSError):
        pass


# -- the MCP server --------------------------------------------------------------------------------

INSTRUCTIONS = ("Tools for simcase, the JSON simulation document runner of OpenPhysics. Paths are relative "
                "to the workspace root the server was started in; nothing outside it is read or written. "
                "Each tool returns what the simcase command line prints: stdout as the first text, stderr "
                "as the second when not empty, and the exit code in the structured result.")


def _server(workspace: Workspace):
    import anyio
    from mcp import types
    from mcp.server.lowlevel import Server

    def to_tool(spec):
        hints = types.ToolAnnotations(read_only_hint=spec["readOnly"], destructive_hint=False,
                                      idempotent_hint=spec["readOnly"], open_world_hint=False)
        return types.Tool(name=spec["name"], description=spec["description"], input_schema=spec["inputSchema"],
                          annotations=hints)

    tools = [to_tool(spec) for spec in tool_specs()]

    async def list_tools(ctx, params):
        return types.ListToolsResult(tools=tools)

    async def call_tool(ctx, params):
        outcome = await anyio.to_thread.run_sync(workspace.call, params.name, params.arguments or {})
        return types.CallToolResult(content=[types.TextContent(type="text", text=t) for t in outcome.texts()],
                                    structured_content=outcome.structured(), is_error=outcome.is_error)

    return Server("simcase", version=_version(), instructions=INSTRUCTIONS,
                  on_list_tools=list_tools, on_call_tool=call_tool)


def _version() -> str:
    from importlib.metadata import PackageNotFoundError, version
    try:
        return version("simcase")
    except PackageNotFoundError:
        return ""


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="simcase-mcp",
                                 description="serve the simcase command line as MCP tools over stdio")
    ap.add_argument("--root", default=".", help="workspace root; tools read and write only inside it "
                                                 "(default: the current folder)")
    ap.add_argument("--timeout", type=float, default=TIMEOUT, help=f"seconds per call (default {TIMEOUT:g})")
    ap.add_argument("--run-timeout", type=float, default=RUN_TIMEOUT,
                    help=f"seconds per simcase_run call (default {RUN_TIMEOUT:g})")
    ap.add_argument("--max-model-bytes", type=int, default=MAX_MODEL_BYTES,
                    help=f"largest model file (default {MAX_MODEL_BYTES})")
    ap.add_argument("--max-output-bytes", type=int, default=MAX_OUTPUT_BYTES,
                    help=f"largest stdout or stderr of a call (default {MAX_OUTPUT_BYTES})")
    args = ap.parse_args(argv)
    for name in ("timeout", "run_timeout", "max_model_bytes", "max_output_bytes"):
        if not getattr(args, name) > 0:
            ap.error(f"--{name.replace('_', '-')} must be positive")
    try:
        import mcp.server.stdio  # noqa: F401
    except ImportError:
        print(INSTALL_HINT, file=sys.stderr)
        return 2
    try:
        workspace = Workspace(args.root, timeout=args.timeout, run_timeout=args.run_timeout,
                              max_model_bytes=args.max_model_bytes, max_output_bytes=args.max_output_bytes)
    except OSError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    import anyio
    from mcp.server.stdio import stdio_server

    async def serve():
        server = _server(workspace)
        async with stdio_server() as (read_stream, write_stream):
            await server.run(read_stream, write_stream, server.create_initialization_options())

    anyio.run(serve)
    return 0


if __name__ == "__main__":
    sys.exit(main())
