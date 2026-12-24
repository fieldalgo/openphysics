# MCP server for AI agents

**English** | [한국어](../../locales/ko/pages/packages/simcase/mcp_server.md)

[simcase overview](overview.md)

`simcase-mcp` serves the simcase command line to AI agents as
[Model Context Protocol](https://modelcontextprotocol.io) (MCP) tools over stdio. An agent
can then check, explain, fix and run simulation documents in one folder, the workspace
root, and read exactly what the command line would print.

## Install

The server needs the official Python MCP SDK, an optional extra that the base install
does not pull in:

```sh
python -m pip install "simcase[mcp]"
```

The extra requires `mcp>=2.3,<3` (MIT). The SDK also installs an HTTP stack that this
stdio server does not use; the list of what it installs and their licenses is in
[third-party components](../../third-party.md#optional-extras). Without the extra,
`simcase` works as before, and `simcase-mcp` exits with code 2 and prints:

```text
error: the simcase MCP server needs the optional MCP SDK; install it with
    pip install "simcase[mcp]"
```

## Start

```sh
simcase-mcp --root path/to/models
```

| Option | Default | Meaning |
|---|---|---|
| `--root DIR` | the current folder | the workspace root; tools read and write only inside it |
| `--timeout S` | 120 | wall time of one call, in seconds (all tools but `simcase_run`) |
| `--run-timeout S` | 1800 | wall time of one `simcase_run` call, in seconds |
| `--max-model-bytes N` | 16777216 (16 MiB) | largest model file a tool reads |
| `--max-output-bytes N` | 8388608 (8 MiB) | largest stdout, and largest stderr, of one call |

`python -m simcase.mcp_server` is the same command. The client starts the server and
talks to it over the server's stdin and stdout; there is no network listener.

### Client configuration

Most MCP clients take a JSON `mcpServers` entry. Use absolute paths, since the client may
start the server from another folder:

```json
{
  "mcpServers": {
    "simcase": {
      "command": "/path/to/venv/bin/simcase-mcp",
      "args": ["--root", "/path/to/models"]
    }
  }
}
```

On Windows the command is `C:\\path\\to\\venv\\Scripts\\simcase-mcp.exe`. A client that
starts servers from the command line, such as Claude Code, can add it with
`claude mcp add simcase -- /path/to/venv/bin/simcase-mcp --root /path/to/models`.

## Tools

One tool per subcommand of the [command line](overview.md), with the same options and
nothing more:

| Tool | Arguments | Command line | Writes |
|---|---|---|---|
| `simcase_validate` | `model`, `json`, `strict` | `simcase validate [--json] [--strict] MODEL` | nothing |
| `simcase_explain` | `model`, `json` | `simcase explain [--json] MODEL` | nothing |
| `simcase_fix` | `model`, `in_place` | `simcase fix [--in-place] MODEL` | the model file, only with `in_place` |
| `simcase_run` | `model`, `out`, `strict`, `quiet` | `simcase run [--quiet] [--strict] [--out=OUT] MODEL` | the output folder |
| `simcase_example` | `name` (one of the examples) | `simcase example NAME` | nothing; reads no file |
| `simcase_geometry` | `model`, `component` | `simcase geometry [--component=C] MODEL` | nothing |
| `simcase_derive` | `result`, `requests`, `json` | `simcase derive [--json] RESULT REQUESTS` | section VTU files, each at its `output` relative to `RESULT` |
| `simcase_material` | `result`, `for`, `keys`, `temperature`, `wavelength`, `frequency`, `direction`, `into`, `name`, `out` | `simcase material [--for=TYPE --keys=A,B --temperature=T --wavelength=W --frequency=F --direction=D] [--into=MODEL --name=NAME --out=OUT] RESULT` | the new document `out`, only with `into` |
| `simcase_optimize` | `spec`, `out`, `json` | `simcase optimize [--json] [--out=OUT] SPEC` | the output folder, only with `out` |

`model`, `out`, `spec` (a [design optimization](optimization.md) spec), `result` (a saved results
folder) and `requests` (a JSON list of
[derived-value requests](overview.md#derived-values-probes-integrals-fluxes-and-sections)) are
paths relative to the workspace root; `into` (the document [`simcase material`](homogenization.md#use-the-result-as-a-material)
copies) is one too; `json`, `strict`, `in_place` and `quiet` are booleans
(default false). `result` of `simcase_material` may instead be a [library material](../../modeling/materials.md#put-a-library-material-into-a-document),
`physmat:<name>`, or several separated by spaces, which `for`, `keys`, `temperature`, `wavelength`, `frequency` and `direction` belong to; no file is read for it. These six,
`out`, `into`, `name` and `component` may be null. Unknown arguments are refused. Before it
starts `simcase derive`, the server reads the requests file and refuses a section `output` that
is absolute or resolves outside the workspace root.

Each call runs `python -X utf8 -P -m simcase ARGV` as a child process with the workspace
root as its working folder. The result is what that command prints, unchanged:

* the text content is stdout, followed by stderr as a second text when stderr is not
  empty;
* the structured content is `{"exit_code", "stdout", "stderr", "argv", "refusal"}`, where
  `argv` is the command line the call ran;
* `isError` is true when the exit code is not 0 (0 valid or run succeeded, 1 run failure,
  2 document errors, 3 refused only because of `strict`) or when the server refused the call.

So `simcase validate --json thermal_slab.json`, run in the workspace root, prints the
same bytes as the tool call `simcase_validate {"model": "thermal_slab.json", "json": true}`
returns. The tests check this byte for byte for every tool on the shipped examples.

## Security model

The server is meant for documents in one folder that an agent may read and change, not as
a sandbox for documents from people you do not trust.

* **One workspace root.** It is resolved once at start, symlinks followed. Every `model`
  and `out` argument must be a relative path that resolves, following symlinks and
  collapsing `..`, inside the root. Absolute paths (`/x`, `C:\x`, `C:x`, `\\server\share`),
  NUL bytes and paths that leave the root are refused before any process starts, with a
  message that names the root. The default output folder of `simcase_run`
  (`<model>_results` next to the model) is checked the same way, and so are the `result`
  folder, the `requests` file and each section `output` of `simcase_derive`, the `result`
  folder with its two files, `into` and `out` of `simcase_material`, and the model file
  a `simcase_optimize` spec names (relative to the spec; an absolute one is refused). simcase
  documents name no other files, so these checks cover what a call reads and writes.
* **No option injection.** A `model`, `spec`, `result` or `requests` that starts with `-` is
  passed as `./<path>`, `out`
  and `component` as `--out=<value>` and `--component=<value>` (`into` and `name` likewise), and an example name must
  be one of the examples. A `simcase` folder in the workspace cannot shadow the installed
  package (`-P`).
* **Limits.** The model file size, the wall time of each call (the child, and on POSIX
  every process of its session, is killed when it runs out; the call returns an error
  naming the limit), and the size of stdout and stderr (over the cap the child is killed
  and the call is refused: output is never silently cut). One call runs at a time.
* **stdio only.** No HTTP, SSE or other transport, no listener, and the server opens no
  network connection. The child inherits the server's environment.

Not covered:

* **Memory** is not limited; a run uses as much as the command line would.
* **Races.** A process that swaps a checked path for a symlink between the check and the
  child's open (TOCTOU) is not stopped. Do not share the workspace root with writers you
  do not trust.
* **Mesh limits.** The mesh limits of `simcase.mesh_limits` are not applied, because the
  command line does not apply them and the tools print what it prints.

## Limitations

* Tools only: no MCP resources, prompts, sampling, progress notifications or
  authentication. Documents are passed as paths, not as inline text.
* Tested on Linux x86_64 with CPython 3.12 and `mcp` 2.3.0. macOS and Windows are not
  tested; on Windows the timeout kills the child process only, not processes it started.
