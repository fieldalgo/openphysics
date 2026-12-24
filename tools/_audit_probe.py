"""Probe: which files of the installed packages, programs and other distributions each test opens."""
import json
import os
import sys

OUT = os.environ.get("AUDIT_OUT")
FIRST = {"galerkin", "simcase", "physmat", "meshine", "meshloom", "gmshio", "refsol", "sipi", "openphysics", "openphysics_studio"}


def _install():
    seen, busy = set(), [False]
    path = os.path.join(OUT, f"{os.getpid()}-{os.urandom(4).hex()}.jsonl")
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)

    def note(kind, name):
        key = os.environ.get("AUDIT_TEST", "-"), kind, name
        if key not in seen:
            seen.add(key)
            os.write(fd, (json.dumps(key) + "\n").encode())

    def file(name):
        if isinstance(name, bytes):
            name = os.fsdecode(name)
        if not isinstance(name, str) or "/site-packages/" not in name:
            return
        rel = name.rsplit("/site-packages/", 1)[1]
        top = rel.split("/")[0]
        if "/__pycache__/" in "/" + rel:
            folder, _, base = rel.rpartition("/__pycache__/")
            rel = f"{folder}/{base.split('.')[0]}.py"
        base = top.split("-")[0].lower()
        if top in FIRST or (top.endswith(".dist-info") and (base in FIRST or base.startswith("galerkin"))):
            note("file", rel)
        else:
            note("other", top)

    def hook(event, args):
        if busy[0]:
            return
        busy[0] = True
        try:
            if event == "open":
                file(args[0])
            elif event == "import" and args[1]:
                file(args[1])
            elif event == "ctypes.dlopen":
                file(args[0])
            elif event in ("os.listdir", "os.scandir"):
                if isinstance(args[0], str) and "/site-packages/" in args[0]:
                    note("folder", args[0].rsplit("/site-packages/", 1)[1])
            elif event in ("subprocess.Popen", "os.exec", "os.posix_spawn"):
                command = args[1] if isinstance(args[1], (list, tuple)) else [args[1]]
                note("program", os.path.basename(str(args[0] or command[0])))
                if "/venv/bin/" in str(args[0] or command[0]):
                    note("venv-bin", os.path.basename(str(args[0] or command[0])))
        except Exception as error:
            note("error", repr(error)[:200])
        finally:
            busy[0] = False
    sys.addaudithook(hook)


if OUT:
    _install()
