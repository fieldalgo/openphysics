# Fixed

## English

- `gmshio`: **a `gmsh` wheel launcher on PATH runs with the Python installed beside it.** The launcher (`#!/usr/bin/env python`, or `gmsh.bat` on Windows) starts whichever `python` PATH gives; with another environment's `bin`/`Scripts` on PATH behind a `python` without the module, `generate` and `gmsh_version` raised `RuntimeError` with `ModuleNotFoundError: No module named 'gmsh'`, even when the running Python had the wheel (measured on Linux, gmsh 4.15.2). `gmsh_command()` now recognises the launcher by its text and returns `[<bin>/python, <bin>/gmsh]` (Windows: `Scripts\python.exe` or the `python.exe` above it, bypassing `gmsh.bat`); with no Python beside it, the running Python's wheel when it has one; otherwise the launcher as before. `GMSH_EXECUTABLE` and `find_gmsh()` are unchanged. A remaining failure for want of the module now says what to do. Windows is checked only by CI. [gmshio](docs/packages/gmshio/overview.md#install).

## 한국어

- `gmshio`: **PATH의 `gmsh` 휠 런처를 그 옆에 설치된 Python으로 실행합니다.** 런처(`#!/usr/bin/env python`, Windows는 `gmsh.bat`)는 PATH가 주는 `python`을 실행합니다. 다른 환경의 `bin`/`Scripts`가 모듈이 없는 `python` 뒤에 PATH에 있으면, 실행 중인 Python에 휠이 있어도 `generate`와 `gmsh_version`이 `ModuleNotFoundError: No module named 'gmsh'`를 담은 `RuntimeError`를 냈습니다(Linux, gmsh 4.15.2에서 측정). 이제 `gmsh_command()`는 런처를 내용으로 알아보고 `[<bin>/python, <bin>/gmsh]`를 돌려줍니다(Windows는 `Scripts\python.exe` 또는 그 위의 `python.exe`이며 `gmsh.bat`을 거치지 않음). 옆에 Python이 없으면 실행 중인 Python에 휠이 있을 때 그 휠을, 아니면 전처럼 런처를 돌려줍니다. `GMSH_EXECUTABLE`과 `find_gmsh()`는 그대로입니다. 그래도 모듈이 없어 실패하면 할 일을 알려 줍니다. Windows는 CI로만 확인합니다. [gmshio](packages/gmshio/overview.md#설치).
