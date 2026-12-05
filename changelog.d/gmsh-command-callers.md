# Fixed

## English

- Tests: **the tests that start Gmsh themselves run the `gmsh` wheel when its environment is not on PATH.** `tests/meshine/test_meshine_msh_names.py`, `tests/galerkin/test_mesh_io.py` and `tests/galerkin/test_galerkin_msh_names.py` ran `gmshio.find_gmsh()`'s path as a program; for the wheel that is its launcher, which starts whichever `python` PATH gives. With the wheel (gmsh 4.15.2) in a virtual environment whose `bin` was not on PATH, 25 of their cases failed with `ModuleNotFoundError: No module named 'gmsh'`; they now run `gmshio.gmsh_command()` and all 252 cases pass with or without that PATH entry. `studies/geometry3d_slice6_reference_values.py` still needs the environment on PATH: it generates hash-pinned reference records and changes with their next regeneration. [Development guide](docs/development.md#environment).

## 한국어

- 시험: **Gmsh를 직접 시작하는 시험이 환경이 PATH에 없어도 `gmsh` 휠을 실행합니다.** `tests/meshine/test_meshine_msh_names.py`, `tests/galerkin/test_mesh_io.py`, `tests/galerkin/test_galerkin_msh_names.py`는 `gmshio.find_gmsh()`의 경로를 프로그램으로 실행했습니다. 휠이면 그 경로는 PATH가 주는 `python`을 실행하는 런처입니다. 휠(gmsh 4.15.2)을 `bin`이 PATH에 없는 가상 환경에 두면 이 시험의 25건이 `ModuleNotFoundError: No module named 'gmsh'`로 실패했습니다. 이제 `gmshio.gmsh_command()`를 실행하며, 그 PATH 항목이 있든 없든 252건이 모두 통과합니다. `studies/geometry3d_slice6_reference_values.py`는 해시로 고정된 기준값 기록을 만드는 생성기라 다음 재생성 때 바꾸며, 그때까지 환경이 PATH에 있어야 합니다. [개발 안내](development.md#환경).
