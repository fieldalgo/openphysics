# Changed

## English

- `gmshio`: **the documentation states that a wheel launcher on PATH comes before the running Python's wheel.** A `gmsh` on PATH is run as it is, even when it is a `gmsh` wheel's launcher (another environment's `bin`/`Scripts`, or this one's behind a `python` without the module); that launcher starts PATH's `python`, and `generate` and `gmsh_version` then raise `RuntimeError` with `ModuleNotFoundError: No module named 'gmsh'`, even when the running Python has the wheel (measured on Linux, gmsh 4.15.2). Behaviour is unchanged. [gmshio](docs/packages/gmshio/overview.md#install).

## 한국어

- `gmshio`: **PATH의 휠 런처가 실행 중인 Python의 휠보다 먼저 쓰인다는 점을 문서에 적었습니다.** PATH의 `gmsh`는 `gmsh` 휠의 런처여도(다른 환경의 `bin`/`Scripts`, 또는 모듈이 없는 `python` 뒤에 있는 이 환경의 것) 그대로 실행합니다. 그 런처는 PATH의 `python`을 실행하므로, 실행 중인 Python에 휠이 있어도 `generate`와 `gmsh_version`은 `ModuleNotFoundError: No module named 'gmsh'`를 담은 `RuntimeError`를 냅니다(Linux, gmsh 4.15.2에서 측정). 동작은 그대로입니다. [gmshio](packages/gmshio/overview.md#설치).
