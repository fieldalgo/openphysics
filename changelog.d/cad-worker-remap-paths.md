# Changed

## English

- Studio CAD worker build: **no path of the building machine stays in the executable.** `tools/studio_cad/build.py` passes `--remap-path-prefix` for the cargo home, the toolchain's sysroot, the SolidCraft checkout, its target directory and `tools/studio_cad` to every crate and to the worker (through `CARGO_ENCODED_RUSTFLAGS`), so panic locations name `/cargo`, `/rust`, `/solidcraft`, `/target` and `/openphysics/tools/studio_cad` instead. Only those strings change, not the code. [Third-party software](docs/third-party.md#source-built-executable).

## 한국어

- Studio CAD 작업자 빌드: **빌드한 기계의 경로가 실행 파일에 남지 않습니다.** `tools/studio_cad/build.py`가 cargo 홈, 도구 모음의 sysroot, SolidCraft 체크아웃, 그 target 디렉터리, `tools/studio_cad`에 대한 `--remap-path-prefix`를 모든 크레이트와 작업자에 넘깁니다(`CARGO_ENCODED_RUSTFLAGS`). 그래서 panic 위치는 `/cargo`, `/rust`, `/solidcraft`, `/target`, `/openphysics/tools/studio_cad`로 적힙니다. 바뀌는 것은 그 문자열뿐이고 코드는 같습니다. [제3자 소프트웨어](third-party.md#소스에서-빌드하는-실행-파일).
