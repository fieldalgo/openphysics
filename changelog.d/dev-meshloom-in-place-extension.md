# Changed

## English

- Development guide: **meshloom's in-place extension can hide a newer build.** The editable install places the compiled kernel next to its sources, and tests run in-process from the repository root import it even when a newer wheel is installed; rebuild it after changing `rust/`. Child-process tests and `python -I` scripts use the installed one. [Development guide](docs/development.md#environment).

## 한국어

- 개발 안내: **meshloom이 소스 옆에 둔 확장 모듈이 더 새 빌드를 가릴 수 있습니다.** editable 설치는 컴파일된 커널을 소스 옆에 두고, 저장소 루트에서 같은 프로세스로 도는 시험은 더 새 wheel이 설치돼 있어도 그것을 import합니다. `rust/`를 바꾼 뒤에는 다시 빌드하세요. 자식 프로세스 시험과 `python -I` 스크립트는 설치된 것을 씁니다. [개발 안내](development.md#환경).
