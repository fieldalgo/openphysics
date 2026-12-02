# Fixed

## English

- CI: **the installed-platform consumers deselect the mesh process file's docs check.** `tests/simcase/test_studio_mesh3d_process.py` gained a check that the meshing-time pages (EN and KO) state its constants; it reads `docs/` beside the checkout's `tests/`, which the flat copy of `tools/check_platform_install.py` does not have, so the consumers step failed with `FileNotFoundError`. The step now deselects that one test by keyword, with its reason, as it already does for the cavity consumer's Studio check; the source suite and the installed-tests parts, which copy `docs/`, still run it. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **설치 플랫폼 소비자 단계가 메시 프로세스 파일의 문서 검사를 선택에서 뺍니다.** `tests/simcase/test_studio_mesh3d_process.py`에 메시 시간 문서(EN과 KO)가 그 상수를 적는지 보는 검사가 더해졌습니다. 이 검사는 체크아웃의 `tests/` 옆 `docs/`를 읽는데, `tools/check_platform_install.py`의 평평한 사본에는 그것이 없어 소비자 단계가 `FileNotFoundError`로 실패했습니다. 이제 그 단계는 cavity 소비자의 Studio 검사에서 이미 하듯이 그 시험 하나를 이유와 함께 키워드로 빼며, `docs/`를 복사하는 소스 시험과 설치 시험 부분은 계속 그 검사를 돌립니다. [개발 안내](development.md#ci가-돌리는-것).
