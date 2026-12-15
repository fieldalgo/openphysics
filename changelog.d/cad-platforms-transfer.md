# Changed

## English

- **CAD on macOS and Windows also runs five stage 7d transfer cases.** `TR1`, `TR3a`, `TR6`, `TR7` and `TR8` of `tests/simcase/test_cad_transfer_runner.py` now run on macOS and Windows as well as Linux: an interpolation, a conservative projection, nodes outside the source mesh within the limit, the `CAD_TRANSFER` refusal, and version 14 records reproduced to the bit. The job now expects 37 tests. [Development](docs/development.md#cad-on-macos-and-windows).

## 한국어

- **macOS·Windows의 CAD 워크플로가 7d단계 전달 사례 다섯 개도 돌립니다.** `tests/simcase/test_cad_transfer_runner.py`의 `TR1`, `TR3a`, `TR6`, `TR7`, `TR8`가 이제 Linux뿐 아니라 macOS와 Windows에서도 돕니다: 보간, 보존 투영, 한도 안에서 원천 메시 밖에 있는 절점, `CAD_TRANSFER` 거부, 버전 14 기록의 비트 단위 재현입니다. 이 job은 이제 시험 37개를 기대합니다. [개발](development.md#macoswindows의-cad).
