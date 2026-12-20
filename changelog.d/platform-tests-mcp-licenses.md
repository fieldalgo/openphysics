# Changed

## English

- CI: **the report-only Platform tests check the MCP server and the license inventory on macOS and Windows.** Part 1 of each platform runs the simcase MCP server's tests on their own and audits its environment with `tools/check_licenses.py`; the step summary lists the native files of torch, jaxlib, ml-dtypes and pandas as known, not reviewed off Linux (pending decision), and any other error as new. The validation pins now fix `pywin32` 312 and `pywin32-ctypes` 0.2.3 on Windows only (Linux and macOS install exactly what they did before), and the license inventory records `pywin32-ctypes` (BSD-3-Clause, required by keyring on Windows). [Development and validation](docs/development.md#platform-tests-report-only).

## 한국어

- CI: **보고 전용 Platform tests가 macOS·Windows에서 MCP 서버와 라이선스 목록을 검사합니다.** 플랫폼마다 1번 부분이 simcase MCP 서버 시험을 따로 돌리고 그 환경을 `tools/check_licenses.py`로 검사합니다. step summary는 torch, jaxlib, ml-dtypes, pandas의 네이티브 파일을 Linux 밖에서 검토하지 않은 알려진 오류(결정 대기)로, 다른 오류는 새 오류로 씁니다. 검증 고정 버전은 이제 Windows에서만 `pywin32` 312와 `pywin32-ctypes` 0.2.3을 고정하며(Linux·macOS는 전과 똑같이 설치), 라이선스 목록에 `pywin32-ctypes`(BSD-3-Clause, Windows에서 keyring이 요구)를 기록합니다. [개발과 검증](development.md#플랫폼-시험보고-전용).
