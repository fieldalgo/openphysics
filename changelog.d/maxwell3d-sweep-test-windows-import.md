# Fixed

## English

- `galerkin` tests: **`test_maxwell3d_sweep.py` is collected on Windows.** It imported the POSIX-only `resource` module at the top, so on Windows pytest stopped at collection with `ModuleNotFoundError` and no test of the run's part ran. Its one memory reading (the M9 timing row, run only with `OPENPHYSICS_SWEEP_FULL=1`, which reports peak memory and asserts only the time ratio) now uses the shared `peak_rss_bytes` helper, which also gives the macOS figure in MiB instead of KiB. Thresholds and cases are unchanged.

## 한국어

- `galerkin` 시험: **Windows에서 `test_maxwell3d_sweep.py`가 수집됩니다.** 이 파일은 POSIX 전용 `resource` 모듈을 맨 위에서 불러와, Windows에서는 pytest가 `ModuleNotFoundError`로 수집 단계에서 멈추고 그 조각의 시험이 하나도 돌지 않았습니다. 유일한 메모리 측정(M9 시간 행, `OPENPHYSICS_SWEEP_FULL=1`일 때만 돌고 최대 메모리를 보고만 하며 시간 비만 단언)이 이제 공용 도우미 `peak_rss_bytes`를 쓰고, macOS 값도 KiB가 아니라 MiB로 나옵니다. 기준과 사례는 그대로입니다.
