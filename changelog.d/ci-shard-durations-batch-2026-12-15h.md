# Changed

## English

- CI: **the shard table lists the 18 test files of the 2026-12-15h batch that it lacked** (3D adaptive heat, 3D homogenization, 3D Navier-Stokes GMRES, simcase flow, temperature-table conductivity and enclosure radiation tests) from local one-thread times (0.5 to 70.5 s; 1035 files, 865.1 minutes), so the shard assignment no longer counts them as the median until a CI run measures them. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **조각 시간표가 2026-12-15h 배치에서 빠져 있던 시험 파일 18개를 싣습니다**(3D 적응 열, 3D 균질화, 3D Navier-Stokes GMRES, simcase 유동, 온도표 열전도도와 enclosure 복사 시험). 로컬 한 스레드 시간(0.5~70.5초; 1035개, 865.1분)이며, CI run이 잴 때까지 조각 배정이 이들을 중앙값으로 세지 않습니다. [개발 안내](development.md#ci가-돌리는-것).
