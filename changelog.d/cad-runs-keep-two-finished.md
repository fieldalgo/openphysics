# Changed

## English

- `simcase` Studio: **the CAD run server keeps the records of the last two finished runs, not ten.** A finished run keeps its whole record, maps included: 43.8 MB at TR4's finest level, so ten held about 0.6–0.7 GB outside the budget of kept results. Studio reads a finished run's record once, when its poll sees it done, and works on its own copy afterwards. Runs are now also trimmed when one finishes, so no more than two are ever held. With two clients, a run's record can be dropped before its client reads it if the other client finishes two runs in between. [Stage 7d-2](docs/packages/simcase/cad_stage7d2.md#6-when-a-stage-cannot-be-reused).

## 한국어

- `simcase` Studio: **CAD 실행 서버가 끝난 실행의 기록을 열 개가 아니라 마지막 두 개만 지킵니다.** 끝난 실행은 지도까지 포함한 기록 전체를 지킵니다. TR4의 가장 촘촘한 수준에서 43.8 MB이므로, 열 개면 지킨 결과의 예산 밖에서 약 0.6–0.7 GB를 차지했습니다. Studio는 끝난 실행의 기록을 폴링이 끝났음을 볼 때 한 번 읽고, 그 뒤로는 자기 사본으로 작업합니다. 이제 실행이 끝날 때도 정리하므로 두 개를 넘게 지키는 일이 없습니다. 클라이언트가 둘이면, 한 클라이언트가 그 사이에 실행을 두 번 끝낼 경우 다른 클라이언트의 기록이 읽히기 전에 버려질 수 있습니다. [단계 7d-2](packages/simcase/cad_stage7d2.md#6-단계를-다시-쓸-수-없을-때).
