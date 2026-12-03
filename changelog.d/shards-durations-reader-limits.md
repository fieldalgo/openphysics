# Changed

## English

- CI: **the shard table lists the reader-limit test files.** `tools/shards/durations.json` adds the pull request run of #554 (Validate packages 46883631284) and the main run 47023515359 after it, the first eighteen-part run in the table, to the runs it keeps each file's slowest time over: 616 files, 393.8 minutes, 21.9 minutes per eighteenth by the table. The five new test files of #554 take 0.1 to 6.9 s; `tests/galerkin/test_transient_heat3d_factorizations.py` is still taken only from runs after its fixture fix, now 30.8 s. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **shard 표가 읽기 한계 시험 파일을 담습니다.** `tools/shards/durations.json`이 파일마다 가장 느린 시간을 남기는 실행에 #554의 pull request 실행(Validate packages 46883631284)과 그 뒤 main 실행 47023515359(표에서 열여덟 부분으로 돈 첫 실행)를 더합니다. 파일 616개, 393.8분, 표 기준 18분의 1마다 21.9분입니다. #554의 새 시험 파일 다섯 개는 0.1~6.9초 걸리며, `tests/galerkin/test_transient_heat3d_factorizations.py`는 여전히 픽스처 수정 뒤의 실행에서만 가져와 이제 30.8초입니다. [개발 안내](development.md#ci가-돌리는-것).
