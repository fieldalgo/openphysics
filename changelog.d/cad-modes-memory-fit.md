# Changed

## English

- `simcase` Studio CAD: a natural-frequency study's memory and time are now fitted on measured runs
  ([version 17 section 6](docs/packages/simcase/cad_document_v17.md#6-size-memory-and-time)). Before the factorization
  the count refuses where what the run holds plus 13.4 bytes per counted entry is above the run's limit, the smallest of
  every measured run, so that no part that fits is refused; a part it lets through can still stop at the watchdog.
  Before meshing a study is refused at 145 MB plus 1.803 MB (element order 1) or 57.14 MB (order 2) per 1,000
  tetrahedra, advised at 145 MB plus 10.095 or 109.88 MB, and its time is 2.2 s plus 0.281 or 1.885 s per 1,000
  tetrahedra. The data file is `tests/simcase/data/cad_memory_modes.json`.

## 한국어

- `simcase` Studio CAD: 고유 진동수 스터디의 메모리와 시간을 이제 잰 실행에 맞춥니다
  ([버전 17 6절](packages/simcase/cad_document_v17.md#6-크기-메모리-시간)). 분해 전에 셈은 실행이 지닌 메모리에 센 항
  하나마다 13.4바이트를 더한 값이 실행의 한도를 넘으면 거절합니다. 이 값은 모든 잰 실행 가운데 가장 작은 값이므로 들어가는
  부품은 거절하지 않습니다. 셈이 통과시킨 부품도 감시에서 멈출 수 있습니다. 메시 전에는 145 MB에 사면체 1,000개마다
  1.803 MB(요소 차수 1) 또는 57.14 MB(차수 2)를 더한 값에서 거절하고, 145 MB에 1,000개마다 10.095 또는 109.88 MB를 더한
  값을 알려 주며, 시간은 2.2초에 1,000개마다 0.281초 또는 1.885초를 더한 값입니다. 자료 파일은 `tests/simcase/data/cad_memory_modes.json`입니다.
