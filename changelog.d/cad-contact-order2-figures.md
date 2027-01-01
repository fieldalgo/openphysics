# Changed

## English

- simcase: **An order 2 contact run's memory without a factor and its time before the run are set on measured runs.** The iteration's count is now 120 bytes per stiffness entry over what the run holds (the measured runs took 113 to 116), and the time estimate of an order 2 structure with a pair in contact is 6.7 s per 1000 tetrahedra, above the slower of the factor and the iteration at each measured size, in place of the order 2 structure's. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **분해 없는 2차 접촉 실행의 메모리와 실행 전 시간을 잰 실행에 맞춥니다.** 반복의 셈은 이제 실행이 지닌 것 위로 강성 항목마다 120바이트이고(잰 실행은 113~116), 접촉 짝이 있는 2차 구조의 시간 추정은 2차 구조의 것 대신 사면체 1000개마다 6.7초로, 잰 크기마다 분해와 반복 중 느린 쪽보다 위에 있습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
