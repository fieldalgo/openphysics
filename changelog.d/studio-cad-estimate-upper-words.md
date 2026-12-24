# Changed

## English

- `simcase`: **Estimate size reads as upper figures, not a forecast.** The estimate of a run now says *Up to about … tetrahedra, … nodes, … MB and … s* and that these are upper figures, set so that a run is not refused late, so a run usually needs less (on NIST CTC-01 at 40 mm the run had about half the tetrahedra and a tenth of the time). The time warning of a study without a coupling says *the time, up to about … s*; a coupled study's keeps its typical time. The numbers are unchanged; the second-order unknowns stay *about*. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **크기 추정이 예측이 아니라 위쪽 값으로 읽힙니다.** 실행의 추정은 이제 *많아야 사면체 약 …개, 절점 …개, … MB, …초*라고 적고, 실행이 늦게 거부되지 않도록 넉넉히 잡은 수치여서 실제 실행은 대개 더 적게 든다고 알립니다(NIST CTC-01, 40 mm에서 실행은 사면체 약 절반, 시간 약 10분의 1). 연성이 없는 스터디의 시간 경고는 *시간은 많아야 약 …초*라고 적고, 연성 스터디는 보통 시간을 그대로 씁니다. 수치는 그대로이며 2차 미지수는 *약*으로 둡니다. [작업 공간 안내](packages/simcase/workspace.md).
