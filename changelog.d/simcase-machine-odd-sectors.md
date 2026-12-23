# Added

## English

- `simcase`: **`W-SECTOR-ODD-CELLS` for the rotating-machine documents.** When a magnet, a slot or a gap between them spans an odd number of cells, a symmetric machine still gets a false torque on alternating cell diagonals (0.080 N m where it must be 0, in a variant of `machine_cogging_12s8p`). The warning names the sectors and the remedy, twice the `angular_divisions`. The torque note, in the summary and in Studio, points to the static sweep's co-energy again and says to refine the angular and the radial divisions together: the angular ones alone lead to a wrong limit. [Cell diagonals](docs/packages/simcase/em_rotating_machine2d.md#cell-diagonals).

## 한국어

- `simcase`: **회전기 문서의 `W-SECTOR-ODD-CELLS`.** 자석, 슬롯, 그 사이의 틈이 홀수 칸에 걸치면, 대각선을 번갈아 두어도 대칭인 기계에 가짜 토크가 남습니다(`machine_cogging_12s8p`를 바꾼 문서에서 0이어야 할 곳에 0.080 N m). 경고는 섹터 이름과 해결책인 두 배의 `angular_divisions`를 알려 줍니다. 요약과 Studio의 토크 주석은 정적 훑기의 공에너지를 다시 안내하고, 각도 분할과 반지름 분할을 함께 늘리라고 말합니다. 각도만 늘리면 틀린 극한으로 갑니다. [칸의 대각선](packages/simcase/em_rotating_machine2d.md#칸의-대각선).
