# Fixed

## English

- `simcase`: **`em.rotating_machine2d` and `em.rotating_machine_static2d` no longer add a false torque.** Their meshes were cut along one diagonal direction, which gives a symmetric machine a handedness: the shipped example `machine_cogging_12s8p` gave 0.424 N m at 0°, where the torque is zero, and a peak of 0.730 N m. The diagonals now alternate: 0 and 0.322 N m, still 19 % above the converged peak of about 0.271 N m because the example's mesh is coarse. **Torques of existing machine documents change**; `geometry.machine.cell_diagonals: "one_direction"` gives the old results, to the bit. An odd `angular_divisions` is now refused unless that key is set. The summary's `mesh` gives `cell_diagonals`. [Cell diagonals](docs/packages/simcase/em_rotating_machine2d.md#cell-diagonals).

## 한국어

- `simcase`: **`em.rotating_machine2d`와 `em.rotating_machine_static2d`의 토크에 더는 가짜 값이 붙지 않습니다.** 메시를 한 방향 대각선으로만 잘라, 대칭인 기계에 방향성이 생겼습니다. 예제 `machine_cogging_12s8p`는 토크가 0이어야 할 0°에서 0.424 N m, 최댓값 0.730 N m을 냈습니다. 이제 대각선을 번갈아 두어 0과 0.322 N m이 됩니다. 예제의 메시가 성겨서 수렴값 약 0.271 N m보다는 아직 19 % 큽니다. **기존 기계 문서의 토크가 달라집니다.** `geometry.machine.cell_diagonals: "one_direction"`을 쓰면 예전 결과를 비트까지 그대로 줍니다. 이 키가 없으면 홀수 `angular_divisions`는 이제 거부합니다. 요약의 `mesh`에 `cell_diagonals`가 있습니다. [칸의 대각선](packages/simcase/em_rotating_machine2d.md#칸의-대각선).
