# Added

## English

- `simcase`: **`em.rotating_machine2d` and `em.rotating_machine_static2d` say when the mesh is too coarse for the torque.** Of 177 random magnet machines 75 gave a torque more than 10 % off, some by several times, without a word. A run now solves the field at two angles once more with quadratic elements on the same mesh and reports `W-TORQUE-MESH` when the torques differ by more than 3 %, with the better value and the divisions to use. On 178 new machines none of 79 wrong torques went unnoticed and none of 61 right ones was told. The check added 0.4 s in the median there, more than the registered 25 %; a mesh of more than 100,000 nodes is not compared, and the log says so. Saved results are unchanged. [A mesh too coarse for the torque](docs/packages/simcase/em_rotating_machine2d.md#a-mesh-too-coarse-for-the-torque).

## 한국어

- `simcase`: **`em.rotating_machine2d`와 `em.rotating_machine_static2d`가 토크를 내기에 메시가 거칠 때 알립니다.** 난수로 만든 자석 기계 177개 중 75개의 토크가 10 % 넘게, 몇 개는 몇 배로 틀렸는데 아무 말이 없었습니다. 이제 실행이 두 각도의 장을 같은 메시의 2차 요소로 한 번 더 풀고, 토크가 3 % 넘게 다르면 더 맞는 값과 쓸 분할 수를 `W-TORQUE-MESH`로 알립니다. 새 기계 178개에서 틀린 토크 79개를 모두 알렸고, 맞은 61개에는 알리지 않았습니다. 검사에는 거기서 가운데 값으로 0.4초가 더 들어 등록한 25 %를 넘습니다. 절점이 100,000개를 넘는 메시는 견주지 않고 로그가 그렇게 말합니다. 저장되는 결과는 바뀌지 않습니다. [토크를 내기에 거친 메시](packages/simcase/em_rotating_machine2d.md#토크를-내기에-거친-메시).
