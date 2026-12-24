# Added

## English

- `galerkin`, `simcase`: **a delamination whose mesh cannot show the crack growing says so.** Interface elements far longer than the softening zone never reach the strength, so nothing softened at any load, and a run whose crack had to grow ended with damage 0, a force that is too large and no word. `solve_cohesive_zone_2d` and `solve_cohesive_zone_3d` now compare the energy such a crack would release with the fracture energy and give a `RuntimeWarning`, which `mechanics.cohesive2d` and `mechanics.cohesive3d` pass on as `W-ENGINE`. The results are unchanged. [Cohesive zones](docs/packages/galerkin/cohesive_zone2d.md#a-crack-that-the-mesh-cannot-show).

## 한국어

- `galerkin`, `simcase`: **메시가 균열의 성장을 보여 주지 못하는 박리 계산이 이를 알립니다.** 계면 요소가 연화 영역보다 훨씬 길면 강도에 이르지 못해 어떤 하중에서도 연화하지 않습니다. 균열이 자라야 하는 계산이 손상 0과 너무 큰 힘으로 아무 말 없이 끝났습니다. 이제 `solve_cohesive_zone_2d`와 `solve_cohesive_zone_3d`가 그 균열이 내놓을 에너지를 파괴 에너지와 비교해 `RuntimeWarning`을 내고, `mechanics.cohesive2d`와 `mechanics.cohesive3d`는 이를 `W-ENGINE`으로 전합니다. 결과는 바뀌지 않습니다. [응집 영역](packages/galerkin/cohesive_zone2d.md#메시가-보여-주지-못하는-균열).
