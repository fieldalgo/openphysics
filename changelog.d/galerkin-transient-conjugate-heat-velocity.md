# Added

## English

- `galerkin`: **transient conjugate heat: a velocity per region and transient flows.**
  - `solve_transient_conjugate_heat` takes `{region name: velocity}`. Regions not named are at rest, so a fluid can move beside a resting solid. Each value is a steady flow result, an array, a constant or a callable of time, and the velocity may jump at the interface.
  - It also takes a `TransientNavierStokesResult`, interpolated linearly between its stored times. A run outside those times, or a flow on a moving mesh, is refused before it starts.
  - The criteria were revised after review and judged once:
    - the two-layer wall with the outlet prescribed meets its max-error gate (P1 8.4e-3 K for 0.05 K);
    - at cell Péclet numbers above 5 the space orders are P1 2.04 and P2 3.66, and the time orders at least 1.88;
    - adaptive stepping keeps within 10 × the tolerance at 1e-4 to 1e-6.

  **Registered, not met:** adaptive stepping at 1e-7 and 1e-8 (13 ×, 29 ×). The controller bounds the local error, and the global error grows with the number of steps. The page gives the error for each tolerance on the wall case. [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md#choosing-a-tolerance).

## 한국어

- `galerkin`: **과도 공액 열전달에서 영역별 속도와 과도 유동을 쓸 수 있습니다.**
  - `solve_transient_conjugate_heat`는 `{영역 이름: 속도}`를 받습니다. 이름이 없는 영역은 정지해 있으므로, 정지한 고체 옆에서 유체가 움직일 수 있습니다. 각 값은 정상 유동 결과, 배열, 상수, 시간의 호출 가능 객체 가운데 하나이고, 속도는 계면에서 불연속이어도 됩니다.
  - `TransientNavierStokesResult`도 받으며, 저장된 시각 사이에서 선형 보간합니다. 그 시각을 벗어나는 실행이나 움직이는 메시의 유동은 시작 전에 거부합니다.
  - 검토 뒤 기준을 고쳐 한 번씩 판정했습니다:
    - 출구를 지정한 두 층 벽은 최대 오차 기준을 충족합니다(0.05 K 기준에 P1 8.4e-3 K);
    - 셀 Péclet 수 5 초과에서 공간 차수는 P1 2.04, P2 3.66이고, 시간 차수는 1.88 이상입니다;
    - 적응 단계는 1e-4–1e-6에서 허용오차의 10배 안에 있습니다.

  **등록, 미충족:** 1e-7과 1e-8의 적응 단계(13배, 29배). 제어기는 국소 오차를 제한하고, 전역 오차는 단계 수와 함께 커집니다. 쪽에 벽 경우의 허용오차별 오차를 실었습니다. [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md#허용오차-고르기).
