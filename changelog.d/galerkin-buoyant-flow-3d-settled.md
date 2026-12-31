# Changed

## English

- `galerkin`: **`solve_buoyant_flow_3d` returns a state only when its velocity and temperature have converged, as the 2D engine does.** Near the end of the steady branch a SUPG Newton falls only linearly and was read as stalled at rounding: an air cube heated by a wall flux at Ra 2.8e5 and 1e-10 K at 300 K was accepted 5.5e-2 off, where the warning states 8.6e-4. Each state that meets the stopping rule at full gravity is now judged by the error the last solve estimates; that case is 1.3e-5 off. Registered gate, met: over 89 air and water cases (wall flux and side heating, Ra 1.5e5 to 3e5, 1e-8 to 1e-10 K, n = 2 and 3) the velocity is at most 3 times the stated error, or the solve is refused; before, 12 were 3.1 to 93 times off. Ordinary cases are unchanged bit for bit. [Buoyant flow in 3D](docs/packages/galerkin/buoyant_flow3d.md#rounding).

## 한국어

- `galerkin`: **`solve_buoyant_flow_3d`도 2D 엔진처럼 속도와 온도가 수렴한 상태만 돌려줍니다.** 정상 분기의 끝 가까이에서 SUPG Newton은 선형으로만 줄어들어 반올림에서의 정체로 읽혔습니다: 300 K, Ra 2.8e5, 1e-10 K에서 벽 열유속으로 데운 공기 정육면체가 5.5e-2 벗어난 채 받아들여졌고 경고는 8.6e-4를 밝혔습니다. 이제 전체 중력에서 멈춤 규칙을 만족한 상태마다 마지막 풀이로 어림한 오차로 판정하며, 그 사례는 1.3e-5 벗어납니다. 등록한 기준, 충족: 공기와 물 89개 사례(벽 열유속과 옆면 가열, Ra 1.5e5~3e5, 1e-8~1e-10 K, n = 2와 3)에서 속도가 밝힌 오차의 3배 이하이거나 풀이를 거부합니다. 전에는 12개가 3.1~93배 벗어났습니다. 보통 사례는 비트까지 같습니다. [3D 부력 유동](packages/galerkin/buoyant_flow3d.md#반올림).
