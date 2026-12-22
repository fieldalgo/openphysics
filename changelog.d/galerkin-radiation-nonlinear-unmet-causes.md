# Changed

## English

- galerkin: **causes of fourteen criteria recorded as registered, not met in 3D radiated fields and temperature-dependent conductivity**. Each had a stated cause and no next action. A study registered before its experiments tested each stated cause against a rival; verdicts and thresholds are unchanged, and each entry now has a next action.
  - Radiated fields, B1: confirmed. The boundary-distance miss is the reflection of the first-order condition: g does not fall with h, and it follows the round-trip phase kL over L = 0.6–2.0 m.
  - Radiated fields with the layer, P2: not established. The source's own discretization is ruled out (the source mesh is the same in all three boxes), and the box at 0.05 m cells needed more than the 12 GB set beforehand.
  - Radiated fields with the layer, M1p–M3p: not established. Both the layer and the sphere mesh contribute; a 0.7 m layer removes the box dependence, and the errors remain above the gates.
  - Conductivity, N1 and N2: confirmed. The meshes, refined along x only, limit them; refined in every direction they converge at order 1.9–2.0. N4 converges the same way but misses one rule by 0.0003.
  - Conductivity, M7 and T4: confirmed. M7's constant is the residual's units (exact tangent, mesh-independent constant in temperature units); T4's extra correction is the stopping rule at the rounding floor.
  - Conductivity, N7 and X3: not established by one registered rule each, with no evidence for the rival. For N7 a Taylor slope is not evaluated at the floor. For X3 constant k is even more pre-asymptotic than the model.
  - No engine change. The experiments are `studies/radiation3d_unmet_causes.py` and `studies/thermal_nonlinear_conductivity_unmet_causes.py`. [Radiated fields](docs/packages/galerkin/radiation3d.md#causes-of-the-b1-miss-study-after-the-results), [conductivity](docs/packages/galerkin/thermal_nonlinear_conductivity.md#validation).

## 한국어

- galerkin: **3D 방사장과 온도 의존 전도도에서 등록, 미달로 기록된 기준 열네 개의 원인**. 모두 원인은 적혀 있었지만 다음 조치가 없었습니다. 실험 전에 등록한 조사로 제시된 원인마다 경쟁 가설과 함께 시험했고, 판정과 공차는 그대로이며 각 항목에 다음 조치를 적었습니다.
  - 방사장, B1: 확인됨. 경계 거리 미달은 1차 조건의 반사입니다. g는 h에 따라 줄지 않고, L = 0.6–2.0 m에서 왕복 위상 kL을 따릅니다.
  - 층이 있는 방사장, P2: 확립되지 않음. 원천 자체의 이산화는 제외되었고(원천 메시가 세 상자에서 같음), 0.05 m 셀의 상자는 미리 정한 12 GB를 넘었습니다.
  - 층이 있는 방사장, M1p–M3p: 확립되지 않음. 층과 구 메시가 함께 기여합니다. 0.7 m 층은 상자에 대한 의존을 없애지만 오차는 게이트보다 큽니다.
  - 전도도, N1, N2: 확인됨. x 방향으로만 세분한 메시가 제한하며, 모든 방향으로 세분하면 1.9–2.0차로 수렴합니다. N4도 같이 수렴하지만 규칙 하나를 0.0003 차이로 넘습니다.
  - 전도도, M7, T4: 확인됨. M7의 상수는 잔차 단위 때문이고(정확한 접선, 온도 단위로 메시와 무관한 상수), T4의 추가 보정은 반올림 바닥에서의 정지 규칙입니다.
  - 전도도, N7, X3: 각각 등록한 규칙 하나 때문에 확립되지 않았고, 경쟁 가설의 근거는 없습니다. N7은 바닥에서 Taylor 기울기를 평가하지 않았고, X3은 상수 k가 모델보다 더 점근 전입니다.
  - 엔진 변경은 없습니다. 실험은 `studies/radiation3d_unmet_causes.py`와 `studies/thermal_nonlinear_conductivity_unmet_causes.py`입니다. [방사장](packages/galerkin/radiation3d.md#b1-기준을-놓친-원인결과-뒤의-연구), [전도도](packages/galerkin/thermal_nonlinear_conductivity.md#검증).
