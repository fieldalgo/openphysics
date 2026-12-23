# Changed

## English

- `simcase`: **3D explicit dynamics documents** follow the engine's contact step cap.
  - The document takes `contact_step_limit` β (default 0.5, the engine's; `null` for none). The predicted step, the step count and the cost hold the cap, from the engine's new public `galerkin.explicit_dynamics3d.contact_step_cap`; a fixed `time_step` above the cap is refused before the solve.
  - The shipped bar's energy balance error falls from 2.0e-2 to 3.8e-4 of its impact energy, and it no longer warns. The advice under `W-EXPLICIT-ENERGY-BALANCE` for a contact run is now to lower `contact_step_limit` to 0.35 or 0.25.
  - `W-CONTACT-SPHERE-SIZE`, before the solve: a rigid sphere whose radius is below twice the median edge of its contact faces can sit between the face nodes and press through with little or no force.
  - **Registered, not met.** G4's rebound is 0.98886 under the cap against |rebound − 1| ≤ 0.01; the threshold stays. The vibration left in the bar is the mesh's dispersion: at 6.25 mm the rebound is 0.99313. [3D explicit dynamics documents](docs/packages/simcase/mechanics_explicit3d.md#validation).

## 한국어

- `simcase`: **3D 양해법 동역학 문서**가 엔진의 접촉 간격 상한을 따릅니다.
  - 문서가 `contact_step_limit` β를 받습니다(기본값 0.5, 엔진의 값; 없애려면 `null`). 예측 간격, 걸음 수, 비용이 엔진의 새 공개 함수 `galerkin.explicit_dynamics3d.contact_step_cap`으로 상한을 담고, 상한을 넘는 고정 `time_step`은 풀기 전에 거부합니다.
  - 제공되는 막대의 에너지 수지 오차는 충돌 에너지의 2.0e-2에서 3.8e-4로 떨어지고 더는 경고하지 않습니다. 접촉 실행에서 `W-EXPLICIT-ENERGY-BALANCE` 아래의 조언은 이제 `contact_step_limit`를 0.35나 0.25로 낮추라는 것입니다.
  - 풀기 전의 `W-CONTACT-SPHERE-SIZE`: 반지름이 접촉면 변의 중앙값의 두 배보다 작은 강체 구는 면 절점 사이에 앉아 힘이 거의 없이 면을 뚫고 누를 수 있습니다.
  - **등록했으나 미충족.** G4의 반발은 상한 아래에서 |반발 − 1| ≤ 0.01에 대해 0.98886이며, 기준은 그대로입니다. 막대에 남는 진동은 메시의 분산 때문이며, 6.25 mm에서 반발은 0.99313입니다. [3D 양해법 동역학 문서](packages/simcase/mechanics_explicit3d.md#검증).
