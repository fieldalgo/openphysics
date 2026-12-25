# 정적 하중을 받는 3D 고체의 조화 응답

[English](../../../../../packages/galerkin/prestressed_harmonic3d.md) | **한국어**

`galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d`는 정적 하중으로 응력이 걸린
고체가 exp(−iωt)로 변하는 하중에 답하는 정상 응답을 돌려줍니다. 공진은 정적 하중이 옮겨 놓은
자리에 섭니다. 봉을 당기면 굽힘 공진이 오르고 누르면 내립니다.

```python
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.prestressed_harmonic3d import solve_prestressed_harmonic_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

mesh = QuadraticMesh3D.from_mesh(box_mesh(0.2, 0.01, 0.01, 40, 2, 2))
clamp = {(int(n), a): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0) for a in range(3)}
steel = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0)
for pull in (0.0, 100e6):
    response = solve_prestressed_harmonic_3d(
        mesh, prescribed_displacement=clamp, frequency=[0.0, 150.0, 200.0, 250.0],
        static_load={"traction": {"x1": (pull, 0.0, 0.0)}}, body_force_density=(0.0, 1e5, 0.0),
        mass_proportional_damping_coefficient=20.0, **steel)
    print(pull, np.linalg.norm(response.displacement, axis=2).max(axis=1))
```

메시, 재료, 지지는 [정적 하중을 받는 고유진동수](prestressed_modes3d.md)와 같습니다.
`prescribed_displacement`는 진동하는 고체를, `prestress_displacement`는 정적 풀이를 잡습니다(기본값:
같은 지지).

**하중이 두 벌입니다.** `static_load`는 변하지 않고 응력을 주는 하중의 대응입니다. `traction`,
`body_force_density`, `temperature`, `stress_free_temperature`, `linear_expansion_coefficient`를
받습니다. 인자 `traction`(Pa, 면 태그별)과 `body_force_density`(N/m³)는 조화 하중의 진폭이며 실수나
복소수입니다.

**감쇠.** `mass_proportional_damping_coefficient` α(1/s)와
`stiffness_proportional_damping_coefficient` β(s)는 선택입니다. β는 탄성 강성에만 곱합니다. 재료
안의 손실은 변형률에서 생기며, 정적 응력이 주는 복원력에는 손실이 없습니다.

결과에는 준 진동수의 순서로 복소수 `displacement`(진동수, 절점, 3, m), `stress`(진동수, 사면체, 3, 3,
Pa), 관성과 감쇠를 포함한 `reaction_force`(진동수, 절점, 3, N), `relative_residual`이 있습니다. 잔차가
1e-6을 넘으면 호출이 실패합니다. **모두 진동만의 값입니다.** 정적 해는 `static_displacement`와
`static_stress`이며, 어느 순간의 전체 값은 u(t) = u_static + Re[u exp(−iωt)]로 직접 더하십시오. 10절점
사면체의 응력은 요소의 부피 평균입니다. `unstable_static_modes`는 [모드](prestressed_modes3d.md)의
것과 같습니다. 0보다 크면 정적 지지만으로는 하중이 이미 고체를 좌굴시켰고, 응답은 실제 상태의 값이
아닙니다.

`prescribed_displacement`에서 좌굴 하중 이상인 정적 하중과, 감쇠가 없고 계가 수치적으로 특이한
진동수는 거부합니다.

## 방법

자유 성분에서 [K + K_σ(σ₀) − ω²M − iω(αM + βK)] u = f를 풉니다. σ₀과 K_σ는
[선형 좌굴](buckling3d.md)의 것이고 M은 일관 질량입니다. 채움을 줄이는 순서 하나를 모든 진동수에
씁니다. 진동수마다 강성과 관성의 크기로 척도화한 복소수 희소 분해 한 번과 반복 개선 한 번을 합니다.
그에 앞서 K + K_σ를 분해해 음의 고유값을 셉니다.

## 검증

강철 E = 200 GPa, ν = 0.3, ρ = 7850 kg/m³, 정사각 봉 b = 10 mm, L/b = 20이며 양 끝을 핀으로 지지하고
고른 옆 하중으로 흔듭니다. 기준은 축력을 받는 핀 지지 Timoshenko 보의 사인 급수 해입니다. 재료의
손실은 보의 E와 G를 복소수로 만들고 축력은 실수로 둡니다. P_cr은 이 보의 좌굴 하중입니다. 기준은 첫
실행 전에 정했습니다. 시험은 `tests/galerkin/test_prestressed_harmonic3d.py`이고, scikit-fem 비교는
`tests/simcase/test_crosscheck_skfem_prestressed_harmonic3d_documents.py`입니다.

| 경우 | 기준 | 측정 | 판정 기준 |
|---|---|---|---|
| P/P_cr = +2, 0, −0.5, −0.9, 질량 감쇠나 강성 감쇠, 하중이 걸린 첫 진동수의 0, 0.5, 0.9, 1.1, 2배, 단면에 2칸인 P2 | 보 가운데의 복소수 처짐 | 진폭 ≤ 0.98 %, 위상 ≤ 0.50° | ≤ 2 %, ≤ 2° |
| 같은 봉, 단면에 1, 2, 4칸 | 보 | 감소, 가장 고운 값 ≤ 0.55 % | 가장 고운 값 ≤ 2 % |
| 정적 하중 없음, P1, 복소수 하중과 두 감쇠 | `solve_structural_harmonic_3d` | 1.2e-12 | ≤ 1e-10 |
| 재료 둘, 고르지 않은 온도, 모든 하중, 두 감쇠, P1과 P2, 0, 2, 9 kHz | scikit-fem 자신의 정적 해, K, K_σ, M과 풀이: 변위와 반력 | 1.1e-12 | ≤ 1e-8 |
| 한 주기 동안 하중이 한 일, P1과 P2 | 감쇠가 쓴 에너지 | 판정 기준 이내 | ≤ 1e-9 |
| 반력과 하중의 합, P1과 P2 | 질량 감쇠를 포함한 질량 × 가속도 | 판정 기준 이내 | ≤ 1e-9 |
| 감쇠비 0.5 %, ±3 %를 0.1 % 간격으로 훑음 | `solve_prestressed_modes_3d`의 첫 진동수에 봉우리 하나 | 그 위 | 0.1 % 이내 |

보나 scikit-fem과 비교하지 않은 행은 일관성 확인이며 정확도의 근거가 아닙니다.

보와의 첫 비교는 뜻한 것보다 성긴 단면 1칸이었습니다. 좌굴 하중의 0.9배에서 공진 근처의 값이 5.8 %
어긋났습니다. 거기서는 진동수 제곱의 0.6 %가 진폭에서 그 열 배가 됩니다. 표는 2칸의 값이며 판정 기준은
바꾸지 않았습니다.

## 한계

- 변형 전 형상 둘레의 작은 진동이며 σ₀은 선형 정적 해입니다. 큰 정적 변위, 따라가는 하중, 접촉은
  다루지 않습니다.
- 감쇠가 작은 공진 가까이에서 진폭은 감쇠만큼 불확실하고, 메시가 ω²에 주는 오차는 공진까지의 거리에
  반비례해 커집니다.
- 사면체만 받습니다. 선형 사면체는 굽힘에서 잠기므로 가는 부재에는 2차 메시를 쓰십시오.
- 조화 견인력은 면 태그마다 일정합니다. 시간에 따라 변하는 온도는 받지 않습니다.

[정적 하중을 받는 고유진동수](prestressed_modes3d.md) · [조화 응답](structural_harmonic3d.md) · [simcase 문서로 풀기](../simcase/mechanics_prestressed_harmonic3d.md)
