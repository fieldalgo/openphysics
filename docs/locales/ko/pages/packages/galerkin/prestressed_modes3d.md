# 정적 하중을 받는 3D 고체의 고유진동수

[English](../../../../../packages/galerkin/prestressed_modes3d.md) | **한국어**

처음이라면 따라 하기 예제부터 보세요: [첫 하중 진동 해석: 음이 바뀌는 띠](prestressed_modes3d_tutorial.md).

`galerkin.prestressed_modes3d.solve_prestressed_modes_3d`는 정적 하중의 응력이 걸린
고체의 가장 낮은 고유진동수와 모드 형상을 돌려줍니다. 봉을 당기면 굽힘 진동수가
오르고 누르면 내리며, 좌굴 하중에서 가장 낮은 진동수가 0이 됩니다.

```python
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

mesh = QuadraticMesh3D.from_mesh(box_mesh(0.2, 0.01, 0.01, 40, 2, 2))
clamp = {(int(n), a): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0) for a in range(3)}
steel = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0)
for pull in (0.0, 100e6):
    modes = solve_prestressed_modes_3d(mesh, prescribed_displacement=clamp, mode_count=4,
                                       traction={"x1": (pull, 0.0, 0.0)}, **steel)
    print(pull, modes.frequency)
```

메시는 미터 단위의 `Mesh3D`나 직선 변 `QuadraticMesh3D`입니다. 선형 사면체는
굽힘에서 잠기므로 가는 부재에는 2차 메시를 쓰십시오. `youngs_modulus`(Pa),
`poisson_ratio`, `mass_density`(kg/m³)는 스칼라나 영역별 대응입니다. 하중은 정적
해석기와 같습니다. `traction`(Pa, 면 태그별), `body_force_density`(N/m³), 그리고 절점
`temperature`(K)와 `stress_free_temperature`(K),
`linear_expansion_coefficient`(1/K)입니다. 하중이 없으면 응력이 없는 고체의
결과입니다([구조 모드](structural_modes3d.md)).

`prescribed_displacement`는 진동의 지지이며 모두 0이어야 합니다.
`prestress_displacement`는 정적 해석의 지지입니다(기본값: 같은 지지). 진동 지지가
정적 응력을 막을 때 줍니다. 양끝이 핀으로 지지된 봉을 당기는 경우가 그렇습니다.

`frequency`는 Hz 단위의 오름차순입니다. `mass_normalized_displacement`의 모양은
`(mode, node, 3)`, 단위는 kg⁻¹ᐟ²이고 일반화 질량이 1입니다. 모드의 부호와 겹친
진동수의 기저는 임의입니다. `relative_residual`은 각 쌍의 불평형력을 그것이 상쇄되어 나온
절점력 |K||φ| + |K_σ||φ|와 비교한 값입니다.

`relative_rounding_estimate`는 반올림 오차가 각 진동수를 얼마나 바꿀 수 있는지
알립니다([가는 물체](structural_modes3d.md#가는-물체)). 1 %를 넘으면 경고하고 10 %를 넘으면 거부합니다.
메시의 오차는 들어 있지 않으며, 1차 사면체가 지나치게 뻣뻣하면 `LockingWarning`이 알립니다. 추정은 진동수가 0이 되는
좌굴 하중 가까이에서도 커지고, 그 하중 아래에서 거부하는 간격은 물체가 가늘수록 넓어집니다. 핀 지지 봉에 좌굴 하중의 (1 − 1e-6)배를 걸면
추정은 0.02 %, ω²의 오차는 0.001 %입니다. (1 − 1e-10)배에서는 거부합니다. **이전 판은 그 하중에서
40 % 틀린 ω²를 돌려주었습니다.** 추정에는 정적 응력의 오차가 들어 있지 않습니다.

`unstable_static_modes`는 진동의 지지가 잡기 전에 `prestress_displacement`만으로는 하중이 이미 고체를
좌굴시켰는지 알려 줍니다. 정적 풀이가 자유롭게 둔 성분에서 K + K_σ의 음의 고유값 수입니다. 0보다 크면 선형 정적
응력은 고체가 유지할 수 있는 상태가 아니고, 진동수는 실제 상태의 값이 아닙니다. 거부하지는 않습니다. 이 수를 세려면
분해를 한 번 더 하며(성분 69,333개인 가는 봉에서 28.7초 가운데 4.1초), 정적 지지가 진동의 지지를 모두 잡으면 하지
않습니다.

`static_displacement`(절점, 3, m)와 `static_stress`(사면체, 3, 3, Pa)는 σ₀을 주는 정적 해입니다. 10절점
사면체의 응력은 요소의 부피 평균이고, K_σ는 요소 안의 값을 씁니다. 하중이 없으면 둘 다 0입니다.

## 방법

문제는 (K + K_σ(σ₀)) φ = ω² M φ입니다. 정적 응력 σ₀과 K_σ = ∫ ∇Nᵀ σ₀ ∇N dV는
[선형 좌굴](buckling3d.md)의 것이고 M은 일관 질량입니다. 행렬을 K의 대각으로
척도화하므로 부품의 크기는 영향을 주지 않습니다. 모드는 ω = 0 근처에서 ARPACK으로
구합니다(자유 성분이 97개보다 적으면 밀집 풀이). 돌려줄 가장 높은 진동수 바로 아래에서
행렬을 한 번 더 분해해 그 밑에 있는 모드의 수를 셉니다. 겹친 진동수의 짝이 빠졌으면
이미 찾은 모드를 빼고 다시 찾습니다.

K + K_σ의 분해에서도 음의 고유값을 셉니다. 하나라도 있으면 하중이 좌굴 하중 이상이므로
호출을 거부합니다.

## 검증

강철 E = 200 GPa, ν = 0.3, ρ = 7850 kg/m³, 양끝이 핀으로 지지된 정사각 봉
b = 10 mm입니다. 기준은 축력을 받는 핀 지지 Timoshenko 보의 닫힌 해이며, 진동수가
0인 하중은 Engesser 좌굴 하중 P_cr입니다. 기준은 첫 실행 전에 정했습니다. 시험은
`tests/galerkin/test_prestressed_modes3d.py`와
`tests/galerkin/test_crosscheck_skfem_prestressed_modes3d.py`입니다.

| 경우 | 기준 | 측정 | 판정 기준 |
|---|---|---|---|
| L/b = 20, P/P_cr = +2, 0, −0.5, −0.9, 가장 낮은 모드 넷, 단면에 4칸인 P2 | 보의 ω², 하중 없는 ω²에 대한 비 | ≤ 0.070 % | ≤ 1 % |
| 같은 봉, 단면에 1, 2, 4칸 | ω²의 관측 차수와 Richardson 꼬리 | 차수 ≥ 3.4, 꼬리 ≤ 1.3e-4 | ≥ 3, ≤ 1e-3 |
| L/b = 50, 인장 변형률 1 %, 가장 낮은 모드 여섯, 단면에 2칸 | 보의 진동수(현의 식 (n/2L)√(P/ρA)보다 1.6 %에서 14 % 높음) | ≤ 0.006 % | ≤ 0.5 % |
| 비스듬한 끝 하중을 받는 두 재료 고정 블록, P1과 P2, 모드 여섯 | scikit-fem 자신의 정적 해, K, K_σ, M | 판정 기준 이내 | 1e-8, MAC ≥ 1 − 1e-8 |
| `solve_linear_buckling_3d` 하중의 (1 − 1e-6)배 압축 | ω²/ω²(0) → 0, (1 + 1e-6)배에서는 거부 | 1.00e-6 | ≤ 2e-6 |
| 축 방향을 막고 0.5 P_cr까지 데운 봉 | 같은 축력 | 2.4e-11 | ≤ 1e-6 |
| 하중 없음, P1 | `solve_structural_modes_3d` | 9e-13 | ≤ 1e-9 |
| 길이 1e-9~1e3 m, 힘 단위 1e-9~1e3, P1과 P2 | 1 m인 같은 봉 | 3.6e-12 | ≤ 1e-8 |
| 떨어져 있는 같은 봉 둘과 다섯 | 각 진동수의 모든 짝 | 2.1e-13 | 1e-8 |
| 외팔보로 좌굴 하중의 0.99, 1.01, 9.5배로 누른 뒤 양 끝을 잡은 봉, P1과 P2(검토 뒤에 더했고 쓰기 전에 정함) | 밀집 풀이의 음의 고유값 수 | 같은 수. 0.99배에서 0, 그 위에서 1 이상 | 같음 |
| σ₀ × 1.05, 부호를 뒤집은 K_σ, M × 1.05 | 첫째 판정 기준 | 셋 모두 넘음 | 실패해야 함 |

좌굴, 데운 봉, 하중 없음, 단위 행은 일관성 확인이며 정확도의 근거가 아닙니다.

첫 결과를 본 뒤 지지 하나를 바꾸었습니다. 처음에는 봉의 축 방향을 끝면 모서리
한 점에서 잡았습니다. 그러면 봉 전체가 그 점 위에서 축 방향으로 튀고, 굽힘 쌍마다 한
모드가 이 운동과 섞입니다(하중이 없을 때 ω²가 2.5 % 낮음). 지금은 가운데 단면의
중심에서 잡습니다. 판정 기준은 바꾸지 않았습니다.

## 한계

- 하중이 없으면, 나머지와 선이나 점으로만 만나는 부분은 지지로 잡혀 있어야 합니다. 하중이 있으면 진자의 무게처럼 응력이
  잡아 줄 수 있습니다.
- 변형 전 형상에 대한 감쇠 없는 작은 진동이며 σ₀은 선형 정적 해입니다. 큰 정적
  변위, 따라가는 하중, 접촉은 다루지 않습니다.
- 3D 고체에서 한 점 지지는 무른 스프링이라 위에서처럼 자기 모드를 더합니다.
- 사면체만 받습니다.

[정적 하중을 받는 조화 응답](prestressed_harmonic3d.md) · [선형 좌굴](buckling3d.md) · [구조 모드](structural_modes3d.md) · [simcase 문서로 풀기](../simcase/mechanics_prestressed_modes3d.md)
