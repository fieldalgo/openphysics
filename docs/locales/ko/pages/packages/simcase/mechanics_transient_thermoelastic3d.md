# 3D 구성 요소의 과도 열 후 시각마다의 열응력(`mechanics.transient_thermoelastic3d`)

[English](../../../../../packages/simcase/mechanics_transient_thermoelastic3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.transient_thermoelastic3d`는 `3d` 구성 요소 하나에서 과도 열전도를 [`thermal.transient3d`](thermal_transient3d.md)와
똑같이 풀고, 같은 메시에서 연구 시각마다(첫 시각 포함) 그 시각의 온도로 준정적 소변형률 열탄성을 풉니다. 고체는
[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)의 재료 상수, 응력 없는 온도, 지지를 씁니다. 결합은
단방향입니다. 변형은 열을 더하지도 열 물성을 바꾸지도 않습니다. 3D 과도 열이 P1이므로 선형 사면체만 씁니다. 이 종류는
헤드리스입니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Heated strip, stress history",
  "geometry": {"version": 1, "components": {"c": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "l0", "thickness": 4, "material": "steel"}]}]}}},
  "materials": {"steel": {"thermal_conductivity": "50 W/(m K)", "volumetric_heat_capacity": "3.6e6 J/(m^3 K)",
                          "youngs_modulus": "200 GPa", "poisson_ratio": 0.3,
                          "linear_expansion_coefficient": "12 ppm/K"}},
  "physics": {"s": {"type": "mechanics.transient_thermoelastic3d", "initial_temperature": "300 K",
                    "stress_free_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
                    "heat_source_density": "2e8 W/m^3", "heat_source_window": ["0 s", "0.3 s"],
                    "supports": {"left": "roller", "right": "roller", "bottom": "roller", "top": "roller",
                                 "z0": "roller"}}},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.1, 0.2, 0.3, 0.5, 1.0]}},
  "mesh": {"element_size": "0.5 mm"}
}
```

```python
from simcase import Document, run
result = run(Document.load("strip.json"))
result.time, result.temperature          # (S,) s, (S, N) K
result.displacement, result.stress       # (S, N, 3) m, (S, T, 3, 3) Pa
result.reaction_force_by_support()       # {지지: (S, 3) N}
result.save("out/")                      # summary.json, fields.npz, model.json, log.txt
```

## 키

[`thermal.transient3d`](thermal_transient3d.md#키)의 모든 키(형상, 메시 경로, `initial_temperature`, `prescribed_temperature`,
`heat_source_density`, `heat_source_window`, `inward_heat_flux`, `convection`, `radiation`, 시각 2~200개의 과도 `study`)에
다음이 더해집니다.

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio`, `linear_expansion_coefficient` | [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#키)와 같음. 쓰는 재료마다 `thermal_conductivity`, `volumetric_heat_capacity`와 함께 줍니다 |
| `physics.<name>.stress_free_temperature` | 필수, 0 K보다 높음 |
| `physics.<name>.supports` | 필수: `{경계: "fixed" \| "roller"}`, [정적 종류의 지지](mechanics_thermoelastic3d.md#지지)와 강체 운동 규칙 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)(`W-P1-LOCKING`)를 인정함 |

`element_order`, 하중(`traction`, `gauge_pressure`, `body_force_density`, `force`, `gravitational_acceleration`),
`prescribed_displacement`는 이름을 들어 거부합니다. 열 단계의 거부는 이 종류의 이름을 쓰고 `thermal.transient3d`의 경로와
코드를 그대로 둡니다.

## 실행

1. `thermal.transient3d`의 경로로 한 번 메시합니다.
2. 풀이 전에 정적 종류의 크기 상한, 아래 저장 출력 상한, 지지, 강체 운동 규칙을 검사합니다.
3. `thermal.transient3d`가 만드는 입력 그대로 열을 풉니다. 그래서 온도는 그 종류와 비트 단위로 같습니다
   (`galerkin.transient_heat3d.solve_transient_heat_3d`, 일관 열용량, 후방 Euler).
4. `galerkin.thermoelasticity3d.ThermoelasticOperator3D`를 하나 만들고 연구 시각마다 그 시각의 온도로 풉니다. 직접 경로(정적
   종류의 규칙)에서는 탄성계를 실행 전체에서 한 번만 분해하고, 시각마다의 결과는 새로 부른 `solve_thermoelasticity_3d`와
   비트 단위로 같습니다.

시각마다 정적 종류의 검사를 거칩니다. 0 K 아래 온도나 유한하지 않은 장은 거부하고, 자유 잔차는 그 시각 열 하중 척도의
1e-8 이하여야 합니다.

**저장 출력 상한.** 시각 S × (6 N + 19 T)개 값(변위와 반력 각 3 N, 변형률과 응력 각 9 T, von Mises T)이 5e7, 약 400 MB
이하여야 합니다. 더 큰 실행은 풀이 전에 `mesh.element_size`에서 `E-MESH-COUNT`로 거부합니다. 문장은 다음과 같습니다(시험에서
상한을 1,000으로 낮춘 card 1의 시각 12개): "mesh.element_size: 12 times × (301 nodes × 6 + 1,132 tetrahedra × 19) =
279,768 stored displacement, reaction, strain and stress values; the limit is 1,000. Use fewer study times or a larger
mesh.element_size."

## 결과

형식은 `mechanics.transient_thermoelastic3d-result-v1`, layout은 `transient-thermoelastic3d-p1-node-tet-regions-v1`입니다.
`fields.npz`에는 `thermal.transient3d`의 배열(`time`, `temperature`, 열률, `stored_heat`; 고정 온도 절점은
`thermal_prescribed_node_ids`와 `prescribed_temperature`)이 있고, 시각을 첫 축으로 `displacement` (S, N, 3), `strain`과
`stress` (S, T, 3, 3), `von_mises_stress` (S, T), `reaction_force` (S, N, 3), 잡은 쌍 `prescribed_node_ids`와
`prescribed_components`가 있습니다.

`summary.json`에는 `thermal.transient3d` 요약의 키에 더해, 시각마다 값 하나씩 `maximum_displacement`,
`maximum_von_mises_stress`, `maximum_von_mises_stress_by_region`, `reaction_force_by_support`
(`{지지: {"unit": "N", "values": [[Fx, Fy, Fz], …]}}`, 시각마다 [정적 규칙](mechanics_thermoelastic3d.md#지지별-반력)),
`reaction_force`, `maximum_residual_force`, 모든 시각의 최댓값인 `rounding`이 있고, `peak_von_mises_stress`(값, 시각, 사면체, 영역, 중심),
`stress_free_temperature`, `supports`, `mechanical_reaction_sign`이 있습니다. 고정한 볼트 구멍의 반력은 볼트의 힘이 아닙니다. [받침을 잡는 볼트의 힘](mechanics_connections3d.md#받침을-잡는-볼트의-힘)을 보십시오.

## 검증

구현 전에 등록했습니다(2026-12-15). `tests/simcase/test_mechanics_transient_thermoelastic3d.py`와
`tests/simcase/test_crosscheck_skfem_transient_thermoelastic3d.py`가 이를 담습니다.

**사례 T**(닫힌 해). 2 × 2 × 4 mm 강철 상자(k 50 W/(m K), C 3.6e6 J/(m³ K), E 200 GPa, ν 0.3, α 12 ppm/K)입니다.
처음 300 K, z0에서 T = 300 K, z1 단열, 네 옆면과 z0에 roller, 응력 없는 온도 300 K, t = 0부터 균일 열원 Q = 2e8 W/m³.
κ = k/C, τ = H²/κ = 1.152 s, λ_n = (2n − 1)π/(2H)로

    θ(z, t) = Q/k (H z − z²/2) − Σ_n b_n sin(λ_n z) exp(−κ λ_n² t),   b_n = 2Q / (k H λ_n³).

첫 항은 정상 해입니다(θ(0) = 0, θ'(H) = 0). 나머지는 같은 경계 조건의 열원 없는 방정식을 풀고, 모드는 sin(λ_n z)이며,
정상 분포의 음수에서 출발합니다. θ_s(0) = θ_s'(H) = 0, θ_s'' = −Q/k로 부분 적분을 두 번 하면 사인 계수
(2/H) ∫₀ᴴ θ_s sin(λ_n z) dz = 2Q/(k H λ_n³)가 나옵니다. 시험은 400항을 더합니다. |sin| ≤ 1이고 지수는 1 이하이므로
버린 항은 각각 b_n 이하입니다. 그래서 절단 오차는 어느 z, 어느 t ≥ 0에서도 정상 최대값 QH²/(2k)의
(32/π³) Σ_{n>400} (2n − 1)⁻³ = 4.0e-7 이하입니다.

시험은 먼저 급수 자체를 검사합니다: 유한 차분으로 본 열 방정식 잔차, θ(0) = 0, θ'(H) = 0, θ(·, 0) = 0. 사례 Tw는 0.3τ에서
열원을 끄고, 그 뒤 θ_w(t) = θ(t) − θ(t − 0.3τ)입니다. 시각마다 고체는 가로로 구속된 판입니다: σ_xx = σ_yy = −Eαθ/(1 − ν),
σ_zz = 0, u_z = ∫₀ᶻ αθ(1 + ν)/(1 − ν) dz(급수를 항별로 적분), x0은 F = −∫σ_xx dA를 받습니다. 오차 e_T, e_u, e_σ, e_F는
[1단계 층 사례](mechanics_thermoelastic3d.md#10절점-사면체element_order-2)의 것을 각 시각에 잰 값입니다.

| 검사 | 기준 | 측정 |
|---|---|---|
| TT0: 같은 열 키에서 `thermal.transient3d`의 온도와 열률(창 있는 card 1, 사례 T) | 같은 바이트 | 동일 |
| TT1: `solve_transient_heat_3d`와 `ThermoelasticOperator3D` 직접 호출, 시각마다 새 `solve_thermoelasticity_3d`, 메시와 그 읽어 들인 메시에서의 실행(card 1) | 모든 시각에서 같은 바이트 | 동일 |
| TT2: 사례 T, {0.05, 0.1, 0.2, 0.5, 1}τ, h 0.25 mm, dt τ/160, 두 경로 | e_T ≤ 2e-2, e_σ ≤ 5e-2, e_u ≤ 2e-2, e_F ≤ 2e-2 | e_T ≤ 1.6e-2, e_σ ≤ 3.6e-2, e_u ≤ 1.1e-2, e_F ≤ 1.1e-2(가장 큰 값은 0.05τ) |
| TT2: 0.2τ에서 dt τ/20 … τ/160, extrude 경로 | e_T 기울기 ≥ 0.8; e_σ 기울기 ≥ 0.8 | e_T 0.96; **e_σ 0.26, 등록 기준 미충족** |
| TT2d(그 기울기 뒤 2026-12-22 등록): 같은 실행끼리 한 메시에서 0.2τ의 dt와 dt/2를 비교, 가장 큰 차를 가장 잔 실행의 최댓값으로 나눔 | 온도 상승과 응력 각각 두 차수가 [0.8, 1.2] | 0.911, 0.951; 0.911, 0.951 |
| TT2w: 사례 Tw, 0.2, 0.5, τ | e_T ≤ 2e-2, e_σ ≤ 5e-2; 0.5τ에서 창의 효과가 10 e_σ보다 큼 | ≤ 7.9e-3, ≤ 3.0e-2; 38.7 e_σ |
| TT3: 50τ까지 41개 시각의 마지막을 `mechanics.thermoelastic3d`와 비교(사례 T, card 1) | u, σ, 반력 ≤ 1e-6 | ≤ 4.9e-13 |
| TT4: scikit-fem 12.0.2 P1, 자체 후방 Euler 뒤 시각마다 탄성, 같은 메시(card 1, 사례 T) | 시각마다 T, u, σ, 반력 ≤ 1e-9 | 사례 T ≤ 1.1e-13; **card 1 1.0, 등록 기준 미충족**(아래); 사후 ≤ 6.0e-13 |
| TT5: 열원 없음, 모든 경계가 응력 없는 온도 | 정확히 0 | 정확 |
| TT6: element_order 2, 모르는 지지·열유속 이름, 느슨한 지지, E 없음, 과도가 아닌 연구, 출력 상한 | 풀이 전에 코드와 경로로 거부 | 충족 |
| TT7: 사례 T, 시각 161개 | 분해 한 번 | 한 번 |

- 0.2τ의 e_σ는 dt가 τ/20에서 τ/160으로 가는 동안 5.3e-2에서 3.1e-2로 줄고 평탄해집니다. h = 0.25 mm에서는 선형 사면체의
  공간 오차(τ에서 3.0e-2)가 시간 오차보다 커서 닫힌 해에 대해 잰 기울기가 평탄해집니다. 등록에서 이를 예상했고 기준은
  그대로 두었습니다. 공간 오차가 더 작은 e_T는 기울기 0.96으로 줄어듭니다.
  한 메시에서 비교하면(TT2d) 응력도 온도처럼 시간에 대해 1차로 수렴합니다.
- TT4에서 등록한 규칙은 시각마다의 차이를 그 시각 참조값의 최대로 나눕니다. card 1은 0.1 ms 전에는 열원이 없습니다. 그
  동안 실행의 온도 상승은 정확히 0이고(풀이가 상승분으로 계산), scikit-fem은 절대 온도 300 K를 풀기 때문에 2e-12 K의
  반올림이 남아, 그 네 시각에서 1.0이 됩니다. 그 결과를 본 뒤 모든 시각의 참조 최대값으로 나누는 정규화를 더했습니다(사후,
  기준 1e-9). card 1은 6.0e-13 이하, 사례 T는 3.9e-14입니다.
- 판별력은 결함 넷으로 등록했고, 판정 때 주입했으며 커밋하지 않았습니다. 넷 모두 등록 기준에서 실패했습니다.
  - 탄성이 열보다 한 시각 늦으면 TT1, TT2, TT4(2026-12-22 다시 주입: TT1과 TT2가 실패. TT2d는 차수가 0.989와
    0.995라 잡지 못함. 한 단계 늦는 것 자체가 1차 오차이기 때문)
  - 모든 시각을 초기 온도로 풀면 TT1, TT2, TT2w, TT3, TT4
  - 열원 창을 무시하면 TT0, TT1, TT2w
  - 첫 시각의 반력을 모든 시각에 보고하면 TT2, TT3, TT4

## 한계

- 좌굴하는 얇은 부품의 처짐은 풀지 않습니다. `W-THERMAL-BUCKLING`이 좌굴하는 시각을 적습니다
  ([얇은 부품의 좌굴](mechanics_thermoelastic3d.md#얇은-부품의-좌굴)).
- 단방향 결합입니다. 열탄성 열(Studio CAD 경로의 결합 루프에는 있음), 온도 의존 상수, 대변형이 없습니다.
- 선형 사면체만 씁니다. 굽힘이 지배하는 부품은 [정적 종류](mechanics_thermoelastic3d.md#한계)처럼 잠깁니다.
- 저장한 열 사이클의 [피로 수명](fatigue_life.md)은 요청하면 구합니다(`results.fatigue`).
- 열변형률 외의 하중은 없고, 지지는 0 변위만 잡습니다.
- 준정적 고체는 관성을 무시합니다. 열 시간 척도가 구조의 가장 낮은 주기보다 길 때 맞습니다.
- 저장 이력은 시각 수 × 메시로 커집니다. 위 상한이 약 400 MB를 넘는 배열을 거부합니다.
- 헤드리스입니다. Studio는 이 종류를 실행하지 않습니다.
