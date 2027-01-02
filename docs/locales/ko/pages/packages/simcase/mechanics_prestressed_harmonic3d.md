# 정적 하중을 받는 3D 구성 요소의 조화 응답 (`mechanics.prestressed_harmonic3d`)

[English](../../../../../packages/simcase/mechanics_prestressed_harmonic3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.prestressed_harmonic3d`는 정적 하중으로 응력이 걸린 `3d` 구성 요소가 준 진동수로 변하는 하중에 어떻게
답하는지 구합니다. 도는 엔진에 볼트로 조인 브래킷, 당겨진 채 옆으로 흔들리는 봉, 단단한 벽 사이에서 데워져 음압을 받는
판이 그 예입니다. 공진은 무하중 부품의 진동수가 아니라
[`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md)의 진동수에 섭니다.
[`galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d`](../galerkin/prestressed_harmonic3d.md)에 방법과 한계가
있습니다. Studio는 이 유형을 실행하지 않습니다. Python이나 명령줄을 쓰십시오.

예제 [`prestressed_harmonic_tension_bar.json`](../../../../../../examples/simcase/prestressed_harmonic_tension_bar.json)은 모드
문서의 봉입니다. 10 × 10 × 200 mm 강철 봉을 100 MPa로 당긴 뒤 양 끝을 고정하고 옆으로 흔듭니다.

```json
{
  "openphysics": "0.3",
  "name": "Steel bar, pulled, held at both ends and shaken sideways",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 200},
    "background": {"material": null},
    "features": [{"name": "bar", "type": "layers", "z0": 0,
                  "layers": [{"name": "bar", "thickness": 200, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
  "physics": {"bar": {
    "type": "mechanics.prestressed_harmonic3d",
    "supports": {"z0": "fixed", "z1": "fixed"},
    "prestress_supports": {"z0": "fixed"},
    "static_load": {"traction": {"z1": ["0 Pa", "0 Pa", "100 MPa"]}},
    "harmonic_load": {"body_force_density": ["1000 kN/m^3", "0 N/m^3", "0 N/m^3"]},
    "frequency": {"unit": "Hz", "values": [0, 600, 1200, 1250, 1400, 1500]},
    "mass_proportional_damping_coefficient": "80 1/s",
    "element_order": 2}},
  "mesh": {"element_size": "5 mm"}
}
```

```sh
python -m simcase run examples/simcase/prestressed_harmonic_tension_bar.json -o bar
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/prestressed_harmonic_tension_bar.json"))
result.maximum_displacement_amplitude   # (6,) m: 2.40e-6, 3.03e-6, 1.37e-5, 2.27e-5, 2.01e-5, 8.52e-6
result.displacement                     # (6, N, 3), 복소수, m: 진동만의 값
result.static_displacement              # (N, 3), m: 100 MPa에서의 정적 해
```

당기는 힘이 첫 공진을 1284.5 Hz에서 1322.5 Hz로 옮깁니다. 당기지 않으면 같은 하중이 1250 Hz에서 4.79e-5 m, 1400 Hz에서
1.37e-5 m를 냅니다. 두 진동수는 공진에서 5 % 떨어져 있습니다. 공진에서 1.7 % 떨어진 1300 Hz의 진폭은 이 메시에서 6.93e-5 m, 2.5 mm 요소에서
7.65e-5 m입니다. 공진이 0.2 %만 옮겨 가도 진폭이 10 % 달라지기 때문입니다.

## 하중 두 벌

| 키 | 하는 일 | 받는 것 |
|---|---|---|
| `physics.<name>.static_load` | 변하지 않고 응력을 줌 | `traction`, `gauge_pressure`, `body_force_density`, 그리고 [열응력](mechanics_buckling3d.md) 키 `stress_free_temperature`와 `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` |
| `physics.<name>.harmonic_load` | 물체를 흔듦: exp(−iωt)로 변하는 하중의 진폭, 모두 같은 위상 | `traction`, `gauge_pressure`, `body_force_density` |

둘 다 필수이고 저마다 하중이 하나는 있어야 합니다. 하중 키를 항목에 바로 적으면 두 자리를 모두 알려 주며 거부하므로,
하중의 종류를 잘못 읽지 않습니다. 정적 하중이 없으면 [`mechanics.harmonic3d`](mechanics_harmonic3d.md)를 쓰십시오. 정적
하중은 정적 풀이의 지지로, 조화 하중은 진동의 지지로 검사합니다. 두 벌은 서로 겹치는 선택에 걸 수 있습니다.

## 그 밖의 키

| 키 | 뜻 |
|---|---|
| `materials.<m>` | [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md#키)와 같음 |
| `physics.<name>.supports`, `.prescribed_displacement` | 거기와 같음: 진동하는 물체를 면 전체로, 성분별로 잡는 것 |
| `physics.<name>.prestress_supports`, `.prestress_displacement` | 거기와 같음: 정적 풀이에서 대신 잡는 것 |
| `physics.<name>.element_order` | 필수: 기본값 없는 `1`이나 `2`. 선형 사면체는 굽힘에서 잠기므로 가늘거나 얇은 부품에는 `2`를 쓸 것 |
| `physics.<name>.frequency` | 필수: 0 이상의 서로 다른 값 1–100개 |
| `physics.<name>.mass_proportional_damping_coefficient` | α ≥ 0 (1/s), 없으면 감쇠 없음 |
| `physics.<name>.stiffness_proportional_damping_coefficient` | β ≥ 0 (s), 없으면 감쇠 없음 |
| `physics.<name>.accept` | `{"W-PRESTRESS-UNSTABLE": "이유"}`나 `W-PRESTRESS-SUPPORT-RELEASED`: 경고를 인정함. [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고) `W-P1-LOCKING`과 `W-P2-THIN-PLATE`도 같음 |
| `mesh.element_size` | 필수 |

**감쇠.** α와 β는 Rayleigh 계수입니다. α만으로 진동수 f에서 감쇠비 ζ를 주려면 α = 4πfζ입니다. 1322.5 Hz의 0.5 %는
83 1/s입니다. **β는 탄성 강성에만 곱하고 정적 응력이 주는 강성에는 곱하지 않습니다.** 재료 안의 손실은 변형률에서 생기기
때문입니다. 요약의 `damping_note`에도 적습니다. β를 접선 강성 전체에 곱하는 프로그램은 같은 β에서 다른 감쇠를 냅니다.
`modal_damping_ratio`는 거부합니다. 이 유형은 모드 없이 풉니다.

**예응력의 두 경고**는 [모드 문서](mechanics_prestressed_modes3d.md#키)의 것과 뜻이 같습니다. `W-PRESTRESS-UNSTABLE`은 정적 하중이
정적 지지만으로는 물체를 이미 좌굴시켜 응답이 실제 상태의 값이 아니라는 뜻이고, `W-PRESTRESS-SUPPORT-RELEASED`는 정적
풀이가 진동에는 없는 것을 잡는다는 뜻입니다. `--strict`에서는 인정하지 않은 경고의 종료 코드가 3입니다.

**가늘거나 얇은 물체를 선형 사면체로 풀면** 너무 뻣뻣해져 공진이 자리를 옮깁니다. 위 예제의 `element_order`를 1로 바꾸면
1250 Hz의 진폭이 2.27e-5 m가 아니라 3.06e-6 m로 나옵니다. 풀기 전에 `W-P1-LOCKING`을 내며, `element_order: 2`에서는 얇은 판에
비해 긴 요소에 `W-P2-THIN-PLATE`를 냅니다.

푼 뒤에 거부하는 것(`E-DOMAIN`)은 둘입니다. 좌굴 하중 이상의 정적 하중은 `physics.<name>.static_load`에서, 감쇠가 없고
계가 수치적으로 특이한 진동수는 `physics.<name>.frequency`에서 거부합니다. 감쇠가 작은 공진 가까이에서는 응답이 크지만
유한하며 거부하지 않습니다.

## 결과

결과 형식은 `mechanics.prestressed_harmonic3d-result-v1`, 배치는 `prestressed-harmonic3d-p1-node-tet-regions-v1`
(`element_order: 2`에서는 `…-p2-node-tet-regions-v1`), 시간 규약은 exp(−iωt)입니다. `fields.npz`에는 메시,
`frequency`(F,), 복소수 `displacement`(F, N, 3), `stress`(F, T, 9; xx, xy, xz, yx, …, zz), 관성과 감쇠를 포함한
`reaction_force`(F, N, 3)가 있습니다. `relative_residual`(F,), 진동과 정적 풀이에서 잡힌 성분, 열응력이 있으면
`temperature`도 있습니다. `element_order: 2`에서 절점 배열은 10절점 메시 위의 값이고 응력은 요소의 부피 평균입니다.

**`displacement`, `stress`, `reaction_force`는 진동만의 값입니다.** 정적 해는 `static_displacement`(N, 3)와
`static_stress`(T, 3, 3)로 따로 저장하며 더하지 않습니다. 어느 순간의 전체 값은
u(t) = u_static + Re[u exp(−iωt)]입니다.

`summary.json`에는 3D 역학 유형의 공통 항목, 두 벌의 지지, 준 대로의 `static_load`와 `harmonic_load`(SI), 감쇠 계수,
진동수마다 가장 큰 변위 진폭과 그 절점과 자리, 지지별 반력, 잔차가 있습니다. `static_state`는 가장 큰 정적 변위와
von Mises 응력을, `unstable_static_modes`는 첫 경고의 근거가 된 수를 줍니다.

같은 메시에서 문서의 실행과 엔진의 직접 호출은 똑같은 배열을 냅니다. `simcase.solve_prestressed_harmonic3d(doc, mesh)`는
이미 있는 메시나 되읽은 메시에서 풀고, `simcase.check_prestressed_harmonic3d`는 `run`이 풀기 전에 거부하는 것을
거부합니다. 다른 형식으로 내보내기는 이 배치를 거부합니다. `fields.npz`를 읽으십시오.

## 검증

구현 전(2026-12-23)에 정했고 `tests/simcase/test_mechanics_prestressed_harmonic3d.py`와
`tests/simcase/test_crosscheck_skfem_prestressed_harmonic3d_documents.py`에 있습니다. Linux, Python 3.12, OpenBLAS 스레드
하나로 쟀습니다. PH5 말고는 모두 충족합니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| PH1 | 예제, 그리고 재료 둘에 열과 모든 하중을 준 문서, 두 요소 차수. 시험이 적은 SI 입력으로 부른 엔진과 비교 | 모든 배열이 같음 | 같음 |
| PH2 | L/b = 20, ν = 0, 좌굴 하중의 2, −0.5, −0.9배 축력을 받고 양 끝을 고정한 봉. 고른 체적력과 질량 감쇠, b/2 크기 10절점 사면체, 첫 진동수의 0, 0.5, 0.9, 1.1, 2배. 가운데를 양 끝 고정 Timoshenko 보와 비교 | 진폭 ≤ 2 %, 위상 ≤ 2° | ≤ 1.2 %, ≤ 0.25° |
| PH3 | 같은 경우를 b, b/2, b/4로, 진폭 | 감소, 가장 고운 값 ≤ 2 % | 최대 17 %, 1.2 %, 0.12 % |
| PH4 | 크기 0인 정적 하중, `element_order: 1`, `mechanics.harmonic3d`와 비교 | ≤ 1e-10 | 3.3e-14 |
| PH5 | 좌굴 하중의 0.9배에서 0 Hz, 길이 200 mm 외팔보, 확장 정밀도로 푼 K + K_σ의 정적 처짐과 비교 | ≤ 1e-9 | **미충족**: BLAS 커널 넷에서 5.4e-10, 7.8e-10, 1.2e-9, 1.7e-9 |
| PH6 | 한 주기 동안 조화 하중이 한 일과 두 감쇠가 쓴 에너지, 두 요소 차수 | ≤ 1e-9 | 1.8e-13 |
| PH7 | 모든 하중과 두 감쇠를 준 PH1의 문서를 저장된 메시에서 scikit-fem 12.0.2와 비교, 0, 2, 9 kHz, 두 요소 차수: 변위와 반력 | ≤ 1e-8 | 1.1e-12 |
| PH8 | 감쇠 없이 `mechanics.prestressed_modes3d` 문서의 진동수에서 | 거부, 또는 0.1 % 옆 응답의 100배 이상 | 거부 |
| PH9 | 예제를 mm·GPa와 m·MPa로 적음 | ≤ 1e-9 | 같음 |
| PH10 | 정적 지지의 좌굴 하중의 0.99배와 1.01배인 정적 하중, 풀린 지지 | 말 없음과 알림, 알림 | 그대로 |
| PH11 | 기존 모드·조화·응답 스펙트럼·불규칙 진동·회전 문서의 바꾸기 전과 후. 손으로 한 번 비교했고 되풀이하는 시험은 없음 | 모든 배열이 같음 | 같음 |
| PH12 | 감쇠비 0.5 %, 모드 문서의 첫 진동수 둘레 ±3 %를 0.1 % 간격으로 훑음, 좌굴 하중의 2, 0, −0.5배 | 봉우리 하나가 0.1 % 이내, 무하중 진동수에는 없음 | 그 진동수 위 |

PH4–PH6은 정확도가 아니라 일관성 검사입니다.

**PH5.** 이만큼 가는 봉이 이만큼 좌굴에 가까우면 배정밀도의 한계에 닿습니다. 시험이 배정밀도로 그냥 푼 해도 같은 비교에서
커널에 따라 2e-10–7e-9 벗어납니다. 이 결과를 본 뒤 시험의 봉을 100 mm로 바꾸었고, 거기서는 같은 커널 넷에서 차이가
1.7e-10 이하입니다. 결과를 보고 고른 경우이므로 등록한 기준을 대신하지 않습니다. 문턱과 엔진은 바꾸지 않았습니다.

일부러 넣은 고장 열여섯 가지를 시험했습니다. 하중 두 벌 맞바꿈, 응력 강성을 빼거나 뒤집음, 응력 강성에도 β를 곱함, 감쇠의
부호, 정적 지지 무시, 감쇠를 뺀 반력, 진동수 순서 바꿈이 그 예입니다. 열다섯에서 이 시험들이, 응답에 정적 응력을 더한
고장에서는 엔진의 시험이 실패했습니다. 나머지 하나는 한 선택의 면에 이웃 면의 하중을 준 것인데 놓쳤습니다. 겹친 선택의
검사를 넓혔고 지금은 잡습니다.

## 한계

- 변형 전 형상 둘레의 작은 진동이며 응력은 선형 정적 해입니다. 큰 정적 변위, 접촉, 회전은 다루지 않습니다. 압력은 방향을
  지키며 변형을 따라가지 않습니다.
- [양 끝이 핀인 막대](mechanics_prestressed_modes3d.md#양-끝이-핀인-막대)는 절반만 풀 수 있고, 그 모델은 가운데에 대해 대칭인 하중에만 맞습니다.
- 조화 하중은 모두 같은 위상입니다. 위상이 있는 하중은 [엔진](../galerkin/prestressed_harmonic3d.md)으로 푸십시오. 지지를
  흔드는 것은 받지 않습니다.
- 시간에 따라 변하는 온도는 조화 하중으로 받지 않습니다.
- 공진 가까이에서 진폭은 준 감쇠와 메시가 진동수에 주는 오차를 따릅니다. 둘 다 확인하십시오.
- 크기 한도는 [모드 문서](mechanics_prestressed_modes3d.md#한계)의 것에 더해
  F × (6N + 9T) ≤ 40,000,000개의 복소수 값입니다(F 진동수, N 절점, T 사면체).
- 등방 상수 재료이며 모든 경계면은 붙어 있습니다. Linux에서 검증했습니다.
