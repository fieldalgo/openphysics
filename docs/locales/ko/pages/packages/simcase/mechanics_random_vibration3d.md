# 랜덤 기저 진동에 대한 3D 구성 요소의 RMS 응답 (`mechanics.random_vibration3d`)

[English](../../../../../packages/simcase/mechanics_random_vibration3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.random_vibration3d`는 가진대 위에서처럼 지지가 랜덤 가속도로 흔들리는 `3d` 구성 요소 하나의 RMS 변위,
가속도, 응력과, 이름을 준 점에서의 응답 밀도를 구합니다. 풀이는 가장 낮은 고유 모드들을 겹칩니다.
[`galerkin.random_vibration3d.solve_random_vibration_3d`](../galerkin/random_vibration3d.md)에 방법과 한계가
있습니다. 기하, 메시 경로, 경계 이름, 지지, 재료는 [`mechanics.modes3d`](mechanics_modes3d.md)와 같습니다. Studio는 이
유형을 열지 않습니다.

```json
{
  "openphysics": "0.3",
  "name": "Cantilever on a shaker",
  "geometry": {"version": 1, "components": {"beam": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 120, "ymin": 0, "ymax": 18, "zmin": 0, "zmax": 12},
    "background": {"material": "aluminium"}}}},
  "materials": {"aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"}},
  "physics": {"shaker": {
    "type": "mechanics.random_vibration3d",
    "supports": {"x0": "fixed"},
    "excitation_direction": [0, 0, 1],
    "frequency": {"unit": "Hz", "values": [20, 80, 350, 2000]},
    "base_acceleration_spectral_density": {"unit": "m^2/s^3", "values": [0.9617, 3.847, 3.847, 0.6732]},
    "modal_damping_ratio": 0.02,
    "mode_count": 6,
    "response_points": {"tip": ["120 mm", "0 mm", "0 mm"]},
    "element_order": 2}},
  "mesh": {"element_size": "4 mm"}
}
```

위의 상자는 `pip install "openphysics[cad]"`로 설치하는 3D 메시 생성기 `meshloom`이 필요합니다. 단순한 상자는 [`layers` 피처
하나](../../capabilities.md#meshloom이-필요한-3d-형상)로 적으면 없어도 됩니다(그때 지지 `x0`의 이름은 `left`입니다).

```sh
python -m simcase example random_vibration_cantilever -o shaker.json
python -m simcase run shaker.json
```

```python
from simcase import Document, run
result = run(Document.load("shaker.json"))
result.rms_displacement                       # (N, 3) m, 밑면 기준
result.rms_acceleration                       # (N, 3) m/s^2, 절대 가속도
result.frequency, result.displacement_spectral_density[:, 0, 2]   # Hz, 끝점의 z 방향 m^2/Hz
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | `mechanics.modes3d`와 같음 |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`. 이 키나 `prescribed_displacement` 가운데 하나는 필수. 잡힌 성분은 모두 밑면과 함께 움직임 |
| `physics.<name>.prescribed_displacement` | `{boundary: {"y": "0 mm", "z": "0 mm"}}`: [성분별로](mechanics_modes3d.md#성분별로-붙잡기) 0에 붙잡음 |
| `physics.<name>.mode_count` | 필수: 가장 낮은 모드 몇 개, 1–100 |
| `physics.<name>.excitation_direction` | 필수: 밑면이 움직이는 방향, 단위 없는 수 셋. 정규화됨 |
| `physics.<name>.frequency` | 필수: 밀도의 꺾은점 둘 이상, 0보다 크고 엄격히 증가 |
| `physics.<name>.base_acceleration_spectral_density` | 필수: 꺾은점마다 단측 밀도, 0보다 큼. 단위 `m^2/s^3`은 (m/s²)²/Hz와 같음 |
| `physics.<name>.modal_damping_ratio` | 임계 감쇠에 대한 비, 0보다 크고 1보다 작음(2 %는 `0.02`). 수 하나, 또는 모드마다 하나씩 `{"values": […]}`. 과감쇠 모드(1 이상)는 Rayleigh 계수로 주거나 엔진을 직접 부릅니다 |
| `physics.<name>.mass_proportional_damping_coefficient`, `.stiffness_proportional_damping_coefficient` | 감쇠비 대신 쓰는 Rayleigh 감쇠, 예: `"30 1/s"`, `"2e-6 s"` |
| `physics.<name>.response_points` | 선택: `{이름: [x, y, z]}`, 응답 밀도를 저장할 점 |
| `physics.<name>.accept` | `{"W-MODES-INCOMPLETE": "이유"}`: 아래 경고를 인정함. [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고) `W-P1-LOCKING`도 같음 |
| `physics.<name>.element_order` | 1(선형 사면체, 기본) 또는 2(굽힘에서 잠기지 않는 10절점 사면체, [요소 차수](#요소-차수)) |
| `mesh.element_size` | 필수 |

g²/Hz 값은 9.80665² = 96.17을 곱하면 m²/s³입니다. 여기서 `g`는 그램이므로 `g^2/Hz`라고 쓰면 거부합니다. 꺾은점
사이의 밀도는 로그-로그 축의 직선이고, 그 밖에서는 0입니다.

감쇠는 꼭 주어야 합니다. 감쇠비나 0보다 큰 Rayleigh 계수를 주되, 둘을 함께 주지 않습니다.

**응답 점은 메시 절점입니다.** 기하의 꼭짓점은 늘 절점입니다. 메시 최대 크기의 1e-9 안에서 절점과 맞지 않는 점은
가장 가까운 절점의 위치를 알리며 풀기 전에 거부합니다. 그 절점으로 옮기지 않습니다.

**모드가 모자랄 때.** 가장 높은 모드가 마지막 꺾은점보다 낮으면 `W-MODES-INCOMPLETE`로 경고합니다. 대역 안의 모드가
빠졌을 수 있습니다. 모드를 늘리십시오. `--strict`에서는 인정하지 않은 이 경고의 종료 코드가 3입니다.

대역보다 위에 있는 모드도 용수철처럼 바닥을 따라 움직입니다. 그 모드들이 가장 큰 RMS 변위나 응력을 추정으로 4 % 넘게
바꾸면 이때도 경고합니다. 물체를 축 방향으로 흔드는데 축 방향 모드가 빠진 경우가 그렇습니다. 이 검사 전에는 그런 막대의 변위와
응력이 아무 말 없이 거의 0으로 나왔습니다(2026-12-24). 추정은 빠진 모드의 정적 응답을 구한 모드에 더하되, 구한 가장 높은
진동수에 있는 모드만큼 키웁니다. 결과 자체에는 더하지 않습니다. 경고가 없다고 지지부 근처나 물체의 가벼운 부품까지 수렴한 것은 아닙니다.
그곳의 응력과 가속도는 느리게 수렴합니다. 가속도를 읽으려면 마지막 꺾은점의 1.5배까지 모드를 구하고, 가벼운 부품의 응력은 모드를 늘려
다시 풀어 보십시오([잰 값](../galerkin/random_vibration3d.md#한계)).

하중, 설계 스펙트럼, `response_nodes`는 이름을 들어 거부합니다.

## 요소 차수

`element_order: 2`는 메시의 galerkin 10절점 `QuadraticMesh3D`에서 풉니다. 이때 지지는 그 면의 모든 꼭짓점과 모서리 절점을
잡습니다. 절점 배열은 모든 10절점 자유도에 있고, `tetrahedra`는 (T, 10), 응력은 사면체마다의 부피 평균, 배치는
`random-vibration3d-p2-node-tet-regions-v1`이며, 요약에 `element_order`와 `mesh.quadratic_nodes`가 더해집니다. 응답 점은 모서리의
가운데 절점이어도 됩니다. 없거나 `1`이면
문서는 전과 비트까지 같게 돕니다.

크기 상한은 변위 미지수 76,000개입니다. 75,141개의 꽉 찬 정육면체가 3,400 MiB로 상한을 정하는 4 GiB 선 아래입니다(BLAS
스레드 하나, 4코어 15 GiB Linux 컨테이너, 2026-12-24). 두께에 비해 요소가 얼마나 넓어도 되는지는
[조화 응답 문서](mechanics_harmonic3d.md#요소-차수)에 있습니다.

## 결과

결과 형식은 `mechanics.random_vibration3d-result-v1`, 배치는 `random-vibration3d-p1-node-tet-regions-v1`입니다.
`fields.npz`에는 메시, 잡힌 성분, 엔진의 배열이 그대로 들어갑니다.

- 적분 격자 `frequency` (F,)와 그 위의 `base_acceleration_spectral_density` (F,);
- 모드별: `modal_frequency`(엔진의 `natural_frequency`), `modal_damping_ratio`, `participation_factor`,
  `effective_mass`;
- `rms_displacement` (N, 3), `rms_acceleration` (N, 3), `rms_stress` (T, 3, 3);
- 응답 점이 있으면 문서의 순서대로 `response_node_ids` (P,), `displacement_spectral_density` (F, P, 3),
  `acceleration_spectral_density` (F, P, 3).

격자는 가장 덜 감쇠된 모드의 반파워 대역폭에 점 8개(galerkin의 기본값)를 두고 꺾은점을 더한 것입니다. 밀도가
가파르게 바뀌는 꺾은점 사이에는 점을 더 둡니다. 이백만 점이
넘는 격자는 `frequency`에서 거부합니다. 요소 응력의 밀도는 저장하지 않고 RMS 응력만 저장합니다.

`summary.json`에는 3D 역학 유형의 공통 정보, 필드 표, 경로, 영역, 재료, 메시, 지지와 다음이 있습니다.

| 요약 키 | 뜻 |
|---|---|
| `base_excitation` | 읽은 꺾은점과 대역 전체의 입력 RMS |
| `modes` | 모드별 주파수, 감쇠비, 참여 계수, 유효 질량과 그 비 |
| `total_mass`, `all_mode_effective_mass` | kg: 물체, 그리고 모든 모드가 함께 나를 질량 |
| `largest_rms_displacement_by_axis`, `largest_rms_acceleration_by_axis` | 축별 값, 그 절점과 위치 |
| `largest_rms_stress_by_component` | xx, yy, zz, yz, xz, xy마다 값(Pa), 그 사면체와 중심 |
| `response_points` | 점별 절점, 위치, RMS 변위와 가속도 |

변위는 밑면 기준이고 가속도는 절대값(절대 좌표 기준)입니다. RMS는 표준편차 하나이지 최댓값이 아닙니다. 같은
메시에서 문서 실행과 엔진 직접 호출은 똑같은 배열을 줍니다. `simcase.solve_random_vibration3d(doc, mesh)`는 있는
메시나 되읽은 메시에서 풀고, `simcase.check_random_vibration3d`는 `run`이 풀기 전에 거부하는 것을 거부합니다. 다른
형식으로 내보내기는 이 배치를 거부하므로 `fields.npz`를 읽으십시오.

## 검증

이 검사에서 "예제"는 등록할 때의 4 mm 메시입니다.

`tests/simcase/test_mechanics_random_vibration3d.py`에 구현 전에 정한 검사가 있습니다(2026-12-23). Linux, Python 3.12,
OpenBLAS 스레드 하나, Haswell과 SkylakeX 커널에서 쟀고 판정은 같습니다. 모두 충족합니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| B1–B3 | 예제를 `simcase.run`, 있는 메시, 되읽은 메시, 저장본으로. 시험에 적은 SI 입력으로 부른 `solve_random_vibration_3d`와 비교 | dtype·shape까지 모든 배열이 같음 | 같음 |
| RV1 | 모드 하나, [f₁/100, 100 f₁]의 평평한 밀도. 끝점의 RMS 변위를 Miles 식과 적응 구적으로. 모드는 `mechanics.modes3d` 문서에서, 질량 행렬은 시험에서 따로 씀 | 1e-3, 1e-5 | 1.3e-4, 2.1e-6 |
| RV2 | 예제 입력의 RMS를 멱법칙의 닫힌 식과 비교 | 1e-4 | 1.4e-6 |
| U1 | 예제를 m, Pa, kHz로 | 1e-9 | 같음 |
| W2 | 가장 높은 모드가 대역 끝보다 낮을 때와 높을 때 | 낮을 때만 경고 | 통과 |
| 점의 밀도(재기 전에 더함) | 끝점의 변위·절대 가속도 밀도를 시험에 따로 쓴 중첩과 비교. 모드별 감쇠비와 Rayleigh 감쇠 | 최댓값의 1e-9 | ≤ 8.1e-15 |

일부러 넣은 잘못 여덟 가지가 저마다 시험을 실패시킵니다. 방향이나 감쇠를 무시함, Rayleigh 계수를 바꿔 넣음, 다른
절점을 씀, 점을 가장 가까운 절점으로 옮김, 성긴 격자, 경고를 늘 내거나 내지 않음입니다.

`element_order: 2`에서(2026-12-23에 코드보다 먼저 등록; `tests/galerkin/test_structural_time_and_base_p2.py`,
`tests/simcase/test_element_order_2_dynamics3d.py`):

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| O1, O2 | [`mechanics.harmonic3d`](mechanics_harmonic3d.md#검증)와 같음 | SHA-256 같음 | 같음 |
| R1 | 진동수와 RMS 변위를 10절점 모드를 손으로 겹친 값과 비교 | 1e-8 | 1.6e-11 |
| R2 | 기저 가진: 작은 메시의 모든 모드의 유효 질량 합을 rᵀM_f M_ff⁻¹ M_fᵀr과 비교 | 1e-8 | 5.6e-16 |

## 한계

- 한 방향의 병진 입력 하나입니다. 회전, 서로 상관된 여러 축, 여러 입력은 없습니다.
- 요청한 모드만 응답하고 나머지는 보정하지 않습니다. 지지 근처의 절대 가속도와 응력은 `mode_count`에 대해 느리게
  수렴합니다.
- von Mises RMS, 피크 계수, 밀도에서 구하는 피로는 없습니다.
- 선형 사면체(`element_order: 1`)는 굽힘에 뻣뻣하며, 실행이 이를 경고합니다([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)). [`mechanics.modes3d`의 측정](mechanics_modes3d.md)을 보십시오.
예제의 첫
  진동수는 4 mm 선형 사면체에서 762.2 Hz, 1.6 mm에서 701.2 Hz(8초), 예제의 4 mm 10절점 사면체에서 686.1 Hz(2초)이고,
  Euler–Bernoulli 보는 685.4 Hz입니다. 가장 큰 응력은 고정한 면의 가장자리에 있고, 그곳의 응력은 특이합니다(위 메시에서
  2.34, 3.00, 2.06 MPa). 푸아송 비가 0보다 크면 요소를 줄일수록 크기의 약 −0.3제곱으로 끝없이 자랍니다(10절점 4, 3, 2.4 mm에서
  2.06, 2.09, 2.22 MPa). 응력은 고정단에서 떨어진 곳에서 읽으십시오. 길이의 5 % 밖에서는 1.71, 1.76, 1.79 MPa입니다.
- 크기 한도는 변위 미지수 100,000개(`element_order: 2`에서 76,000개), 모드별 배열의 값 50,000,000개입니다.
- 크기가 몇 µm인 부품에서는 고유값 풀이가 큰 부품보다 덜 수렴합니다.
- 헤드리스 전용입니다. Studio는 이 유형을 열지 않고, 다중물리로 묶을 수 없습니다.
- Linux에서 검증했습니다.
