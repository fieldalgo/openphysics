# 설계 스펙트럼에 대한 3D 구성 요소의 최대 응답 (`mechanics.response_spectrum3d`)

[English](../../../../../packages/simcase/mechanics_response_spectrum3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.response_spectrum3d`는 지진이나 충격으로 지지가 흔들리는 `3d` 구성 요소 하나의 최대 변위, 응력,
지지 반력, 밑면 전단력을 추정합니다. 흔들림은 설계 응답 스펙트럼으로 줍니다. 가장 낮은 고유 모드들이 저마다
자기 주파수의 스펙트럼 값으로 응답하고, 모드별 최댓값을 SRSS나 CQC로 합칩니다. 풀이는
[`galerkin.response_spectrum3d.solve_response_spectrum_3d`](../galerkin/response_spectrum3d.md)이고, 방법과
한계는 그 쪽에 있습니다. 기하, 메시 경로, 경계 이름, 지지, 재료는
[`mechanics.modes3d`](mechanics_modes3d.md)와 같습니다. Studio는 이 유형을 열지 않습니다.

```json
{
  "openphysics": "0.3",
  "name": "Cantilever, response spectrum",
  "geometry": {"version": 1, "components": {"beam": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 100},
    "background": {"material": "steel"}}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7800 kg/m^3"}},
  "physics": {"quake": {
    "type": "mechanics.response_spectrum3d",
    "supports": {"x0": "fixed"},
    "excitation_direction": [0, 1, 0],
    "design_spectrum": {
      "modal_damping_ratio": 0.05,
      "period": {"unit": "s", "values": [0.0001, 0.01, 0.03, 0.5, 4.0]},
      "spectral_acceleration": {"unit": "m/s^2", "values": [3.0, 3.0, 7.5, 7.5, 0.9]}},
    "mode_count": 8,
    "combination": "cqc",
    "zero_period_acceleration": "3 m/s^2",
    "rigid_response": "lindley_yow",
    "element_order": 2}},
  "mesh": {"element_size": "20 mm"}
}
```

위의 상자는 소스에서 빌드하는 3D 메시 생성기 `meshloom`이 필요합니다. 단순한 상자는 [`layers` 피처
하나](../../capabilities.md#meshloom이-필요한-3d-형상)로 적으면 없어도 됩니다(그때 지지 `x0`의 이름은 `left`입니다).

```sh
python -m simcase example response_spectrum_cantilever -o cantilever.json
python -m simcase run cantilever.json
```

```python
from simcase import Document, run
result = run(Document.load("cantilever.json"))
result.frequency                          # (8,) Hz
result.cumulative_effective_mass_ratio    # (8,) 모드들이 나르는 질량의 비
result.displacement                       # (N, 3) m, 합친 최댓값, 밑면 기준
result.base_shear                         # (3,) N
```

**예제의 메시가 거칠어 실행이 경고합니다**([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)). `simcase run --strict`는 3으로 끝납니다. 보 두께에 요소가 2개입니다. 7 mm로 줄여도 6개가 안 되고 30초 넘게 걸립니다.

스펙트럼 값은 설명용입니다.
실행은 10절점 사면체에서 약 4초 걸립니다([요소 차수](#요소-차수)).

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | `mechanics.modes3d`와 같음 |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`. 이 키나 `prescribed_displacement` 가운데 하나는 필수. 잡힌 성분은 모두 밑면과 함께 움직임 |
| `physics.<name>.prescribed_displacement` | `{boundary: {"y": "0 mm", "z": "0 mm"}}`: [성분별로](mechanics_modes3d.md#성분별로-붙잡기) 0에 붙잡음 |
| `physics.<name>.mode_count` | 필수: 가장 낮은 모드 몇 개, 1–100 |
| `physics.<name>.excitation_direction` | 필수: 밑면이 움직이는 방향, 단위 없는 수 셋. 정규화됨 |
| `physics.<name>.design_spectrum.modal_damping_ratio` | 필수: 스펙트럼을 만든 감쇠비, 0과 1 사이. 모든 모드에 씀 |
| `physics.<name>.design_spectrum.frequency` 또는 `.period` | 하나만: 0보다 크고 엄격히 증가하는 꺾은점 둘 이상, `{"unit": "Hz", "values": […]}` 또는 `{"unit": "s", …}` |
| `physics.<name>.design_spectrum.spectral_acceleration` 또는 `.spectral_displacement` | 하나만: 꺾은점마다 유사 가속도 Sa 또는 변위 Sd, 0보다 큼 |
| `physics.<name>.combination` | 필수: `"cqc"` 또는 `"srss"` |
| `physics.<name>.zero_period_acceleration` | 선택, 예: `"3 m/s^2"`. 모드가 빠뜨린 질량의 정적 응답을 더함. 없으면 보정하지 않음 |
| `physics.<name>.rigid_response` | 선택, `"lindley_yow"`: 모드에서 바닥과 함께 움직이는 부분과 모드가 빠뜨린 질량을 부호대로 더함([강체 모드](#키)). 0보다 큰 `zero_period_acceleration`이 있어야 함. 없으면 `combination`만 씀 |
| `physics.<name>.accept` | `{"W-MODES-INCOMPLETE": "이유"}`, `{"W-CLOSE-MODES": "이유"}`, `{"W-RIGID-MODES": "이유"}`: 아래 경고를 인정함. [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고) `W-P1-LOCKING`도 같음 |
| `physics.<name>.element_order` | 1(선형 사면체, 기본) 또는 2(굽힘에서 잠기지 않는 10절점 사면체, [요소 차수](#요소-차수)) |
| `mesh.element_size` | 필수 |

중력 가속도의 배수로 적힌 스펙트럼은 9.80665를 곱하면 m/s²입니다. 여기서 `g`는 그램이므로 `{"unit": "g", …}`는 거부합니다.

꺾은점 사이의 스펙트럼은 로그-로그 축의 직선입니다. 밖으로 늘리지 않습니다. 꺾은점 범위 밖의 모드가 있으면
고유값을 푼 뒤 모드 번호와 주파수를 알리며 거부합니다(`design_spectrum`에서 `E-DOMAIN`).

키는 풀기 전에 검사합니다. 짝 가운데 둘 다 주거나 하나도 안 줌, 길이가 다른 목록, 영 벡터 방향, 0이나 1인
감쇠비를 그 경로에서 거부합니다. 하중(`traction`, `gauge_pressure`, `body_force_density` 등)은 이름을 들어
거부합니다. 이 유형은 지지를 흔들 뿐 물체에 하중을 받지 않습니다. `design_spectrum` 밖에 적은 스펙트럼 키,
Rayleigh 감쇠, 파워 스펙트럼 밀도도 거부합니다.

**모드가 모자랄 때.** 모드들이 전체 질량의 90 %보다 적게 나르고 `zero_period_acceleration`도 없거나 0이면
`W-MODES-INCOMPLETE`로 경고합니다. 최댓값이 너무 작게 나올 수 있습니다. 모드를 늘리거나 영주기 가속도를
주십시오. `--strict`에서는 인정하지 않은 이 경고의 종료 코드가 3입니다. 전체 질량에는 어떤 모드도 나르지 못하는
지지 쪽 질량이 들어 있어, 메시가 성기면 비가 낮아집니다.

`zero_period_acceleration`은 바닥과 함께 움직이는 모드만 보정합니다. 그 차이가 답을 바꿀 수 있으면 고유값을 한 번 더
풀어 다음 모드를 찾습니다. 그 모드부터 위로 스펙트럼이 아직 영주기 가속도보다 높고, 빠진 모드가 가장 큰 변위·응력·밑면 전단을 5 % 넘게 키울 수
있으면 이때도 `W-MODES-INCOMPLETE`로 경고합니다. 적힌 수는 상한입니다. 빠진 질량 전부를 그 위에서 가장 높은 스펙트럼
값으로 봅니다. 스펙트럼이 내려오는 곳까지 모드를 늘리십시오. 이 검사 전에는 축 방향으로 흔든 500 × 50 × 30 mm 강철 막대가
모드 1–6개에서 아무 말 없이 80–84 % 작게 나왔습니다(2026-12-24). 가볍거나 가는 부품이 있는 무작위 작은 물체 1,080개에서 부품마다의 가장 큰
응력과 지지마다의 힘을 모든 모드의 값과 견주면, 이 경고도 `W-RIGID-MODES`도 없는 풀이 3,099개 가운데 2개가 10 % 넘게 틀렸고 많게는 16 %였습니다.

**가까운 모드.** SRSS는 모드의 최댓값이 서로 무관하다고 봅니다. 정사각 단면의 두 굽힘 모드처럼 고유 진동수가 가까우면
그렇지 않습니다. `"srss"`이면 같은 모드로 CQC도 만들어 보고, 가장 큰 변위·응력·밑면 전단이 5 % 넘게 달라지면
`W-CLOSE-MODES`로 경고합니다. 결과는 SRSS 그대로입니다. `"cqc"`를 쓰십시오.

**강체 모드.** 스펙트럼의 정점보다 높은 모드는 일부가 바닥과 함께 움직이고, 스펙트럼이 영주기 가속도에 가까울수록 그 몫이 큽니다. 모든
모드의 그 부분과 빠진 질량은 같은 때에 오는데, SRSS와 CQC는 서로 무관하다고 보아 대개 작게 나옵니다. 그 부분을 부호대로 더할 때 가장 큰
변위·응력·밑면 전단이 5 % 넘게 달라지면 `W-RIGID-MODES`로 경고합니다. 결과는 그대로입니다. `rigid_response: "lindley_yow"`를 쓰면 그렇게
더하고(Lindley와 Yow, NRC Regulatory Guide 1.92의 방식; [방법](../galerkin/response_spectrum3d.md)) 경고가 없어집니다. 바닥과 함께
움직이는 몫을 영주기 가속도에 견주어 구하므로, 0보다 큰 `zero_period_acceleration`이 없으면 이 키를 거부합니다.

이 문서의 예제는 밑면 전단이 이 키로 176.5 N, 없으면 153.1 N입니다. 시간 이력과 견주면 평평한 설계 스펙트럼 둘의 실행 564개 가운데
402개가 키 없이 10 % 넘게 작았고, 키를 쓰면 16개입니다. 10 % 넘게 큰 것은 없습니다. 이 키가 다루지 못하는 것은 정점보다 훨씬 낮은,
정점 진동수의 3분의 1쯤 아래에 모드가 여럿인 경우입니다. 다른 스펙트럼 셋에서 그런 실행 320개 가운데 87개가 여전히 10 % 넘게, 많게는
27 % 작았고 그 가운데 65개에는 경고가 없었습니다([측정](../galerkin/response_spectrum3d.md)).

## 요소 차수

`element_order: 2`는 메시의 galerkin 10절점 `QuadraticMesh3D`에서 풉니다. 이때 지지는 그 면의 모든 꼭짓점과 모서리 절점을
잡습니다. 절점 배열은 모든 10절점 자유도에 있고, `tetrahedra`는 (T, 10), 응력은 사면체마다의 부피 평균, 배치는
`response-spectrum3d-p2-node-tet-regions-v1`이며, 요약에 `element_order`와 `mesh.quadratic_nodes`가 더해집니다. 없거나 `1`이면
문서는 전과 비트까지 같게 돕니다.

크기 상한은 변위 미지수 76,000개입니다. 75,141개의 꽉 찬 정육면체가 3,548 MiB로 상한을 정하는 4 GiB 선 아래입니다(BLAS
스레드 하나, 4코어 15 GiB Linux 컨테이너, 2026-12-24). 두께에 비해 요소가 얼마나 넓어도 되는지는
[조화 응답 문서](mechanics_harmonic3d.md#요소-차수)에 있습니다.

## 결과

결과 형식은 `mechanics.response_spectrum3d-result-v1`, 배치는 `response-spectrum3d-p1-node-tet-regions-v1`입니다.
`fields.npz`에는 메시, 잡힌 성분, 그리고 엔진 결과의 모든 배열이 그대로 들어갑니다. 이름도 엔진과 같고,
`frequency`(`natural_frequency`)와 `missing_mass_` 배열(`residual_`)만 다릅니다.

- 모드별: `frequency`, `participation_factor`, `effective_mass`, `effective_mass_ratio`,
  `cumulative_effective_mass_ratio`, `spectral_acceleration`, `modal_coordinate`, `modal_displacement`
  (n, N, 3), `modal_stress` (n, T, 3, 3), `modal_reaction_force` (n, N, 3), `modal_base_shear` (n, 3);
- 합친 값: `displacement` (N, 3), `stress` (T, 3, 3), `reaction_force` (N, 3), `base_shear` (3,);
- 영주기 가속도가 있으면 누락 질량 몫 `missing_mass_displacement`, `missing_mass_stress`, `missing_mass_reaction_force`,
  `missing_mass_base_shear`;
- `rigid_response`가 있으면 `rigid_response_coefficient` (n,), 모드마다 바닥과 함께 움직이는 몫.

`summary.json`에는 3D 역학 유형의 공통 정보, 필드 표, 경로, 영역, 재료, 메시, 지지, 읽은 스펙트럼과 선택, 그리고
다음이 있습니다.

| 요약 키 | 뜻 |
|---|---|
| `modes` | 모드별 주파수, 참여 계수, 유효 질량과 그 비, 누적 비, Sa. `rigid_response`가 있으면 바닥과 함께 움직이는 몫도 |
| `total_mass`, `all_mode_effective_mass`, `missing_mass` | kg: 물체, 모든 모드가 함께 나를 질량, 그 가운데 빠진 몫 |
| `peak_displacement_by_axis` | 축별로 합친 변위의 최댓값, 그 절점과 위치 |
| `peak_stress_by_component` | xx, yy, zz, yz, xz, xy마다 합친 응력의 최댓값(Pa), 그 사면체와 중심 |
| `base_shear` | N, 축별 |

합친 값은 성분마다 따로 구한, 부호 없는 최댓값입니다. 같은 때에 일어나지 않으므로 이것으로 변위 크기나
von Mises 응력을 만들지 않습니다.

같은 메시에서 문서 실행과 엔진 직접 호출은 똑같은 배열을 줍니다. `simcase.solve_response_spectrum3d(doc, mesh)`는
있는 메시나 되읽은 메시에서 풀고, `simcase.check_response_spectrum3d`는 `run`이 풀기 전에 거부하는 것을
거부합니다. 다른 형식으로 내보내기는 이 배치를 거부하므로 `fields.npz`를 읽으십시오.

## 검증

이 검사에서 "예제"는 등록할 때의 25 mm 메시입니다.

`tests/simcase/test_mechanics_response_spectrum3d.py`에 구현 전에 정한 검사가 있습니다(2026-12-23). Linux,
Python 3.12, OpenBLAS 스레드 하나, Haswell과 SkylakeX 커널에서 쟀고 판정은 같습니다. 모두 충족합니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| B1–B3 | 예제를 `simcase.run`, 있는 메시, 되읽은 메시, 저장본으로. 시험에 적은 SI 입력으로 부른 `solve_response_spectrum_3d`와 비교 | dtype·shape까지 모든 배열이 같음 | 같음 |
| RS1 | `mechanics.modes3d` 문서의 모드를 시험에서 직접 합침: 따로 쓴 일관 질량 행렬, 참여 계수, 로그-로그 스펙트럼, SRSS와 CQC 이중 합 | 최댓값의 1e-9 | ≤ 2.8e-15 |
| RS2 | 보(ν = 0)의 첫 굽힘 모드 셋의 유효 질량비, 12.5 mm. Euler–Bernoulli 0.6131, 0.1883, 0.0647 | 0.5, 1.5, 2.5 % | 0.06, 0.38, 1.16 % |
| RS3 | RS2의 모드 1을 50, 25, 12.5 mm로 | 오차의 크기가 줄어듦 | −0.51, −0.20, +0.06 % |
| U1 | 예제를 m, Pa, ms, mm/s²로 | 1e-9 | 같음 |
| W1 | 질량의 90 % 미만에서 보정이 있을 때와 없을 때, 90 % 이상 | 90 % 미만이고 보정이 없을 때만 경고 | 통과 |

RS3의 오차는 가장 고운 메시에서 부호가 바뀝니다. 입체는 보와 똑같지 않아(L/h = 20) 극한이 정확히 0이 아닙니다.
일부러 넣은 잘못 여덟 가지가 저마다 시험을 실패시킵니다. 주기를 주파수로 읽음, Sd를 Sa로 읽음, 합치는 법·영주기
가속도·방향·감쇠를 무시함, 경고를 늘 내거나 내지 않음입니다.

엔진 자체의 검증과, 등록 기준 가운데 맞추지 못한 하나는
[응답 스펙트럼 해석](../galerkin/response_spectrum3d.md)에 있습니다.

`element_order: 2`에서(2026-12-23에 코드보다 먼저 등록; `tests/galerkin/test_structural_time_and_base_p2.py`,
`tests/simcase/test_element_order_2_dynamics3d.py`):

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| O1, O2 | [`mechanics.harmonic3d`](mechanics_harmonic3d.md#검증)와 같음 | SHA-256 같음 | 같음 |
| R1 | 진동수, 유효 질량, 합친 최대 변위를 10절점 모드를 손으로 겹친 값과 비교 | 1e-8 | 2.9e-11 |
| R2 | 기저 가진: 작은 메시의 모든 모드의 유효 질량 합을 rᵀM_f M_ff⁻¹ M_fᵀr과 비교 | 1e-8 | 5.6e-16 |

## 한계

- 문서 하나에 방향 하나입니다. 여러 방향은 직접 합치십시오(SRSS 또는 100-30-30).
- 스펙트럼 정점 진동수의 3분의 1쯤보다 낮은 모드가 여럿이면, 어떤 설정에서도 최댓값이 경고 없이 10 % 넘게 작을 수 있습니다(필요한
  모드를 모두 넣고 25 %까지). 느린 모드와 빠른 모드를 합친 응답은 제곱평균에 비해 최댓값이 각 모드보다 더 큰데, SRSS와 CQC는 같다고
  봅니다. 만든 지반 운동으로 쟀고 실제 기록으로는 재지 않았습니다([엔진의 한계](../galerkin/response_spectrum3d.md#한계)).
- 감쇠비는 스펙트럼의 것 하나입니다. 건축 기준의 스펙트럼 모양은 없으니 꺾은점을 주십시오.
- 선형 사면체(`element_order: 1`)는 굽힘에 뻣뻣하며, 실행이 이를 경고합니다([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)). [`mechanics.modes3d`의 측정](mechanics_modes3d.md)을 보십시오. 예제를
  Euler–Bernoulli 보(40.90 Hz; 같은 처짐에서 첫 모드의 지지부 응력 2.60 MPa)와 비교하면 다음과 같습니다:

  | 요소 | f₁ | 가장 큰 최대 변위 | 가장 큰 최대 응력 성분 | 실행 시간 |
  |---|---|---|---|---|
  | 선형, 25 mm | 50.44 Hz | 82.4 µm | 1.99 MPa | 1초 |
  | 선형, 7.3 mm | 42.04 Hz | 138.1 µm | 3.58 MPa | 25초 |
  | 10절점, 20 mm(예제) | 41.02 Hz | 148.1 µm | 2.62 MPa | 4초 |

  가장 큰 응력은 고정한 면의 가장자리에 있고, 그곳의 응력은 특이합니다. 푸아송 비가 0보다 크면 요소를 줄일수록 크기의
  약 −0.3제곱으로 끝없이 자랍니다(40, 25, 20, 16.7 mm에서 2.06, 2.49, 2.62, 2.67 MPa). 응력은 고정단에서 떨어진 곳에서
  읽으십시오. 길이의 5 % 밖에서는 20 mm와 16.7 mm의 차이가 0.3 %입니다(2.22, 2.23 MPa).
- 크기 한도는 변위 미지수 100,000개(`element_order: 2`에서 76,000개), 모드별 배열의 값 50,000,000개입니다.
- 크기가 몇 µm인 부품에서는 고유값 풀이가 큰 부품보다 덜 수렴합니다.
- 헤드리스 전용입니다. Studio는 이 유형을 열지 않고, 다중물리로 묶을 수 없습니다.
- Linux에서 검증했습니다.
