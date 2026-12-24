# 압전 3D 구성 요소의 조화 응답과 어드미턴스(`piezoelectric.harmonic3d`)

[English](../../../../../packages/simcase/piezoelectric_harmonic3d.md) | **한국어**

[문서 홈](../../index.md)

`piezoelectric.harmonic3d`는 버전 1 기하 블록의 `3d` 구성 요소 하나의 정상 응답을 주파수 목록에서
계산합니다. 손실이 없거나 재료 손실이 있습니다. 페이저는 `exp(-i omega t)` 규약입니다. 0이 아닌 전압 `V`의 전극이 정확히 하나면 그 전극의 어드미턴스
`Y = I / V`(`I = -i omega Q`, 전극으로 들어가는 전류)와 임피던스 `Z = 1 / Y`를 보고합니다. 종류
`piezoelectric_dynamic3d`의 두 번째 타입이며 [`piezoelectric.modes3d`](piezoelectric_modes3d.md)와 함께 있습니다.
기하, 메시 경로, 경계 이름, 지지, 전극, 하중은 [`piezoelectric.static3d`](piezoelectric_static3d.md)와 같습니다.
풀이는 [`galerkin.piezoelectric3d.solve_piezoelectric_harmonic_3d`](../galerkin/piezoelectric3d.md)이고 1차 또는 2차
사면체를 씁니다. Studio의 3D 보기가 이 타입을 설정하고 실행하고 보여 줍니다
([Studio 3D](studio_3d.md#자기와-압전-종류)).

예제 [`examples/simcase/piezo_thickness_admittance.json`](../../../../../../examples/simcase/piezo_thickness_admittance.json)은
모드 예제의 기둥(PZT-4, 0.0625 × 0.0625 × 1 mm, 옆면 롤러, `z`로 자유)에 `z0` 0 V, `z1` 1 V를 주고 0.5, 1, 1.5,
2.5, 3 MHz에서 풉니다. 공진은 2.007 MHz, 반공진은 2.277 MHz 근처이므로 목록이 둘을 감쌉니다.

## 키

`materials.<m>`: `piezoelectric.static3d`의 텐서와 `mass_density`(> 0). 선택으로 재료 손실을 줍니다. 각각
`[0, 1]` 안의 수이고, 없으면 0입니다.

- `mechanical_loss_factor` `eta`: `c^E (1 - i eta)`, 기계 품질 계수 `Q_m`의 역수.
- `loss_tangent` `tan delta`: `eps^S (1 + i tan delta)`.

주파수와 무관하며 영역 표로 엔진에 갑니다([3D 압전](../galerkin/piezoelectric3d.md) 참고). 다른 타입은
거부합니다(`E-CONTRACT`).

`physics.<n>`:

| 키 | 뜻 |
|---|---|
| `type` | `"piezoelectric.harmonic3d"` |
| `frequency` | 주파수 하나 또는 1~1000개의 태그 배열, 각각 한 번, `>= 0`; 0 Hz는 정적 풀이이며 모든 강체 운동을 잡는 지지가 필요 |
| `electric_potential` | `{경계: 전압}`, 하나 이상: 전극마다 전압 진폭 |
| `floating_electrodes` | `[경계, ...]`: 개방 전극, 전체 전하 0 |
| `supports` | `{경계: "fixed" \| "roller"}`, 0 Hz보다 높으면 선택 |
| `traction`, `gauge_pressure`, `body_force_density`, `surface_charge_density` | 같은 위상의 하중 진폭, `piezoelectric.static3d`와 같음 |
| `element_order` | 1(기본) 또는 2 |

**굽는 것에는 `element_order: 2`를 쓰십시오.** 차수 1에서는 절반 이상의 진동수에서 선형 사면체가 지나치게 뻣뻣하면 `W-P1-LOCKING`이 납니다. c^E에 변형률을 곱한
값으로 잰 [추정](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때)이 5 %를 넘거나, [층마다의 고른 변형](../galerkin/stress_recovery.md#고른-변형이-가린-나머지)을 빼고
나머지를 관성과 견준 값이 17 %를 넘는 진동수를 셉니다. 한 진동수에서 같은 메시의 10절점 사면체와 10 % 넘게 다른 새 띠와 패치 122개 가운데 119개를 알렸고, 조용했던
셋은 두께에 요소가 6개와 8개인 한 겹 띠로 11~18 % 틀렸습니다. 2 % 안으로 맞은 44개 가운데 4개에도 경고가 났습니다.

이름으로 거부: 점성 감쇠 키(`loss_factor`, `damping_ratio`, `mass_proportional_damping_coefficient`,
`stiffness_proportional_damping_coefficient`; 메시지가 재료 손실을 알려 줌), 항목 안의 재료 손실 키, `mode_count`, `ground_electrodes`,
`terminal_electrode`(모드 타입의 키), `prescribed_displacement`, `prescribed_electric_potential`, 항목 안의 재료 키,
열 키, `plane`.

**공진에서.** 재료 손실이 있으면 고유 진동수에서도 응답이 유한합니다. 손실이 없으면 한없이 커집니다. 엔진은 계가 특이한 주파수를 거부하고, 문서는
그 거부를 엔진의 말(`piezoelectric harmonic solve is singular at … Hz (an undamped resonance)`)과 함께
`physics.<n>.frequency`의 `E-DOMAIN`으로 보고합니다. 공진 근처에서는 응답이 크지만 유한하고, 엔진이 공진을 옮기는
반올림을 [보정하거나](../galerkin/piezoelectric3d.md#공진-옆) 같은 방식으로 거부합니다.
공진은 `piezoelectric.modes3d`로 계산하고 주파수를 그 값에서 비켜 두세요.

## 결과

결과 형식 `piezoelectric.harmonic3d-result-v1`, 배치 `piezoelectric-harmonic3d-p1-node-tet-regions-v1`(2차 사면체는
`-p2-`). `fields.npz`: `node_coordinates`, `tetrahedra`, `tetrahedron_regions`, `frequency` (F,) Hz, 복소 진폭
`displacement` (F, N, 3) m, `electric_potential` (F, N) V, `reaction_force` (F, N, 3) N, 구동 전극이 있으면
`admittance` (F,) S. `summary.json`은 주파수마다 가장 큰 변위 진폭, 전극마다 전하와 전위, 구동 전극이 있으면
어드미턴스와 임피던스를 복소 값으로 적습니다. 임피던스는 `Y = 0`인 0 Hz에서 `null`입니다. 구동 전극이 정확히 하나가
아니면 `admittance_reason`이 이유를 말합니다. Python: `simcase.solve_piezoelectric_harmonic3d(document, mesh)`는 있는
메시에서 풉니다(`simcase.run` 결과와 비트까지 같음). `check_piezoelectric_harmonic3d`는 풀지 않고 메시 위 문서를
확인합니다.

## 검증

구현 전에 등록한 검사(2026-12-20), `tests/simcase/test_piezoelectric_harmonic3d.py`. TH1의 기준은 옆이
구속된(롤러) 판을 두께 방향으로 구동한 정확한 응답입니다: `Q / V = C0 / (1 − k_t² tan(g) / g)`,
`g = omega t / (2 v^D)`, `v^D = sqrt(c33^D / rho)`, `C0 = eps33^S A / t`.

| 행 | 검사 | 한계 | 측정 |
|---|---|---|---|
| I1 | `run`으로 푼 예제 대 시험이 만든 인자로 부른 엔진, P1·P2(모든 배열의 SHA-256), 메시 되읽기에서도 | 같음 | 같음 |
| I2 | 미터 대 밀리미터로 쓴 몸체 | `<= 1e-10` | 충족 |
| TH1 | `f / f_a` = 1e-3, 0.3, 0.6, 1.2, 1.5에서 `Q / V`: P2 `h = t/16`; P1 `h = t/64` | `<= 1e-5`; `<= 2e-3` | 최대 2.4e-6; 최대 3.2e-4 |
| TH1 | `Y = −i omega Q / V`, `Z Y = 1` | `<= 1e-12` | 충족 |
| RE | 엔진의 공진 거부는 그 말과 함께 `physics.<n>.frequency`의 `E-DOMAIN`; 0 Hz에서 풀려 있는 몸체는 `supports`의 `E-DOMAIN` | — | 충족 |

그 밖에 확인: 게이지 압력은 같은 견인력의 응답과 비트까지 같음; 0 Hz는 정적 `Q / V = C0 / (1 − k_t²)`, `Y = 0`,
임피던스 `null`; 구동 전극 둘이면 어드미턴스 없이 이유; 풀이 전 코드·경로가 있는 거부; `simcase explain`; 저장 배열과
요약 단위.

**재료 손실**(2026-12-20 등록, `tests/simcase/test_piezoelectric_harmonic3d_loss.py`):

- 두 손실을 준 문서는 손실 없는 공진 진동수까지 포함해 엔진 직접 호출과 비트까지 같습니다(P1, P2, 되읽기).
  어드미턴스는 유한하고 실수부가 양수입니다.
- 손실 0은 손실 없는 문서와 같습니다.
- 다른 타입은 키를 거부하고, `[0, 1]` 밖의 값은 `E-DOMAIN`입니다.
- 점성 감쇠 키는 계속 거부하며, explain은 키를 보여 줍니다.

손실의 물리 검증은 [3D 압전](../galerkin/piezoelectric3d.md#재료-손실2026-12-20-등록)에 있습니다.

## 한계

- 손실은 주파수와 무관한 재료 손실(`mechanical_loss_factor`, `loss_tangent`)뿐입니다. 점성(Rayleigh) 감쇠와 압전 손실
  계수는 없습니다. 손실이 없으면 공진에서의 응답이 없습니다.
- 어드미턴스는 구동 전극이 정확히 하나일 때만 정의합니다. 구동 전극이 여럿이면 전하만 줍니다.
- 주파수별 배열은 값 40,000,000개까지입니다(주파수의 `E-DOMAIN`). 메시는 3D 역학 모드의 크기 한계를 따릅니다
  (`E-MESH-COUNT`).
