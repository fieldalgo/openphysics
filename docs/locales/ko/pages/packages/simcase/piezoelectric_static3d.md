# 지지된 3D 구성 요소의 정적 압전 (`piezoelectric.static3d`)

[English](../../../../../packages/simcase/piezoelectric_static3d.md) | **한국어**

[문서 홈](../../index.md)

`piezoelectric.static3d`는 버전 1 기하 블록의 지지된 `3d` 구성 요소 하나에서 선형 정적 압전을 선형 또는 10절점
사면체로 풉니다. kind `piezoelectric3d`의 타입입니다. 기하, 메시 경로, 경계 이름, 지지(`"fixed"`, `"roller"`)와 기계
하중은 [`mechanics.elasticity3d`](mechanics_elasticity3d.md)와 같습니다. 풀이는
[`galerkin.piezoelectric3d.solve_piezoelectric_3d`](../galerkin/piezoelectric3d.md)입니다. Studio는 이 타입을
열지 않습니다.

예제 [`examples/simcase/piezoelectric_bimorph.json`](../../../../../../examples/simcase/piezoelectric_bimorph.json)은
20 × 4 × 1 mm 직렬 PZT-4 바이모프입니다: 반대 방향으로 분극한 0.5 mm 층 둘(윗층의 `e` 부호를 뒤집음), `x = 0`
고정, 아랫면 0 V, 윗면 100 V.
1 mm 10절점 사면체로 1초에 풀며, 가장 큰 변위는 6.87 µm입니다. 2027-01-02 전에는 0.5 mm 1차 사면체였고 4.54 µm가 나왔습니다.

## 키

`materials.<m>`은 **메시 축의** 전체 e 꼴 상수를 줍니다:

| 키 | 꼴 | 뜻 |
|---|---|---|
| `elasticity_tensor` | 값 36개의 태그 배열, 압력 단위 | `c^E`, Voigt `(xx, yy, zz, yz, xz, xy)`, 행 우선, 공학 전단 |
| `piezoelectric_stress_coefficient` | 값 18개의 태그 배열, C/m² | `e`(3 × 6), 행 우선 |
| `relative_permittivity` | 수, 또는 값 9개의 태그 배열(단위 없음) | `eps^S / eps0`(3 × 3), 행 우선 |

`c^E`와 `eps^S`는 대칭 양정치여야 합니다. 결정이나 다른 축으로 분극한 세라믹은 회전한 텐서로 줍니다.
`relative_permittivity`를 배열로 읽는 타입은 압전 타입(이것, [`piezoelectric.modes3d`](piezoelectric_modes3d.md),
[`piezoelectric.harmonic3d`](piezoelectric_harmonic3d.md))뿐이며, 다른 타입은 거절합니다(`E-VALUE-FORM`).

`physics.<n>`:

| 키 | 뜻 |
|---|---|
| `type` | `"piezoelectric.static3d"` |
| `supports` | `{경계: "fixed" \| "roller"}`, 필수; 지지가 모든 강체 운동을 막아야 함 |
| `element_order` | 1(선형 사면체, 기본) 또는 2(굽힘에서 잠기지 않는 10절점 사면체; [요소 차수](#요소-차수)) |
| `electric_potential` | `{경계: 전압}`, 하나 이상: 지정 전위 전극 |
| `floating_electrodes` | `[경계, ...]`: 개방 전극, 각자 공유 미지 전위 하나, 총 전하 0 |
| `traction`, `gauge_pressure`, `body_force_density` | `mechanics.elasticity3d`의 기계 하중 |
| `surface_charge_density` | 전극이 아닌 경계에 `{경계: C/m²}`. 같은 면에 기계 하중을 함께 줄 수 있지만 전하는 하나만 |

전극은 경계 하나이며 그 이름을 씁니다. 두 전극은 메시 절점을 나눌 수 없습니다(이웃한 경계). 그 밖의 바깥
면은 견인력이 없고 법선 `D`가 0입니다. 이름으로 거절: `prescribed_displacement`,
`prescribed_electric_potential`, `frequency`, `mode_count`, 항목의 등방 `youngs_modulus`·`poisson_ratio`·
`mass_density`, 열 키, `plane`. `study`는 `{"type": "single"}`, `results.plots`는 `false`입니다.

## 요소 차수

`element_order: 2`는 변위와 전위를 모든 10절점 자유도에서 풉니다. 지지와 전극은 그 면의 모든 꼭짓점과 변 절점을 잡습니다. `node_coordinates`,
`displacement`, `electric_potential`, `reaction_force`는 모든 10절점 자유도에 있고, `tetrahedra`는 (T, 10), `stress`, `electric_field`,
`electric_flux_density`는 사면체마다의 부피 평균, 배치는 `piezoelectric3d-p2-node-tet-regions-v1`이며, 요약에 `element_order`와
`mesh.quadratic_nodes`가 더해집니다. 크기 상한은 변위 미지수 76,000개입니다. 없거나 `1`이면 문서는 전과 비트까지 같게 돕니다.

**굽는 것에는 이것을 쓰십시오.** 예제 바이모프의 끝 변위(µm):

| `element_size` | 차수 1 | 차수 2 |
|---|---|---|
| 1.5 mm | | 6.77 |
| 1 mm | | 6.81 |
| 0.7 mm | | 6.82 |
| 0.5 mm | 4.50 | 6.84 |

차수 2의 뒤 세 행은 한 직선으로 크기 0에서 약 6.87 µm에 이르므로, 1 mm는 약 1 %, 0.5 mm는 0.5 % 틀립니다.

## 결과

결과 형식 `piezoelectric.static3d-result-v1`, 배치 `piezoelectric3d-p1-node-tet-regions-v1`. `fields.npz`에
`node_coordinates`, `tetrahedra`, `tetrahedron_regions`, `displacement`(N, 3) m, `electric_potential`(N,) V,
`stress`(T, 9) Pa, `electric_field`(T, 3) V/m, `electric_flux_density`(T, 3) C/m², `reaction_force`(N, 3) N,
지정 자유도가 있습니다. `summary.json`은 전극마다 전하(`electrode_charge`, C)와 전위(`electrode_potential`, V;
부유 전극은 푼 전위), 가장 큰 변위와 그 절점, 지지마다의 반력을 줍니다. Python:
`simcase.solve_piezoelectric3d(document, mesh)`는 기존 메시에서 풀고(`simcase.run`의 결과와 비트 단위로 같음),
`piezoelectric3d_supports`와 `check_piezoelectric3d`는 풀지 않고 메시 위의 문서를 확인합니다.

## 검증

구현 전에 등록한 확인(2026-12-15), `tests/simcase/test_piezoelectric3d.py`:

| 행 | 확인 | 결과 |
|---|---|---|
| D1 | `run`을 거친 예제를 시험이 직접 만든 인수로 부른 엔진과 비교(변위·전위·응력·전기 변위·전하의 SHA-256), 메시 다시 읽기에서도 | 같음 |
| D2 | 미터와 밀리미터의 같은 물체 `<= 1e-10`; 다른 단위 표기(`"0.1 kV"`, MPa 텐서) 비트 단위; 전압과 견인력 × 2이면 장 × 2 `<= 1e-12` | 충족 |
| D3 | 풀이 전 코드와 경로로 거절: 이름으로 거절하는 키, 값 개수가 틀린 텐서, 비대칭·부정치 텐서, 빠진 텐서, 다른 타입의 유전율 배열, 지지 없음, 전압 전극 없음, 모르는 경계, 전압과 부유를 함께 받은 경계, 전극 위 면전하, plots, 강체 운동 | 충족 |
| D4 | 옆이 롤러인 1 × 1 × 0.5 mm 판을 문서 경로로 풀어 `refsol.thickness_mode`와 비교(P1에서 정확) | `<= 1e-10`, 충족 |
| D5 | 저장 배열과 요약 단위 | 충족 |
| E2(2026-12-24) | 차수 2: 문서와 직접 부른 엔진 `<= 1e-10`; D4의 두께 모드 `<= 1e-10`; 하나뿐인 지지의 반력 합이 그 크기의 `<= 1e-8`로 0; 상한을 넘는 메시는 풀기 전에 거부; 상한 안에서 가장 고운 0.5 mm 바이모프가 메시 넷에서 외삽한 값의 1 % 안 | 충족 |
| E2d | 너비와 두께가 같고 길이가 두께의 20배인 바이모프가 아래 보 공식의 3 % 안 | **등록, 미충족**: 0.90; 공식의 고른 전기장이 성립하면 0.996 |

**보고만**(판정 아님): 예제의 끝단 처짐을 1D 직렬 바이모프 보 식
`|delta| = (3/2) |d31| V L² / t²`(Smits, Dalke, Cooney, *Sensors and Actuators A* 28 (1991) 41–61),
`d31 = (e s^E)_31`과 비교: 7.43 µm. 3d 모델은 `element_size` 0.5 mm에서 4.50 µm(비 0.61), 0.25 mm에서 5.92 µm
(0.80)로, 선형 사면체가 굽힘에서 지나치게 뻣뻣하기 때문입니다. 10절점 사면체는 6.84 µm(0.92)입니다. 나머지는 메시 탓이 아닙니다. 공식은 층마다
전기장이 고르다고 보는데, 굽힘 변형이 층 안의 전기장을 달라지게 해 층을 더 뻣뻣하게 만듭니다. 유전율을 1000배로 올려 전기장을 고르게 하면 너비와
두께가 같은 막대가 차수 2에서 공식의 0.996배, 실제 유전율로는 0.90배입니다(위의 E2d). 층마다 전기장 대신 전기 변위가 고르다고 보고 손으로 풀면 곡률은
공식의 1/(1 + k²/(4(1 − k²)))배입니다. 넓은 판에서 k는 평면 결합 계수 `k_p² = 2 d31² / ((s11 + s12) ε33^T)`이고 여기서는 0.33이어서 0.89배, 아주 좁은
막대에서는 `k_31² = d31² / (s11 ε33^T)`이고 0.11이어서 0.97배입니다. 너비와 두께가 같은 막대는 두 층이 서로를 옆으로 붙들어 이미 넓은 판에 가깝습니다.

## 한계

- 정적, 선형만. 공진·반공진은 [`piezoelectric.modes3d`](piezoelectric_modes3d.md), 손실이 있거나 없는 조화 응답은
  [`piezoelectric.harmonic3d`](piezoelectric_harmonic3d.md)입니다.
- **선형 사면체는 굽힘에서 지나치게 뻣뻣합니다.** [`element_order: 2`](#요소-차수)를 쓰십시오. 무작위 띠 100개를 엔진의 2차 요소와 견주면, 전압을 건 바이모프는
  두께에 요소가 2, 4, 6, 8개일 때 참값의 0.56~0.62, 0.82, 0.90~0.91, 0.94~0.95배만 휘었고, 금속에 붙인 층은 0.45~0.66, 0.76~0.86, 0.86~0.93,
  0.93~0.95배였습니다. [추정](../galerkin/stress_recovery.md)이 0.96보다 작으면 `mesh.element_size` 경로에서 `W-P1-LOCKING`을 냅니다. 전압은 응력을
  거의 남기지 않으므로 c^E에 변형률을 곱한 값으로 잽니다. [층마다의 고른 변형을 뺀 비율](../galerkin/stress_recovery.md#고른-변형이-가린-나머지)이
  0.86보다 작을 때도 냅니다. 연한 판에 붙인 층, 패치, 그리고 늘어나기만 해야 하는데 **옆으로 돌아가는** 띠를 이것이 알아냅니다. 둘째 비율은 문제가 되는
  에너지가 전체의 0.05 %를 넘을 때만 봅니다. 같은 메시의 10절점 사면체와 견주어 어느 절점이 가장 큰 변위의 10 % 넘게 틀린 새 띠, 패치, 덩어리 303개 가운데
  299개를 알렸습니다. 2 % 안으로 맞은 109개 가운데 17개에도 경고가 났는데, 모두 늘어나기만 하는 샌드위치입니다. 이런 것은 `element_order: 2`로 한 번 풀어
  보십시오. 문턱은 같은 종류의 다른 표본을 보고 골랐습니다.
- 결합 계를 분해하므로 메시는 변위 미지수 100,000개까지입니다(`E-MESH-COUNT`).
- 전극은 경계 하나입니다. 물체 안(층 사이)의 전극은 쓸 수 없습니다.

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.
