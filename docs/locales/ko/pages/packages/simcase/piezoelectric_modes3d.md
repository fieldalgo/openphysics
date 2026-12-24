# 압전 3D 구성 요소의 공진·반공진(`piezoelectric.modes3d`)

[English](../../../../../packages/simcase/piezoelectric_modes3d.md) | **한국어**

[문서 홈](../../index.md)

`piezoelectric.modes3d`는 버전 1 기하 블록의 `3d` 구성 요소 하나의 감쇠 없는 고유 진동수를 두 번 계산합니다.
한 번은 단자 전극을 접지에 단락하고(공진 주파수 `f_r`), 한 번은 개방합니다(반공진 주파수 `f_a`). 두 목록을
모드 모양으로 짝짓고 짝마다 유효 결합계수 `k_eff = sqrt(1 - (f_r / f_a)^2)`를 보고합니다. 종류
`piezoelectric_dynamic3d`의 타입입니다. 기하, 메시 경로, 경계 이름, 지지(`"fixed"`, `"roller"`)는
[`piezoelectric.static3d`](piezoelectric_static3d.md)와 같습니다. 각 풀이는
[`galerkin.piezoelectric3d.solve_piezoelectric_modes_3d`](../galerkin/piezoelectric3d.md)이고 1차 또는 2차
사면체를 씁니다. Studio의 3D 보기가 이 타입을 설정하고 실행하고 보여 줍니다
([Studio 3D](studio_3d.md#자기와-압전-종류)).

예제 [`examples/simcase/piezo_thickness_resonator.json`](../../../../../../examples/simcase/piezo_thickness_resonator.json)은
0.0625 × 0.0625 × 1 mm PZT-4 기둥입니다. `z`로 분극되고, 네 옆면에 롤러(일축 변형), `z`로 자유, `z0` 접지,
`z1` 구동, 2차 사면체입니다. 첫 짝은 `z` 방향 강체 운동(0 Hz)이고 둘째 짝이 기본 두께 모드입니다: `f_r`
2.007314 MHz, `f_a` 2.277089 MHz, MAC 0.99902, `k_eff` 0.47213.

## 키

`materials.<m>`은 [`piezoelectric.static3d`](piezoelectric_static3d.md)의 텐서(`elasticity_tensor` `c^E`,
`piezoelectric_stress_coefficient` `e`, `relative_permittivity` `eps^S / eps0`, 메시 축)와 `mass_density`(> 0)를
줍니다.

`physics.<n>`:

| 키 | 뜻 |
|---|---|
| `type` | `"piezoelectric.modes3d"` |
| `mode_count` | 회로마다 모드 수, 1~100, 필수 |
| `ground_electrodes` | `[경계, ...]`, 하나 이상: 두 풀이 모두 0 V인 전극 |
| `terminal_electrode` | 경계 하나: 공진에서는 0 V, 반공진에서는 부유(전체 전하 0) |
| `floating_electrodes` | `[경계, ...]`, 기본 `[]`: 두 풀이 모두 개방 전극 |
| `supports` | `{경계: "fixed" \| "roller"}`, 선택; 움직일 수 있는 몸체는 0 Hz 강체 모드를 가짐 |
| `element_order` | 1(기본) 또는 2 |

**굽는 것에는 `element_order: 2`를 쓰십시오.** 차수 1에서는 선형 사면체가 진동수를 5 %쯤 넘게 높이면 `W-P1-LOCKING`이 납니다
([추정과 한계](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때). 여기서는 c^E에 변형률을 곱한 값으로 잽니다).

전극은 경계 하나이고 그 이름을 따릅니다. 경계 하나는 전극 하나까지입니다. 두 전극은 메시 절점을 공유할 수
없습니다(이웃한 경계). 지지와 전극은 같은 면 집합일 때만 같은 경계를 가리킬 수 있습니다. 이름으로 거부:
`frequency`와 `electric_potential`(조화 응답 [`piezoelectric.harmonic3d`](piezoelectric_harmonic3d.md)의 키), 하중(`traction`, `gauge_pressure`, `body_force_density`,
`surface_charge_density`), 감쇠 키(고유치 문제는 무손실), `prescribed_displacement`,
`prescribed_electric_potential`, 항목 안의 재료 키, `youngs_modulus`, `poisson_ratio`, 열 키, `plane`. `study`는
`{"type": "single"}`이고 `results.plots`는 `false`입니다.

## 짝짓기

두 풀이는 질량과 강성이 같고, 단자를 열면 계수 1의 강성이 하나 더해질 뿐입니다. 결합이 없는 모드는 진동수도 모양도 그대로입니다. 결합이 센 모드는
진동수가 올라가며 다른 모드를 앞지르기도 합니다. 지름 10 mm, 두께 2 mm인 PZT-4 원판의 반지름 모드는 225.7에서 263.5 kHz로 가면서 232.2 kHz의 모드 둘을
지나갑니다. 그래서 순서가 아니라 변위 모양으로 짝짓습니다. 모든 짝에서 `MAC = |a.b|^2 / (|a|^2 |b|^2)`의 합이 가장 큰 짝을 고릅니다.

- `"paired"`: MAC ≥ 0.9. `k_eff`를 냅니다. 정사각 판이나 원판처럼 진동수가 같은 모드는 함께 봅니다.
- `"pairing ambiguous"`: 짝이 없습니다. `k_eff`를 내지 않고, 기록과 요약이 셋 가운데 어느 까닭인지 말합니다.
    - 짝이 계산한 모드보다 위에 있습니다: **`mode_count`를 늘리십시오.**
    - 단자를 열 때 다른 모드와 섞입니다. 지름 10 mm, 두께 5 mm인 원판이 그렇습니다(두 모드와 MAC 0.72, 0.27). [`piezoelectric.harmonic3d`](piezoelectric_harmonic3d.md)의 임피던스에서 두 진동수를 읽으십시오.
    - 같은 모양의 모드가 공진보다 조금 낮습니다. 결합이 센 모드가 지나가며 내려 민 것입니다. 이 모드의 결합은 작고, 두 진동수에서 나오지 않습니다.
- `"rigid-body mode"`: `f_r`이 가장 큰 `f_a`의 1e-6보다, 또는 음속/물체 크기의 1e-5보다 작습니다. `k_eff`가 없습니다. 자유 물체에는 여섯 개가 있으니 `mode_count`를 6보다 크게 하십시오.

`antiresonant_frequency`는 공진마다의 짝이라서 오름차순이 아닐 수 있습니다. MAC은 **모든** 짝에 냅니다.

## 결과

결과 형식 `piezoelectric.modes3d-result-v1`, 배치 `piezoelectric-modes3d-p1-node-tet-regions-v1`(2차 사면체는
`-p2-`). `fields.npz`: `node_coordinates`, `tetrahedra`, `tetrahedron_regions`, `resonant_frequency` (K,) Hz,
`antiresonant_frequency` (K,) Hz, `electromechanical_coupling_squared` (K,), `modal_assurance_criterion` (K,),
`pairing_status` (K,)(0 짝, 1 강체, 2 모호), 단락 회로의 질량 정규화 모양 `mass_normalized_displacement`
(K, N, 3)과 그 `relative_residual` (K,). `summary.json`은 모든 짝(`modes`: 번호, 두 주파수, MAC, 짝짓기,
`electromechanical_coupling_factor` 또는 이유와 함께 `null`), 짝짓기 규칙, 두 풀이의 가장 큰 잔차를 적습니다.
Python: `simcase.solve_piezoelectric_modes3d(document, mesh)`는 있는 메시에서 풉니다(`simcase.run` 결과와 비트까지
같음). `check_piezoelectric_modes3d`는 풀지 않고 메시 위 문서를 확인합니다.

## 검증

구현 전에 등록한 검사(2026-12-20), `tests/simcase/test_piezoelectric_modes3d.py`. TM1·TM2의 기준은 옆이 구속된(롤러)
판의 정확한 두께 모드입니다: `c33^D = c33^E + e33² / eps33^S`, `f_a = sqrt(c33^D / rho) / (2t)`,
`k_t² = e33² / (c33^D eps33^S)`, `f_r`은 `k_t² = (π/2)(f_r/f_a) tan((π/2)(f_a − f_r)/f_a)`의 근.

**정확 기준**

| 행 | 검사 | 한계 | 측정 |
|---|---|---|---|
| I1 | `run`으로 푼 예제 대 시험이 만든 엔진 직접 호출 두 번, P1·P2(모든 배열의 SHA-256), 메시 되읽기에서도 | 같음 | 같음 |
| I2 | 미터 대 밀리미터로 쓴 몸체 | `<= 1e-10` | 충족 |
| TM1 | P2, `h = t/16`: `f_r`, `f_a`; 정확한 주파수의 `sqrt(1 − (f_r/f_a)²)` 대 `k_eff`; 계산한 짝에서 얻은 `k_t` | `<= 1e-6`, `<= 1e-6`, `<= 1e-5`, `<= 1e-5` | 5.6e-7, 7.1e-7, 5.3e-7, 5.0e-7 |
| TM1 | P1, `h = t/64`: `f_r`, `f_a` | `<= 1e-3` | 7.7e-5, 9.9e-5 |
| TM2 | `f_r`·`f_a`의 수렴 차수, P2는 `h = t/4, t/8, t/16`, P1은 `t/16, t/32, t/64`; 오차가 매번 줄어듦 | P2 `>= 3.5`, P1 `>= 1.8` | P2 4.02·4.02, P1 1.96·1.96 |

**모델 허용 오차 검사.** LE33·LE31은 3D 풀이를 가는 막대 극한에서만 정확한 1D 공식과 비교합니다. 한계가 더
느슨하고, 이산화가 아니라 모델을 판정합니다.

| 행 | 검사 | 한계 | 측정 |
|---|---|---|---|
| LE33 | 길이 방향으로 분극·전극된 2 × 2 × 10 mm 막대(대칭 롤러로 4분의 1), P2 `h = 0.5` mm: `1/(2L sqrt(rho s33^D))` 대 `f_a`; `d33² / (s33^E eps33^T)` 대 짝에서 얻은 `k33` | 1 %, 2 % | 0.24 %, 0.19 % |
| LE31 | 넓은 면에 전극이 있는 20 × 2 × 0.5 mm 막대(4분의 1), P2 `h = 0.25` mm: `1/(2L sqrt(rho s11^E))` 대 `f_r`; `d31² / (s11^E eps33^T)` 대 짝에서 얻은 `k31` | 1 %, 3 % | 0.05 %, 0.41 % |

이 풀이들의 모든 짝 MAC: 예제 1.0, 0.99902; LE33 막대 1.0, 0.9957, 1.0, 0.9952; LE31 막대는 14짝 모두 0.9996~1.0.
그 밖에 확인: 만든 모양으로 짝짓기 규칙과 그 문구, 풀이 전 코드·경로가 있는 거부, 자유 변위 성분보다 많은 모드에
대한 엔진 거부(`mode_count`에서 `E-DOMAIN`), `simcase explain`, 저장 배열과 요약 단위.

**사후 추가**(오류 주입 «모든 영역에 한 영역의 밀도»가 재료 하나뿐인 등록 문서들의 검사를 통과한 뒤 추가): 밀도가 다른 두
층 기둥이 영역마다 밀도를 준 엔진 직접 호출과 비트까지 같습니다.

## 한계

- 무손실: 감쇠가 없어 품질 계수나 피크 폭이 없습니다. 감쇠는 계획된 엔진 확장입니다.
- 짝은 계산한 모드 `mode_count`개 안에서만 찾습니다. [짝짓기](#짝짓기)를 보십시오.
- `k_eff`는 고른 단자의 결합입니다. 다른 전극 구성은 다른 문서입니다.
- 크기 한계는 3D 역학 모드와 같습니다(`E-MESH-COUNT`).
