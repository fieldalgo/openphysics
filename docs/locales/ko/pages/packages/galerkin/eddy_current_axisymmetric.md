# 축대칭 와전류와 코일 임피던스

[English](../../../../../packages/galerkin/eddy_current_axisymmetric.md) | **한국어**

처음이라면 따라 하기 예제부터 보세요: [첫 유도 가열 해석: 코일 속의 금속 봉](induction_heating_tutorial.md).

`galerkin.eddy_current_axisymmetric`는 회전체의 시간 조화 와전류(고리 방향 벡터 퍼텐셜
`A_phi(r, z)`의 자기준정적 확산 방정식)를 자오면의 등각 P1 삼각형 위에서 SI 단위, 전체 회전으로
풀고, 도체 판·원통·고리 위 동축 코일의 임피던스를 돌려줍니다. 와전류 탐상 탐촉자, 유도 가열 코일,
차폐에 해당합니다.

```text
curl((1/mu) curl(A_phi e_phi)) + i omega sigma A_phi e_phi = J_s e_phi
```

`mu = mu0 mu_r`, `B = (B_r, B_z) = (-dA/dz, dA/dr + A/r)`. 도체는 잘림이 없는 통짜 회전체라
고리 방향 전기장이 `E_phi = -i omega A_phi`이고 유도 전류만 흐릅니다(순전류·인가 전압 없음).
원천은 **감은 선 코일**입니다. 감은 수 `N`의 이름 있는 영역으로, 전류 `I`를 단면 `S`에 균일하게
나누고(`J_s = N I / S`) 코일 안에는 와전류가 없습니다. 약형식, `A/r` 항의 정확 적분, 축에서
`A_phi = 0`은 [축대칭 정자기](magnetostatics.md)와 같고 그 조립을 재사용합니다. 변위 전류는 없고
`mu_r`, `sigma`는 영역마다 상수인 실수(선형)입니다.

```python
from galerkin.eddy_current_axisymmetric import coil_impedance_matrix, solve_axisymmetric_eddy_current
```

공개 복소수는 `exp(-i omega t)`를 따릅니다. 코일 임피던스는 `Z = R - i omega L`입니다. 풀이는
`exp(+i omega t)`로 계산하고 `galerkin._conventions`로 한 번 바꿉니다. `R`(Ohm, 와전류 손실)과
`L`(H)은 실수 행렬로도 돌려줍니다.

## 입력

| 인자 | 뜻 |
|---|---|
| `frequency` | Hz 단위 `f >= 0`. `coil_impedance_matrix`는 숫자나 1차원 배열, `solve_axisymmetric_eddy_current`는 숫자 하나. 0 Hz에서 `R = 0`, `L`은 정자기 인덕턴스. |
| `electrical_conductivity` | 모든 영역을 담은 영역 표 `{영역: S/m}`. 도체에서 `> 0`, 공기와 코일에서 `0`. |
| `coils` | `{이름: (선택, 감은 수)}`: 영역 이름, 영역 이름 목록 또는 1차원 요소 번호와 감은 수 `N > 0`. 코일끼리 요소를 공유할 수 없습니다. |
| `relative_permeability` | `mu_r > 0` 실수: 스칼라 또는 영역 표(기본 1). |
| `prescribed_magnetic_vector_potential` | `mesh.boundary_edges`나 `mesh.boundary` 태그의 자속 벽 `{tag: 0.0}`. 나머지 바깥 변은 자연 경계(접선 `H = 0`). 메시의 모든 부분이 축이나 벽에 닿아야 합니다. |
| `current` | `solve_axisymmetric_eddy_current`: `{코일: A 단위 페이저}`. 이름이 없는 코일은 0 A. |
| `current_density` | `solve_axisymmetric_eddy_current`: 선택적 인가 고리 전류 밀도(A/m², `exp(-i omega t)`, 실수·복소수): 스칼라, 영역 표, 변 중점에서 표본하는 콜백 `(r, z) -> J`. |

코일 전압은 유도 전압 `V_k = i omega int_k (N_k / S_k) A_phi 2 pi r dS`(단위 전류당)입니다. 감은 선
자체 저항은 모델에 없으니 `R`에 더하세요.

## 결과

`coil_impedance_matrix`는 고정된 `CoilImpedanceMatrix`를 돌려줍니다. `coils`(행렬 순서 이름),
`frequency` `(F,)` Hz, `impedance` `(F, n, n)` 복소 Ohm(`Z = R - i omega L`, `(i, j)` 성분은 코일 `j`에
1 A일 때 코일 `i`의 전압), `resistance`와 `inductance` `(F, n, n)` 실수 Ohm, H.

`solve_axisymmetric_eddy_current`는 고정된 `AxisymmetricEddyCurrentResult`를 돌려줍니다. `mesh`,
`frequency`, 절점 `magnetic_vector_potential`(Wb/m, 축에서 0), 요소 `magnetic_flux_density`
`(B_r, B_z)`(T), 요소 평균 고리 방향 `current_density`(A/m²: 코일의 `N I / S`, 인가 밀도, 유도
`-i omega sigma A`의 합), `current` `{코일: A}`, `joule_power`(W, 시간 평균 유도 손실
`1/2 int sigma |omega A|^2 dV`), `magnetic_energy`(J, 시간 평균 `1/4 int (1/mu) |curl A|^2 dV`), 요소별
`relative_permeability`, `electrical_conductivity`, 그리고 `joule_power_density`(W/m³, `1/2 sigma |omega A|^2`의
요소 체적 평균이며 체적 적분이 `joule_power`)입니다. 이 값으로 [유도 가열](induction_heating.md)에서 물체를
데웁니다. 합계는 전체 회전 기준입니다(`_per_depth` 이름 없음).

## 정식화

galerkin.magnetostatics의 축대칭 자기 저항 강성 `K`, 전도도 질량 `M = int sigma phi_i phi_j 2 pi r`
(정확한 3차 모멘트), 코일 하중 `F[:, k] = int (N_k / S_k) chi_k phi_i 2 pi r`(P1에서 정확)로 이산
문제는 축과 벽에서 `A = 0`인 `(K + i omega M) A = F I`이고, 임피던스는
`Z = i omega F^T (K + i omega M)^-1 F`(`exp(+i omega t)`)로 복소 대칭입니다. 손실
`omega^2 A^H M A / 2`와 에너지 `A^H K A / 4`는 이산 문제에서 `Re(I^H Z I)/2`, `I^H L I / 4`와 정확히 같습니다.

## 정확도

풀이기는 정확도를 보증하지 않습니다. 모든 도체의 표피 깊이 `delta = sqrt(2 / (omega mu sigma))`를
풀고(검증에서는 가장 거친 메시에서 표면 `3 delta` 안의 법선 방향 요소 `<= delta/2`) 세분하세요.
잘린 바깥(유한 상자의 자속 벽)도 모델의 일부입니다. 아래 코일-판 검증은 판의 인덕턴스 변화가
멈추기까지 코일 반지름의 40배 상자가 필요했습니다.

## 거부

`ValueError`(문자열은 `TypeError`): 음수·비유한·복소 주파수, 스칼라 전도도, `sigma < 0`, 코일 안
`sigma != 0`, `mu_r <= 0`이나 복소수, 감은 수 `<= 0`, 요소를 공유하는 코일, 코일 없음(임피던스),
0이 아닌 고정 퍼텐셜, 없는 태그, 축 위에만 있는 벽, 축에도 벽에도 닿지 않는 메시 부분, JAX/PyTorch 값.

## 검증

사례와 기준은 결과 전에 등록했습니다(축대칭 와전류 조각의 사전 등록, 2026-12-07). 시험:
`tests/galerkin/test_eddy_current_axisymmetric_solver.py`(메시와 기준값은
`tests/galerkin/eddy_current_axisymmetric_cases.py`), `test_eddy_current_axisymmetric_result_surface.py`,
`test_crosscheck_skfem_eddy_current_axisymmetric.py`. 단계마다 모든 메시 크기를 절반으로 줄입니다.

X-E1: 긴 감은 층(`b = 2`, `c = 2.2 mm`, 높이 `h = 0.5 mm`당 1회, 자연 경계 = 무한 길이·바깥 장 없음)의
축 방향 장 안 반지름 `a = 1 mm` 원통(`sigma = 5.8e7 S/m`). 닫힌 해는 사례 파일에서 유도하고 유한차분으로
확인. 기준은 `R`, `L` 각각 가장 고운 `<= 2e-3`, 차수 `>= 1.8`, Richardson `<= 2e-4`.

| `mu_r`, `delta/a` | `R` 가장 고운, 차수, Richardson | `L` 가장 고운, 차수, Richardson |
|---|---|---|
| 1, 3 | `7.49e-07`, 2.01, `7.0e-09` | `3.19e-06`, 2.00, `6.0e-09` |
| 1, 1 | `1.11e-05`, 2.00, `3.5e-08` | `2.32e-06`, 2.00, `1.7e-09` |
| 1, 0.3 | `7.25e-05`, 2.01, `4.0e-07` | `6.57e-06`, 2.00, `4.5e-09` |
| 1, 0.1 | `5.95e-05`, 2.00, `2.1e-07` | `4.65e-06`, 2.00, `3.9e-09` |
| 100, 3 | `1.60e-03`, 1.99, `7.7e-06` | `7.69e-04`, 2.00, `2.6e-06` |
| 100, 1 | `1.47e-03`, 2.00, `6.5e-06` | `6.64e-04`, 2.00, `1.9e-06` |
| 100, 0.3 | `1.33e-04`, 2.00, `5.4e-07` | `5.16e-05`, 2.00, `2.0e-07` |
| 100, 0.1 | `4.87e-05`, 2.01, `3.5e-07` | `3.05e-05`, 2.00, `3.1e-08` |

X-E3: 단위 정사각형 위 제조해 `A = r(1 - r) sin(pi z)`와 그 원천, `sigma = 1`. 기준은 에너지 가장 고운
`<= 2e-3`, 차수 `>= 1.8`, Richardson `<= 2e-4`, L2 차수 `>= 1.8`, H1 `>= 0.9`.

| `omega mu0 sigma` | 에너지 가장 고운, 차수, Richardson | L2 차수 | H1 차수 |
|---|---|---|---|
| 1 | `4.43e-4`, 2.00, `2.3e-7` | 2.00 | 1.00 |
| 100 | `3.54e-4`, 2.00, `7.2e-7` | 2.00 | 1.00 |

X-E2(i): 비자성 판(`sigma = 3.5e7`, 두께 1 mm 또는 반무한) 위 코일(`r` 2–4 mm, `z` 0.5–2.5 mm, 100회)의
`R`과 인덕턴스 변화 `Delta L = L(판) - L(공기)`를 Dodd–Deeds 적분과 비교. **출처 등급: 2차 전사** —
원문(Dodd, Deeds 1968, ORNL-TM-1987 식 115)은 읽지 못했고, LLNL-TR-830542(Lehman 외 2021, OSTI 1838597,
식 1, 6, 8)의 전사식을 씁니다. 사례 파일에서 따로 유도한 반사 계수와 1.2e-16(적분한 `Delta Z`, 결과 전에
정한 문턱 1e-10)으로 일치해 판정 기준으로 씁니다. 기준은 가장 고운 `R`, `Delta L` 오차 `5e-3` 이하,
상자를 두 배로 해도 변화 `1e-3` 이하. 자속 벽은 160 mm 상자, 320 mm와 비교.

| 판, `delta/c` | `R` 오차 | `Delta L` 오차 | 320 mm 상자: `R`, `Delta L` 변화 |
|---|---|---|---|
| 1 mm, 3 | `2.36e-4` | `6.20e-4` | `7.5e-7`, `2.8e-4` |
| 1 mm, 1 | `1.52e-4` | `7.28e-5` | `1.7e-8`, `3.3e-5` |
| 1 mm, 0.3 | `3.01e-4` | `7.28e-5` | `1.1e-8`, `2.3e-5` |
| 반무한, 3 | `7.64e-4` | `4.18e-5` | `2.2e-7`, `1.2e-4` |
| 반무한, 1 | `4.18e-4` | `2.35e-5` | `2.2e-8`, `3.4e-5` |
| 반무한, 0.3 | `2.71e-4` | `1.09e-4` | `1.1e-8`, `2.3e-5` |

| 확인 | 기준 | 측정 |
|---|---|---|
| 손실·에너지 대 임피던스 형식, 코일 둘: `Z` 대칭, `R`·`L` 고윳값 | `1e-10`, `1e-12`, `>= 0` | 통과(0 Hz, 3 kHz, 30 kHz) |
| X-E4: 0 Hz `L` 대 같은 메시의 `galerkin.magnetostatics.inductance_matrix` × `N^2` | `<= 1e-10` | 통과(`mu_r = 100` 원통, 코일-판) |
| X-E5: 같은 메시의 scikit-fem P1 축대칭 형식(`A/r`은 구적) | `<= 1e-10` | `1.4e-12`(order-19 규칙 하나면 `9.2e-11`, 8 × 8 작은 삼각형이면 `1.9e-13`) |

**사후(post hoc) 선택**(결과를 본 뒤 정함, 기준 불변): X-E1은 다섯 단계를 씁니다. 네 단계에서는 `mu_r = 100` 원통의 `delta/a` = 3, 1이
`R`, `L` 모두 가장 고운 기준을 넘었습니다(아래 표). X-E2는 160 mm 상자를
씁니다. 처음 40 mm 상자는 절단 확인에 실패했습니다(두 배로 할 때 `Delta L`이 `1.5e-3`–`2e-2` 움직임,
`delta/c = 3`에서 오차 `2.2e-2`). scikit-fem 기준은 4 × 4 작은 삼각형으로 적분합니다. order-19 규칙 하나로도 `9.2e-11`로
통과했으므로 기준 쪽의 사후 개선일 뿐입니다.

**등록, 미달**(측정해 보고만 하고 단언하지 않음. 시험이 단언하는 것은 위의 사후 관문이며 통과합니다). 등록한 네
단계의 X-E1, `mu_r = 100`, `delta/a` = 3, 1: 등록, 미달: `R` 6.39e-3, 5.88e-3 > 2e-3, `L` 3.07e-3, 2.65e-3 > 2e-3:

| `mu_r`, `delta/a` | `R` 가장 고운, 차수, Richardson | `L` 가장 고운, 차수, Richardson |
|---|---|---|
| 100, 3 | `6.39e-3`(> 2e-3), 1.98, `1.3e-4` | `3.07e-3`(> 2e-3), 1.99, `4.2e-5` |
| 100, 1 | `5.88e-3`(> 2e-3), 1.98, `1.1e-4` | `2.65e-3`(> 2e-3), 1.99, `3.0e-5` |

(나머지 X-E1 사례는 네 단계로도 통과.) 처음 설계한 40 mm 상자의 X-E2: 등록, 미달: 80 mm로 두 배 할 때
`Delta L` 변화 1.46e-3–1.97e-2 > 1e-3, `delta/c = 3`의 `Delta L` 오차 2.22e-2(1 mm 판), 8.20e-3(반무한) > 5e-3.
가장 고운 단계 `Delta L`
(`R`은 통과: 오차 `<= 8.4e-4`, 상자 변화 `<= 5.8e-4`):

| 판, `delta/c` | `Delta L` 오차 | 80 mm로 두 배 할 때 변화 |
|---|---|---|
| 1 mm, 3 | `2.22e-2`(> 5e-3) | `1.97e-2`(> 1e-3) |
| 1 mm, 1 | `2.47e-3` | `2.14e-3`(> 1e-3) |
| 1 mm, 0.3 | `1.71e-3` | `1.46e-3`(> 1e-3) |
| 반무한, 3 | `8.20e-3`(> 5e-3) | `7.29e-3`(> 1e-3) |
| 반무한, 1 | `2.49e-3` | `2.19e-3`(> 1e-3) |
| 반무한, 0.3 | `1.75e-3` | `1.46e-3`(> 1e-3) |


보고 전용: X-E2(ii), 같은 코일과 `mu_r = 100` 판(투자율을 담은 출처 식이 없음).

| 판, `delta/c`(`mu_r = 100`의 `delta`) | `R`: galerkin 대 refsol(상대) | `Delta L`: galerkin 대 refsol(상대) |
|---|---|---|
| 1 mm, 3 | `3.0590e-06` 대 `3.0631e-06` (-1.3e-03) | `1.4612e-05` 대 `1.4610e-05` (+1.6e-04) |
| 1 mm, 1 | `2.3847e-04` 대 `2.3857e-04` (-4.2e-04) | `1.4523e-05` 대 `1.4522e-05` (+5.5e-05) |
| 1 mm, 0.3 | `1.1222e-02` 대 `1.1219e-02` (+2.9e-04) | `1.2662e-05` 대 `1.2662e-05` (+2.7e-06) |

(160 mm 상자, 3단계. refsol.eddy_current_axisymmetric는 투자율을 포함. 판정하지 않음.)

## 한계

- P1, NumPy만, JAX/PyTorch 미분 없음, 선형 매질.
- 잘림 없는 회전체는 유도 전류만 흐릅니다. 전압 구동 고리, 축 방향 전류(`H_phi` 문제), 순전류가 있는
  통짜 도체는 범위 밖입니다.
- 감은 선 코일만. 감은 선 자체 저항, 권선 안 근접 손실, 권선 사이 정전 용량은 모델에 없습니다.
- 자기준정적: 변위 전류·복사 없음. 잘린 바깥은 모델의 일부입니다.
