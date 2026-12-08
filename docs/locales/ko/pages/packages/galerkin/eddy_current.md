# 2D 와전류와 직렬 임피던스

[English](../../../../../packages/galerkin/eddy_current.md) | **한국어**

`galerkin.eddy_current`는 등각 P1 삼각형 위에서 평면 시간 조화 와전류(자기준정적 확산
방정식)를 SI 단위, 깊이 1 m당으로 풀고, 나란한 긴 도체의 주파수별 단위 길이당 직렬
임피던스를 돌려줍니다. 전송선 금속의 표피 효과와 근접 효과입니다.

```text
-div((1/mu) grad A_z) + i omega sigma A_z = sigma E_k      도체 k 안
-div((1/mu) grad A_z)                     = 0               도체 밖
I_k = int_k sigma (E_k - i omega A_z) dS                    도체마다 정해짐
```

`A_z`는 면 밖 방향 벡터 퍼텐셜(Wb/m), `B = (dA/dy, -dA/dx)`, `mu = mu0 mu_r`이고
`mu0 = scipy.constants.mu_0`입니다. `E_k`는 도체마다 하나인 미지 상수로, 그 도체의
단위 길이당 전압 강하인 종방향 전기장입니다. 전류 밀도는 `J_z = sigma (E_k - i omega A_z)`입니다.
변위 전류와 복사는 없습니다(`sigma >> omega eps`). `mu_r`와 `sigma`는 영역마다 상수인 실수(선형)입니다.

```python
from galerkin.eddy_current import impedance_matrix, solve_eddy_current
```

## 위상 규약

공개 복소수는 galerkin의 나머지와 같이 `exp(-i omega t)`를 따릅니다. 임피던스는
`Z' = R' - i omega L'`(유도성 선로는 `Im Z' < 0`)이고, 전류 페이저도 이 규약으로 읽고
돌려줍니다. 풀이는 `exp(+i omega t)`로 계산하고 `galerkin._conventions`로 들어올 때와 나갈 때
한 번씩 바꿉니다. `R'`(Ohm/m)와 `L'`(H/m)는 실수 행렬로도 돌려주며 규약과 무관합니다.
페이저는 최댓값 기준이라 시간 평균 손실은 `Re(I^H Z' I) / 2`입니다.

## 입력

| 인자 | 뜻 |
|---|---|
| `frequency` | Hz 단위 `f >= 0`: 숫자 하나(`solve_eddy_current`) 또는 숫자나 1차원 배열(`impedance_matrix`). `0`은 직류 극한으로 균일 전류, 직류 `R'`, 정자기 `L'`입니다. |
| `electrical_conductivity` | S/m 단위 `sigma`: 모든 도체에 쓰는 `> 0` 스칼라, 또는 모든 영역을 담은 영역 표(도체에서 `> 0`, 나머지에서 정확히 `0`: 전도성 영역은 도체에 속해야 함). |
| `conductors` | 행렬 순서의 `{이름: 선택}`: `galerkin.magnetostatics`처럼 영역 이름, 영역 이름 목록 또는 1차원 요소 번호 배열. 도체끼리 요소나 절점을 공유할 수 없습니다(닿은 도체는 한 도체). |
| `relative_permeability` | `mu_r`: 양의 실수 스칼라 또는 정확한 영역 표(기본 1). |
| `prescribed_magnetic_vector_potential` | `mesh.boundary_edges`나 `mesh.boundary` 태그의 자속 벽 `{tag: 0.0}`: `A_z = 0`, 완전 도체 귀로의 표면. 메시의 연결된 부분마다 하나가 필요하고 다른 값은 거부합니다. |
| `ground` | 벽 대신 귀로 전류를 나르는 도체의 이름. 이때 바깥 경계는 모두 자연 경계(접선 `H = 0`)이고 메시는 연결돼 있어야 합니다. |
| `current` | `solve_eddy_current`만: `{도체: A 단위 페이저}`. 이름이 없는 신호 도체는 0 A. 귀로 도체의 전류는 빼도 되고, 주면 다른 도체 합의 음수여야 합니다. |

귀로는 정확히 하나만 줍니다. 벽(모든 도체가 신호)이나 귀로 도체(나머지가 신호이고 루프
임피던스는 귀로 도체 기준)입니다.

## 결과

`impedance_matrix`는 고정된 `ImpedanceMatrix`를 돌려줍니다.

| 필드 | 모양 | 단위 / 뜻 |
|---|---|---|
| `conductors` | 튜플 | 행렬 순서의 신호 이름 |
| `frequency` | `(F,)` | Hz |
| `impedance_per_length` | `(F, n, n)` | `Z' = R' - i omega L'`, Ohm/m: `(i, j)` 성분은 신호 `j`에 1 A일 때 신호 `i`의 단위 길이당 전압 강하 |
| `resistance_per_length` | `(F, n, n)` | `R'`, Ohm/m |
| `inductance_per_length` | `(F, n, n)` | `L'`, H/m(0 Hz에서는 같은 메시의 `galerkin.magnetostatics.inductance_matrix`와 같음) |

`solve_eddy_current`는 한 주파수에서 주어진 전류의 고정된 `EddyCurrentResult`를 돌려줍니다.

| 필드 | 모양 | 단위 / 뜻 |
|---|---|---|
| `mesh`, `frequency` | | 입력의 읽기 전용 사본; Hz |
| `magnetic_vector_potential` | `(N,)` | 절점 `A_z`, Wb/m |
| `magnetic_flux_density` | `(M, 2)` | 요소 `B = (dA/dy, -dA/dx)`, T |
| `current_density` | `(M,)` | 요소 평균 `J_z`, A/m²(도체 밖은 0) |
| `electric_field` | dict | `{도체: E_z}`, V/m: 단위 길이당 전압 강하(귀로 도체는 기준 0) |
| `current` | dict | `{도체: A}`, 장에서 되찾은 순전류 |
| `joule_power_per_depth` | float | 시간 평균 손실 `1/2 int |J|^2 / sigma`, W/m |
| `magnetic_energy_per_depth` | float | 시간 평균 자기 에너지 `1/4 int (1/mu) |grad A|^2`, J/m |
| `relative_permeability`, `electrical_conductivity` | `(M,)` | 요소별 |

복소 장은 `exp(-i omega t)`이고, `.units`는 물리량 필드마다 SI 단위를 줍니다.

## 정식화

강성 `K = int nu grad phi_i . grad phi_j`, 도체 질량 `M = int sigma phi_i phi_j`, 도체 하중
`Q[:, k] = int_k sigma phi_i`, 컨덕턴스 `D = diag(sigma S_k)`로 이산 문제(`exp(+i omega t)`)는

```text
(K + i omega M) A = Q E,        D E - i omega Q^T A = I.
```

`A`를 소거하면 어드미턴스 `Y = D - i omega Q^T (K + i omega M)^-1 Q`와 `E = Y^-1 I`를 얻어
임피던스는 `Z = Y^-1`입니다. `K`와 `M`이 대칭이라 복소 대칭(상호성)입니다. 귀로 도체와 자연
경계만 있으면 `Y`의 영공간에 상수 장 `E_k = c`(`A`의 상수 이동)가 있어, 귀로 도체의 `E`를 0으로
두고 그 행과 열을 뺀 `Y`의 역행렬이 루프 임피던스가 됩니다. 0 Hz에서는 `E_k = I_k / (sigma S_k)`이고
`A`는 균일 전류의 정자기 문제를 풉니다(벽이 없으면 귀로 도체 안 한 절점이 게이지).

손실은 국소 장 `E_k - i omega A`를 일관 P1 질량 형식으로 적분하고, 에너지는 `A^H K A`에서 얻습니다.
둘 다 이산 문제에서 임피던스 형식 `Re(I^H Z I)/2`, `I^H L I / 4`와 정확히 같으며 이를 확인합니다.
`B`와 요소 평균 `J`는 요소마다 후처리합니다.

## 정확도와 메시 해상도

풀이기는 정확도를 보증하지 않습니다. 전류는 도체 표면 아래 표피 깊이
`delta = sqrt(2 / (omega mu sigma))` 안에 몰리므로 메시가 이를 풀어야 합니다. 아래 검증에서는 가장
거친 메시에서 표면으로부터 `3 delta` 안의 법선 방향 요소 크기가 `delta/2` 이하이고, 세분할마다 모든
크기를 절반으로 줄입니다. 이 조건에서 `R'`와 `L'`의 관측 차수는 2.0입니다. 세분해서 비교하세요.

## 2차(P2) 요소

`impedance_matrix(..., element_order=2, curved_edges=None)`와 `solve_eddy_current(...,
element_order=2, curved_edges=None)`는 2차 삼각형을 씁니다. `galerkin.magnetostatics`의 P2 공간
(꼭짓점과 변 중점 자유도)을 쓰고, `curved_edges` `{tag: (center, radius)}`는 원형 경계나 계면의
변을 등매개 2차 호로 바꿉니다. 강성, 도체 질량 `i omega sigma`, 도체 열 `sigma E_k`, 전류 행은
모두 같은 요소 사상을 거쳐 한 규칙(6x6 Gauss-Duffy 곱 규칙)으로 적분하므로, 전류 구속과 컨덕턴스는
다각형이 아니라 곡선 도체의 면적을 씁니다. `A`는 메시 절점에서, `B`는 요소 중심에서, `J`는 요소
평균으로 돌려줍니다. 기본값은 P1 그대로입니다.

## 거부

각각 `ValueError`(물리량에 `str`을 주면 `TypeError`): 음수·비유한·복소 주파수, 도체의 `sigma <= 0`이나
도체 밖 `!= 0`, `mu_r <= 0`·복소·요소 배열, 겹치거나 닿은 도체와 없는 영역, 귀로 없음, 벽과 귀로 도체를
함께 줌, 0이 아닌 고정 퍼텐셜, 없는 태그, 벽이 없는 메시 부분, 다른 도체가 없는 귀로 도체, 없는 도체를
가리키는 전류나 맞지 않는 귀로 전류. JAX와 PyTorch 값은 거부합니다(`TypeError`).

## 검증

사례와 기준은 코드 전에 등록했습니다(2D 와전류 조각의 사전 등록, 2026-12-07). 시험은
`tests/galerkin/test_eddy_current_solver.py`(기준값은 독립 `refsol.eddy_current`, 메시는
`tests/galerkin/eddy_current_cases.py`), `test_eddy_current_result_surface.py`,
`test_crosscheck_skfem_eddy_current.py`입니다. `sigma = 5.8e7 S/m`, 매번 모든 메시 크기를 절반으로
줄이는 4단계. 열은 `R'`, `L'` 차례로 가장 고운 메시의 상대 오차, 마지막 관측 차수, Richardson 오차입니다.

| 사례 | delta / 크기 | `R'` 가장 고운, 차수, Richardson | `L'` 가장 고운, 차수, Richardson |
|---|---|---|---|
| E1 도선, `mu_r = 1` | `delta/a` 10 | `4.02e-04`, 2.00, `4.5e-07` | `3.18e-04`, 2.00, `2.1e-08` |
| E1 도선, `mu_r = 1` | `delta/a` 3 | `4.01e-04`, 2.00, `4.6e-07` | `3.18e-04`, 2.00, `2.1e-08` |
| E1 도선, `mu_r = 1` | `delta/a` 1 | `3.86e-04`, 2.00, `6.8e-07` | `3.16e-04`, 2.00, `7.8e-09` |
| E1 도선, `mu_r = 1` | `delta/a` 0.3 | `3.44e-04`, 2.01, `2.3e-06` | `2.02e-04`, 2.00, `5.5e-08` |
| E1 도선, `mu_r = 1` | `delta/a` 0.1 | `3.25e-04`, 2.00, `6.6e-07` | `2.41e-04`, 2.00, `1.0e-07` |
| E1 도선, `mu_r = 50` | `delta/a` 1 | `3.86e-04`, 2.00, `8.1e-07` | `2.50e-04`, 2.01, `2.9e-06` |
| E1 도선, `mu_r = 50` | `delta/a` 0.3 | `3.46e-04`, 2.01, `4.4e-06` | `4.02e-05`, 2.03, `9.6e-07` |
| E2 동축, 귀로 도체 | `delta/a` 3 | `4.02e-04`, 2.00, `4.5e-07` | `2.38e-04`, 2.00, `2.9e-07` |
| E2 동축, 귀로 도체 | `delta/a` 1 | `3.88e-04`, 2.00, `6.1e-07` | `2.36e-04`, 2.00, `3.1e-07` |
| E2 동축, 귀로 도체 | `delta/a` 0.3 | `2.91e-04`, 2.01, `1.9e-06` | `1.85e-04`, 2.00, `8.8e-08` |
| E2 동축, 귀로 도체 | `delta/a` 0.1 | `3.23e-04`, 2.00, `4.3e-07` | `2.10e-04`, 2.00, `7.0e-09` |
| E3 슬래브 | `delta/t` 3 | `2.76e-09`, 2.73, `2.4e-09` | `8.14e-05`, 2.00, `1.1e-07` |
| E3 슬래브 | `delta/t` 1 | `4.07e-06`, 2.05, `1.8e-07` | `7.57e-05`, 2.00, `1.0e-07` |
| E3 슬래브 | `delta/t` 0.3 | `2.54e-04`, 2.01, `2.8e-06` | `5.76e-05`, 2.00, `1.4e-07` |
| E3 슬래브 | `delta/t` 0.1 | `2.23e-04`, 2.01, `1.4e-06` | `2.01e-05`, 2.00, `2.3e-08` |
| E3 슬래브 | `delta/t` 0.03 | `2.18e-04`, 2.00, `3.0e-07` | `6.36e-06`, 2.00, `4.4e-09` |

기준: E1–E3 각각 가장 고운 `<= 2e-3`, 차수 `>= 1.8`, Richardson `<= 2e-4`. 그리고 모든 설정(도선 하나,
귀로 도체가 있는 동축, 표피 영역과 0 Hz의 띠 둘)에서:

| 확인 | 기준 | 측정 |
|---|---|---|
| 손실 `1/2 int |J|^2/sigma` 대 `Re(I^H Z I)/2`, 에너지 `1/4 int nu |grad A|^2` 대 `I^H L I/4` | `<= 1e-10` | 통과 |
| 상호성 `max|Z - Z^T| / max|Z|` | `<= 1e-12` | 통과 |
| `R'` 고윳값 `>= -1e-12 max|Z|`, `L'` 고윳값 `>= 0`, 되찾은 전류 | `<= 1e-12` | 통과 |
| E4 0 Hz `R' = 1/(sigma S)`(다각형 면적 `S`) | `<= 1e-12` | 통과 |
| E4 0 Hz `L'` 대 `mu0/(8 pi) + mu0 ln(b/a)/(2 pi)` | 기준 1 | `3.18e-4`, 차수 2.00, Richardson `2.1e-8` |
| E4 0 Hz `L'` 대 같은 메시의 `galerkin.magnetostatics.inductance_matrix` | `<= 1e-10` | `4e-15`(도선), `8e-15`(띠 둘) |
| E4 `delta/a = 1e3` 대 같은 메시의 0 Hz | `<= 1e-6` | 통과 |
| E5 기울기 `d ln R'/d ln f`, `delta/a` 0.1 → 0.05, 닫힌 해 대비 | `<= 5e-3` | `0.48178` 대 `0.48167`(차 `1.1e-4`) |
| 같은 메시의 scikit-fem P1 형식·조립(띠 둘) | `<= 1e-10` | 통과 |

보고 전용(독립 아님): 같은 정식화를 SIPI 안에 가진 `sipi.conductor_diffusion`은 같은 메시에서 띠 둘의
루프 임피던스를 `5.7e-16`(`delta = 0.3 mm`), `5.4e-16`(`delta = 0.1 mm`)까지 같게 줍니다.

사례: E1 반지름 `a = 1 mm` 둥근 도선과 `b = 3 mm`의 이상 동축 귀로 `A = 0`(닫힌 해는 `exp(+i omega t)`에서
`k J0(ka) / (2 pi a sigma J1(ka)) + i omega mu0 ln(b/a) / (2 pi)`, `k^2 = -i omega mu sigma`), (i) `mu_r = 1`,
(ii) `mu_r = 50` 도선. E2 두 도체 모두 표피 효과가 있는 동축 `a = 1, b = 3, c = 3.5 mm`, 외도체가 귀로
도체이고 `r = c`는 자연 경계. E3 자속 벽까지 `g = 0.5 mm` 틈 뒤의 두께 `t = 1 mm`, 폭 `w = 0.5 mm` 막대,
`Z = gamma coth(gamma t) / (sigma w) + i omega mu0 g / w`, `gamma = sqrt(i omega mu0 sigma)`, 반무한
영역 `delta/t = 0.03`까지이며 전류 밀도도 `cosh(gamma (t - x))`를 따릅니다.

닫힌 해가 없는 사례(10 mm 상자 안 1.0 × 0.2 mm 직사각형 띠: 표피 깊이 셋의 띠 하나, 띠 둘의 2×2 행렬)에
대한 사전 등록된 독립 도구 비교는 이 저장소 밖의 연구 근거입니다. 자체 조임 격자 위 scikit-fem 2차 삼각형과
galerkin P1 계열의 외삽값을 비교합니다.

## 한계

- P1 또는 P2(`element_order=2`), NumPy, 평면만: 축대칭 와전류, 3D, JAX/PyTorch 미분 없음.
- P2는 곡선 경계와 계면을 `curved_edges`로 줄 때만 제 차수에 이릅니다. 둥근 도선(벽 3 mm 안의
  a = 1 mm, a/delta = 2, 도체 반지름 방향 셀 2–16개)에서 Z'는 등매개 변으로 약 4차(측정 3.7–4.1,
  R' 상대 오차 1.1e-3–2.3e-7, k = 1–8), 직선 다각형에서는 약 2차(측정 2.0–2.5, 5.3e-3–6.7e-5)로
  수렴하며, 이는 P1(1.8–2.0, 4.1e-2–7.4e-4)의 차수입니다.
- 전류 밀도 분포는 3차(d/delta = 4, 6, 8 평판에서 2.8–2.9 측정)로, Z'보다 한 차수 낮게 수렴합니다.
  도체 열은 정확히 적분해야 합니다. 그곳을 1점 규칙으로 적분하면 그 평판에서 R' 오차가
  3.0e-3–4.8e-7 대신 3.1e-1–4.3e-2(nx = 4–32)가 됩니다.
- 선형 매질: 영역별 실수 `mu_r`, `sigma`. 비선형 B-H, 복소 투자율, 영구 자석 없음.
- 자기준정적: 변위 전류, 복사, 유전체 없음. 선로의 정전 용량과 컨덕턴스는 별도 정전 풀이에서 얻습니다.
- 도체는 순전류로만 구동합니다(주어진 원천 전류 밀도나 외부 장 없음). 닿은 도체는 하나로 합쳐야 합니다.
- 유한한 바깥(벽이나 닫힌 자연 경계)은 모델의 일부입니다. 귀로가 열린 공간의 근사라면 메시뿐 아니라
  영역도 넓혀 보세요.
