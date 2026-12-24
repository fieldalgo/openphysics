# 응력-광학 도파 모드

[English](../../../../../packages/galerkin/stress_optic_modes.md) | **한국어**

[galerkin 개요](overview.md) · [도파로 정식화](waveguide_formulation.md) · [모드 전력, 중첩과 결합](mode_overlap.md)

`galerkin.stress_optic`은 변형된 단면의 전체 벡터 도파 모드를 풉니다. 주어진 요소 변형률장이
등방성 광탄성 매질의 유전율을 바꾸고, 모드 solver는 그 결과인 이방성 유전율 텐서를 받습니다.
이 페이지는 첫 단계의 계약이자 검증 기록입니다. 판정 기준은 측정 전에 등록했습니다. 아래 값은
Linux, Python 3.13, NumPy 2.5.3, SciPy 1.18.1에서 `tests/galerkin/test_stress_optic_modes.py`와
`tests/galerkin/test_crosscheck_skfem_stress_optic_modes.py`가 낸 값입니다(2026-12-16).

## API

```python
import numpy as np
from galerkin import disk_mesh
from galerkin.stress_optic import photoelastic_permittivity, solve_stress_optic_modes
from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity

mesh = disk_mesh([4.1e-6, 16.4e-6], [4, 8], 16, region_names=("core", "cladding"))   # 광섬유, 단위 m
eps = np.where(mesh.regions == 0, 1.4492**2, 1.444**2)
cooled = freeze_temperature(mesh, temperature=np.full(mesh.num_nodes, 300.0))      # 응력이 없던 1300 K에서 식음
right, up, left = mesh.boundary["outer"][[0, 4, 8]]
result = solve_thermoelasticity(
    mesh, cooled, stress_free_temperature=1300.0,
    linear_expansion_coefficient={"core": 1.0e-6, "cladding": 0.55e-6}, youngs_modulus=72e9, poisson_ratio=0.17,
    plane="strain", prescribed_displacement={(int(right), 1): 0.0, (int(left), 1): 0.0, (int(up), 0): 0.0})

modes = solve_stress_optic_modes(
    mesh, relative_permittivity=eps, strain=result.elastic_strain,
    strain_zz=result.strain_zz - result.thermal_strain[:, 0],
    photoelastic_p11=0.121, photoelastic_p12=0.270,
    vacuum_wavelength=1.55e-6, target_effective_index=1.4492, search_mode_count=4)
```

- `relative_permittivity`: 변형 전의 등방성 `eps_r = n^2`. 수 하나 또는 삼각형당 한 값이며,
  실수나 복소수입니다(exp(−iωt): `Im >= 0`이 손실).
- `strain`: `(T, 3)` 요소 변형률 `(e_xx, e_yy, gamma_xy)`. galerkin 평면 역학 결과와 같은
  배치입니다(`gamma_xy = 2 e_xy`). `strain_zz`는 `e_zz`이며, 수 하나 또는 삼각형당 한 값입니다.
- `photoelastic_p11`, `photoelastic_p12`: 무차원 변형-광학 계수. 수 하나 또는 삼각형당 한
  값입니다. physmat에 `SiO2`와 `Si`의 값이 있습니다(아래).
- 나머지 인자는 `solve_waveguide_modes`와 같습니다. 결과는 `WaveguideModes`이고, 그
  `relative_permittivity`가 `(T, 3, 3)` 변형 텐서입니다. `mode_power`,
  `mode_confinement_factor`(텐서의 실수부로 가중)와 다른 후처리 함수가 이 결과를 받습니다.
- `photoelastic_permittivity(...)`는 그 텐서만 돌려줍니다.

**어느 변형률인가.** 광탄성 효과는 기계적(탄성) 변형률의 효과입니다. 자유 열팽창에 따른 굴절률
변화는 이미 측정된 열광학 계수 `dn/dT`에 들어 있습니다. `ThermoelasticResult`를 쓸 때는
`elastic_strain`과 탄성 면외 변형률 `strain_zz - thermal_strain[:, 0]`(평면 변형률에서
`-alpha Delta T`)을 넘깁니다.

## 정식화

역유전율은 `B = eps_r^-1`이고, 변형 전에는 `B0 = I / n^2`입니다. 등방성 매질의 Pockels
변형-광학 법칙 `dB_ij = p_ijkl e_kl`(축약 표기, Nye, *Physical Properties of Crystals*, XIII장)은
`p44 = (p11 − p12)/2`일 때 다음과 같습니다.

    dB_xx = p11 e_xx + p12 (e_yy + e_zz)      dB_xy = (p11 − p12) gamma_xy / 2
    dB_yy = p11 e_yy + p12 (e_xx + e_zz)      dB_xz = dB_yz = 0
    dB_zz = p11 e_zz + p12 (e_xx + e_yy)

엔진은 정확한 역 `eps_r = (B0 + dB)^-1`을 씁니다. 가로 블록은 2×2 역행렬로, `zz`는 스칼라로
구합니다. 주축을 따라
`n_i = n (1 + n^2 dB_ii)^(-1/2) = n − ½ n^3 dB_ii + ⅜ n^5 dB_ii^2 + …`이므로, 1차까지는
`Delta n_i = −½ n^3 (p11 e_i + p12 (e_j + e_k))`입니다.

z 방향으로 변하지 않는 단면에는 `e_xz`와 `e_yz`가 없으므로 텐서는 블록 대각입니다.
[도파로 정식화](waveguide_formulation.md)의 혼합 Nédélec/P1 펜슬에서는 가로 블록이 edge 질량
`Mt_eps = ∫ W_e · eps_t W_f`에, `eps_zz`가 절점 질량 `M = ∫ eps_zz N_m N_n`에 가중치로
들어갑니다. 블록이 대칭이면 펜슬도 전치 대칭으로 남습니다. `dB`가 모든 곳에서 0이면, 풀이는
등방성 유전율로 부른 `solve_waveguide_modes`와 정확히 같습니다.

## 검증(등록한 기준과 측정값)

| 검사 | 기준해 | 기준 | 측정 | 결과 |
|---|---|---|---|---|
| M1 주축 굴절률 변화, n = 1.444, 3.48 | `−½ n^3 dB`, 나머지 `⅜ n^5 dB^2` | 축마다 나머지 ≤ 0.4 n^5 dB² | 최대 나머지 1.8e-6(n = 3.48), 2.0e-7(n = 1.444) | 충족 |
| M1 전단을 포함한 텐서, 임의 요소 7개 | 독립 `numpy.linalg.inv` | 상대 ≤ 1e-15 | 1.7e-16 | 충족 |
| V1-0 변형 없는 기준 슬래브 | `refsol.slab` TE0/TM0 | 상대 ≤ 1e-12 | 충족 | 충족 |
| V1-a 변형 슬래브 n_eff, s = 2 | 정확한 이방성 슬래브 분산식 | 상대 ≤ 1e-3 | TE 2.09e-4, TM 3.26e-4 | 충족 |
| V1-b 메시 차수(s = 1, 2, 4) | 같음 | 마지막 차수 > 1.8 | TE 1.98, 2.00; TM 1.93, 1.98 | 충족 |
| V1-c 변형에 따른 이동, s = 2, 4 | 같음(근의 차) | 상대 ≤ 1e-2 | TE 1.39e-3, 3.48e-4; TM 2.83e-5, 5.27e-6 | 충족 |
| V1-d 편광, s = 1 | — | TE의 E_x 몫 > 0.99, TM < 0.01 | 0.99763, 2.9e-5 | 충족 |
| V2-a 변형 0 | `solve_waveguide_modes` | 비트 단위 일치 | 일치(슬래브, 광섬유) | 충족 |
| V2-b `eps I`를 준 텐서 경로 | 스칼라 커널 경로 | 상대 ≤ 1e-12 | 0(슬래브), 1.5e-16(광섬유) | 충족 |
| V3-a 국소 복굴절, FE 변형률 | Lamé + `C |sigma_r − sigma_t|` | s = 4에서 상대 L2 ≤ 5e-2, 차수 ≥ 0.8 | 4.97e-2, 2.34e-2, 1.15e-2; 차수 1.02 | 충족 |
| V3-b 정확한 Lamé 변형률의 복굴절 | `C |sigma_r − sigma_t|` | 상대 ≤ 1e-3 | 3.34e-4 | 충족 |
| V3-c 축대칭 응력에서 HE11 쌍 | 대칭(독립 기준해 아님) | 분리 ≤ 1e-9, 이동 > 1e-6 | 분리 0, 2.2e-16; 이동 −3.56e-4, −3.58e-4 | 충족 |
| V4 scikit-fem 12.0.2 조립, 밀집 QZ | 같은 메시의 ElementTriN1 × ElementTriP1 | 상대 ≤ 1e-9 | 슬래브 TE 7.4e-13, TM 3.0e-14, 전단을 더한 광섬유 3.1e-15 | 충족 |
| P1 physmat 계수 | 인용한 값 | 정확히 일치 | 일치 | 충족 |

판정 없이 보고만 하는 값: 변형은 V1 슬래브의 `n_TE − n_TM`을 2.70e-3만큼 바꿉니다(기준해). V3
코어의 최대 국소 복굴절은 출력 자릿수에서 0입니다. 코어의 면내 응력이 등방이기 때문입니다.

**V1, 균일 변형 슬래브.** SiO2(1.444) 안의 Si 막(n = 3.48, 0.22 µm), λ = 1.55 µm이며, 메시는
`test_slab_modes.py`와 같습니다. 변형률은 균일하게 `e_xx = 1e-3`, `e_yy = −0.5e-3`,
`e_zz = 0.3e-3`입니다. p는 막에서 (−0.094, 0.017), 클래딩에서 (0.121, 0.270)입니다. 그러면 각
층은 `e_ii = 1/(1/n^2 + dB_ii)`인 사방정계가 됩니다. TE(`E_x(y)`)는
`E_x'' + (k0^2 e_xx − beta^2) E_x = 0`을 따르고 `E_x`와 `E_x'`가 연속이며, 짝수 모드는
`kappa tan(kappa d/2) = gamma`를 만족합니다. TM(`H_x(y)`)은
`H_x''/e_zz + (k0^2 − beta^2/e_yy) H_x = 0`을 따르고 `H_x`와 `H_x'/e_zz`가 연속입니다. 따라서
각 층에서 `kappa^2 = (e_zz/e_yy)(k0^2 e_yy − beta^2)`이고
`(kappa/e_zz,f) tan(kappa d/2) = gamma/e_zz,c`입니다. 근은 구간 탐색(`brentq`)으로 구합니다.

**V3, 열팽창 불일치 광섬유.** 반지름 a = 4.1 µm인 코어와 반지름 4a인 클래딩이며, 메시는
`disk_mesh((a, 4a), (4s, 8s), 16s)`입니다. 둘 다 E = 72 GPa, ν = 0.17이고, α는 코어
1.0e-6 /K, 클래딩 0.55e-6 /K입니다. 광섬유는 1300 K에서 300 K로 식습니다. 변형률은
`solve_thermoelasticity`(평면 변형률)에서 얻습니다. 닫힌 해는 Lamé 복합 원통입니다(Timoshenko와
Goodier, *Theory of Elasticity*, 3판, §150, `alpha T → alpha(r) Delta T`). 코어에서는 균일하고
면내 등방이며, 클래딩에서는 `sigma_r − sigma_t = E/(1−ν) (theta_s − theta_c) a^2/r^2`입니다.
등방성 Hooke 법칙에서 `e_1 − e_2 = (1+ν)/E (sigma_1 − sigma_2)`이므로, 주축 복굴절은
`C |sigma_r − sigma_t|`이고 실리카에서 `C = n^3 (p12 − p11)(1+ν)/(2E) = 3.645e-12 /Pa`입니다.

**등록과 다른 점(설정이며 임계값은 그대로).** 등록에서는 중심 고정으로 강체 운동을 없앴습니다.
galerkin은 변위를 외부 경계에서만 지정하므로, 시험은 대신 `(±b, 0)`에서 `u_y = 0`,
`(0, b)`에서 `u_x = 0`을 둡니다. 반지름 방향 Lamé 해는 세 조건을 모두 만족하며, 시험은 그 반력이
열하중의 1e-6 아래인지 확인합니다.

## physmat 계수

| 재료 | p11 | p12 | p44 | 출처 |
|---|---|---|---|---|
| `SiO2` | 0.121 | 0.270 | (p11 − p12)/2 | 벌크 용융 실리카, 633 nm, R. W. Dixon, J. Appl. Phys. 38, 5149 (1967)의 표. 단일 모드 광섬유 값은 더 낮습니다: 0.113, 0.252 (A. Bertholds, R. Dändliker, J. Lightwave Technol. 6, 17 (1988)) |
| `Si` | −0.094 | 0.017 | −0.051 | D. K. Biegelsen, Phys. Rev. Lett. 32, 1196 (1974). 3.39 µm에서 측정했고 1.55 µm 근처에서 흔히 씁니다 |

## 한계

- **등방성 광탄성 텐서.** Si는 입방정이라 `p44 = −0.051`이 `(p11 − p12)/2 = −0.0555`와
  다릅니다. 따라서 전단 응답(`dB_xy`)은 약 9 % 어긋나며, 결정축은 모델링하지 않습니다.
- **변형률이 메시를 움직이지 않습니다.** 단면의 기하 변화는 빠져 있습니다. 변위에 따른 메시
  이동은 별도 단계입니다.
- NumPy 값만 받습니다(JAX·PyTorch 미분 없음). `ModalPML`, `Bend`, `motion`도 받지 않습니다.
- 모드 전력은 장만 씁니다. 구속 계수는 텐서의 실수부로 가중합니다.
- simcase 문서 종류는 아직 없습니다.
- 검증은 고정 굴절률(분산 없음), 선형 탄성, 1e-3까지의 변형률만 씁니다.
