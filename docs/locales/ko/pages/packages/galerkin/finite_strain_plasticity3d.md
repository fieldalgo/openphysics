# 3D 대변형 J2(von Mises) 소성

[English](../../../../../packages/galerkin/finite_strain_plasticity3d.md)

`galerkin.finite_strain_plasticity3d.solve_finite_strain_j2_plasticity_3d`는 탄소성 고체를 큰 변형률과 회전을
거치며 하중 계수 경로를 따라 풉니다. 금속 부품을 항복을 훨씬 넘게 늘이거나 굽히거나 넓히고, 제하와 역하중까지
따라갑니다. [`solve_j2_plasticity_3d`](plasticity3d.md)의 대변형판으로, 하중, 메시, 풀이 설정이 같습니다(운동
경화는 없음, 한계 참고).

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.finite_strain_plasticity3d import solve_finite_strain_j2_plasticity_3d

mesh = QuadraticMesh3D(box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
held = {}
for c, tag in enumerate(("x0", "y0", "z0")):                 # 세 면에 롤러
    held.update({(int(n), c): 0.0 for n in np.unique(mesh.tagged_faces[tag])})
held.update({(int(n), 0): 0.5 for n in np.unique(mesh.tagged_faces["x1"])})   # 1.5배로 늘임
result = solve_finite_strain_j2_plasticity_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, yield_stress=250e6,
    isotropic_hardening_modulus=10e9, prescribed_displacement=held,
    load_factors=list(np.linspace(0.05, 1.0, 20)))
result.cauchy_stress                 # (T, 3, 3) Pa
result.equivalent_plastic_strain     # (T,) 누적 소성 변형률
result.deformation_gradient          # (T, 3, 3)
```

## 모델

변형 구배를 곱으로 나눕니다: `F = Fe Fp`, 소성 스핀은 0입니다. 탄성 에너지는 탄성 왼쪽 늘임의 로그(Hencky)
꼴입니다.

    tau = lambda tr(eps_e) I + 2 mu eps_e,    eps_e = 1/2 ln(be),    be = Fe Fe^T,
    f = |dev tau| - sqrt(2/3) (sigma_y + H ep),    -1/2 L_v be = dgamma n be,    n = dev tau / |dev tau|

`tau`는 Kirchhoff 응력, `H >= 0`은 선형 등방 경화(`None` 또는 0은 완전 소성), `ep`는 누적 소성 변형률입니다.
변형이 작으면 운동 경화 없는 `solve_j2_plasticity_3d`의 재료가 됩니다.

- **적분.** 역방향 지수 사상(Weber와 Anand 1990, Eterovic과 Bathe 1990, Simo 1992)을 씁니다. 시험 상태
  `be_tr = F Cp^-1 F^T`를 주 로그 변형률에서 `plasticity3d`의 닫힌 꼴 반경 복귀(배응력 없이)로 되돌리고
  `be = exp(2 eps_e)`로 둡니다. 흐름이 편차 성분뿐이라 det Cp^-1 = 1은 갱신 자체가 지킵니다. 행렬식을 다시 맞추는
  곳은 없습니다(F6이 이를 잽니다). 적분점마다 상태는 Cp^-1과 `ep`입니다. F - I와 Cp^-1 - I를 항등 행렬과 따로
  들고 `be_tr - I`의 고윳값에 `log1p`/`expm1`을 써서 작은 변형률의 자릿수를 지킵니다.
- **접선.** 전체 라그랑주(`P = tau F^-T`)로 정확한 일관 접선을 씁니다. 로그의 미분은 나눗셈 차분을 쓰고, 같거나
  거의 같은 고윳값은 극한을 씁니다(상대 간격 1e-4 아래에서 급수). 갱신에 증분 퍼텐셜이 있어 접선은 그 헤세
  행렬이며 대칭입니다(2e-16까지 측정, F5b).
- **요소.** 선형 사면체(`Mesh3D`)는 점 하나, 10절점 사면체(`QuadraticMesh3D`, 곧은 변 또는 plasticity3d처럼
  `curved_faces` 구면)는 양의 4점 규칙을 씁니다.
- **평균 팽창.** 10절점 사면체에서 `mean_dilatation=True`(기본값)는 점마다 `F_bar = (J_bar/J)^(1/3) F`를
  씁니다. `J_bar`는 같은 적분 규칙으로 구한 요소의 현재 부피 대 기준 부피 비입니다(곡면 요소는 |det J| 가중).
  `F_bar`가 증분 퍼텐셜에 들어가므로 내력은 그 기울기이고 접선은 대칭으로 남습니다. P2–P0 혼합 요소의 비선형판입니다
  (Nagtegaal, Simo·Taylor·Pister). 등적 소성 흐름의 부피 잠김을 없앱니다(G1, L1). 선형 사면체에서는
  `J_bar = J`라 이 설정은 아무것도 바꾸지 않습니다.
- **하중.** 기준 형상의 고정 하중(지정 변위, 기준 부피당 체적력, 기준 면적당 표면력)이고, 모두 하중 계수를 곱합니다.
  계수는 오르고 내리고 부호가 바뀌어도 됩니다.
- **풀이.** 일관 접선의 Newton 방법에 `solve_j2_plasticity_3d`의 선 탐색, 반분(연속 8번까지, `STEP_CUT_LIMIT`),
  수락 규칙을 씁니다. 반복이 요소를 뒤집으면(det F <= 0) 그 증분을 반으로 줄입니다. 실패하면 마지막으로 수렴한
  계수와 변위, 그리고 그 계수까지 수렴한 경로의 결과 `result`(첫 계수 전이면 None, 수렴한 계수 열로 푼 결과와 같음)를 담아
  `FiniteStrainPlasticityConvergenceError`를 냅니다.

## 평균 팽창일 때의 결과 필드

| 필드 | 무엇에서 구하는가 |
|---|---|
| `deformation_gradient`, `jacobian` | 변위의 구배 F와 det F(F_bar가 아님) |
| `kirchhoff_stress` | tau(F_bar), 구성식의 Kirchhoff 응력 |
| `cauchy_stress`, `von_mises_stress` | tau(F_bar)/J_bar(det F_bar = J_bar); 평균 Cauchy 응력의 von Mises |
| `first_piola_kirchhoff_stress` | tau(F_bar) F_bar^-T |
| `elastic_left_cauchy_green`, `inverse_plastic_right_cauchy_green`, `equivalent_plastic_strain` | F_bar로 한 갱신의 상태 |

내력은 `P(F_bar) : dF_bar/du`의 적분이지 `P(F_bar) : dF/du`의 적분이 아닙니다. 둘은 J_bar를 통한 결합만큼
다릅니다. 평균 팽창이 없으면 F_bar = F입니다. 요소별 필드는 네 점의 평균이고(곡면 요소는 |det J| 가중),
`point_inverse_plastic_right_cauchy_green` (T, Q, 3, 3)과 `point_equivalent_plastic_strain` (T, Q)은 점마다의
상태입니다. 이력 배열은 수렴한 계수마다(반감 증분 포함) 한 행입니다: `displacement_history`,
`equivalent_plastic_strain_history`, `reaction_force_history`, 그리고 `jacobian`과 같은 det F의 `jacobian_history`
(K, T)(마지막 행이 `jacobian`). 균일한 장에서는 F_bar = F라 이 선택들을 구별할 수 없습니다. 조립 내력의 차분과 비교한 조립 접선(F5b)과,
응력장으로 구한 압력과 반력 압력의 비교(아래 G1p)는 구별합니다.

## 검증

기준 F1–F7, G1, L1은 솔버보다 먼저 등록했고, 코드 전에 수정안을 하나 냈습니다(E = 200 GPa, nu = 0.3,
sigma_y = 250 MPa, H = 10 GPa 또는 표시한 대로 0). 참조는 엔진과 독립입니다
(`tests/galerkin/finite_strain_plasticity3d_references.py`). R1은 Fp 위에서 적분한 재료점(SVD 극분해, 행렬 지수,
스칼라 근 찾기), R2는 로그 변형률로 쓴 단축 응력의 닫힌 꼴, R3은 두꺼운 구를 기준 반지름의 1차원 전체 라그랑주
문제로 푼 것입니다(P2 요소 1600개; u(a) = 1e-9 a에서 Lamé와 1.4e-8; 400 대 1600 요소 1.9e-8). 시험:
`tests/galerkin/test_finite_strain_plasticity3d.py`. 관문 행은 `OPENPHYSICS_FINITE_STRAIN_PLASTICITY3D_GATES=1`일
때만 돕니다. "MD"는 평균 팽창 P2, "full"은 평균 팽창 없는 P2입니다. 따로 적지 않으면 OPENBLAS_CORETYPE=SkylakeX,
스레드 하나에서 잰 값입니다.

| | 검사 | 기준 | 측정 | |
|---|---|---|---|---|
| F1 | 2 × 2 × 2 블록 단축 응력, 롤러, 늘임 1 → 1.5 뒤 탄성 제하, 그리고 1 → 0.7; H = 0과 10 GPa; P1, full, MD; R2와 비교 | 변위, Cauchy 응력, ep, Cp^-1, 반력 ≤ 1e-10 | SkylakeX에서 ≤ 5.0e-11; Haswell에서 MD, H = 0, 인장의 Cauchy 응력이 2.0e-10, 나머지는 모두 ≤ 1e-10 | **등록, 미충족**(Haswell의 한 경우) |
| F2 | 균일 단순 전단 γ 0 → 1 → 0.5(계수 150개)와 F = I + tA(계수 100개), 경계 지정; H = 0과 10 GPa; P1과 MD; 같은 계수에서 R1과 비교 | tau, ep, Cp^-1 ≤ 1e-10 | ≤ 6.4e-12 | 충족 |
| F3 | 겹친 강체 회전: 재료 상태 20개; F2 전단 경로의 블록을 흐름 중에 (1, 2, 3) 축으로 0 → 90° 회전 | ≤ 1e-12(점), ≤ 1e-10(블록) | 1.9e-14; 3.6e-13(P1), 7.6e-14(MD) | 충족 |
| F4 | `solve_j2_plasticity_3d`에 대한 소변형 극한(H = 10 GPa; full P2): 단축 블록(P1), 순수 전단(P2), 구 n = 4(곡면 P2); 진폭 16, 8, 4, 2 εy | d ≤ 가장 큰 변형률의 10배; 이웃 비의 log₂가 [0.8, 1.2] | 한계: 모든 경우 충족(가장 큰 d/변형률 8.5, 순수 전단 응력); 차수: 변위(단축 1.01–1.08, 구 0.90–0.95)와 구 응력(1.03–1.10)은 충족; 순수 전단 응력(1.73–1.87)과 ep(0.69–1.85), 단축 응력(0.63–1.33)과 ep(0.41–0.89), 구 ep(0.55–0.85)는 미충족; 순수 전단 변위는 반올림까지 같음 | **등록, 미충족**(차수 조항, 9개 중 5개) |
| F5a | 재료 접선 dP/dF 대 중앙 차분, 탄성 상태 10개와 소성 상태 10개, 같은 고윳값 상태 포함 | ≤ 1e-6 | 4.3e-10 | 충족 |
| F5b | 구 n = 4, u(a) = 0.05a(소성)에서 조립 접선 대 중앙 차분; 관문 | ≤ 1e-6; 대칭 ≤ 1e-11 | P1 1.9e-10, full 4.7e-10, MD 7.5e-9; 대칭 ≤ 2.1e-16 | 충족 |
| F5c | 구 n = 4 G1 경로(P1, full, MD)에서 Newton 차수 추정 q: 척도 잔차가 (1.24e-10, 1e-1]에 드는 세 쌍 | 세 쌍의 90 % 이상이 q ≥ 1.8; 세 쌍 10개 이상 | 세 쌍 231개; q ≥ 1.8 비율 full 98 %, P1 36 %, MD 53 %(합쳐 60 %) | **등록, 미충족**(비율) |
| F6 | F2, F3, G1(n = 8, MD; 관문) 뒤 det Cp^-1 | \|det − 1\| ≤ 1e-12; 양의 정부호 | ≤ 1.0e-14; 2.2e-15 | 충족 |
| F7 | 조각 시험: 3 × 3 × 3 블록, 내부 절점을 셀의 0.25까지 옮김, 경계는 F = I + tA, 내부는 자유; P1, full, MD | 내부 변위와 요소 상태 ≤ 1e-10 | 변위 ≤ 2.4e-16, 응력 ≤ 1.4e-14 | 충족 |
| G1 | 구 a = 0.1 m, b = 0.2 m, H = 0, 안쪽 면을 계수 40개로 0.2a까지 반지름 방향으로 밂; u(a)/a = 0.05, 0.1, 0.2에서 공칭 안쪽 압력과 바깥 면 평균 반지름 변위를 R3과 비교; 곡면 MD n = 4, 6, 8; 관문 | n = 8에서 ≤ 1e-2; 각각 줄어듦; 맞춘 차수 ≥ 1.0 | n = 8: ≤ 8.8e-3; 모든 오차가 줄어듦; 차수 1.2–6.3 | 충족 |
| L1 | 탄성 구 u(a) = 1e-4 a, nu = 0.3과 0.4999, 곡면 MD n = 8; 관문 | 0.4999에서 0.3의 2배 이하, 그리고 ≤ 1e-3 | 0.3: 1.8e-4, 4.2e-4; 0.4999: 2.4e-4, 7.8e-4 | 충족 |
| B | OpenBLAS 커널 Haswell과 SkylakeX 둘 다 | 판정이 같음 | F1이 다름(위) | **등록, 미충족** |

F1: H = 0이면 완전 소성 상태의 응력은 항복면 위의 편차 응력에 압력 `K ln J_bar`를 더한 것이고,
K/sigma_y ≈ 1300이 변위의 마지막 자릿수를 응력으로 옮깁니다. 변위는 R2와 2.3e-11(Haswell), 5.9e-12(SkylakeX)까지
맞습니다. 풀이 허용 오차를 더 조여도(1e-14) 줄지 않으므로(2.8e-10) 수렴이 아니라 반올림입니다.

F4: 한계는 어디서나 지키지만, 등록은 모든 차이가 1차로 준다고 가정했습니다. 순수 전단 응력은 2차로 다르고(1차 항이
대칭으로 사라짐: 대변형의 수직 응력이 O(γ²)), 첫 항복 근처의 ep 차이는 척도를 따르지 않습니다(항복점 자체가
O(ε²) 움직이는데 ep ∝ ε − εy). 시험은 모든 경우의 한계와, 차수가 성립하는 세 쌍의 차수를 확인합니다.

F5c: Newton은 2차로 수렴하지만, 세 쌍 추정 `ln(e3/e2)/ln(e2/e1)`은 점근적으로만 2에 닿습니다. e_(k+1) ≈ C e_k²,
C ≈ 10이면 1e-2 근처 반복은 q가 0.6–1.7입니다. MD는 완전 소성 증분마다 처음에 선 탐색 갱신이 몇 번 더 붙습니다(계수당
갱신 10–12번, full P2는 5–6번). 사후 진단(e_k ≤ 1e-2이고 하한 위인 쌍): e_(k+1)/e_k²의 중앙값이 8.3(P1),
3.7(full), 13.6(MD), 가장 큰 값이 26.9, 13.2, 136입니다.

### 부피 잠김(G1r와 G1p, 보고)

u(a) = 0.2a에서 G1 출력(공칭 안쪽 압력, 바깥 반지름 변위)의 오차:

| | n = 4 | n = 6 또는 8 | n = 8 또는 16 |
|---|---|---|---|
| MD(n = 4, 6, 8) | 5.4e-3, 7.0e-2 | 1.1e-3, 8.7e-3 | 6.6e-4, 5.0e-3 |
| full(n = 4, 6, 8) | 6.4e-2, 1.4e-1 | 3.2e-2, 4.3e-2 | 1.7e-2, 1.7e-2 |
| P1(n = 4, 8, 16) | 2.3, 1.2e-2 | 0.72, 5.4e-3 | 0.20, 1.8e-3 |

선형 사면체는 등적 소성 흐름에서 잠깁니다. 안쪽 압력이 n = 4에서 2.3배 크고 n = 16에서도 20 % 큽니다(차수 1.8로
줄어듦). full P2는 n = 8에서 2 % 안입니다. nu = 0.4999 탄성 구(L1)에서 압력 오차는 18.4(P1), 3.9e-2(full),
2.4e-4(MD)입니다. G1p는 가장 안쪽 두 요소 층의 반지름 응력을 R = a로 외삽한 안쪽 Cauchy 압력과, 반력을 현재 안쪽
면적으로 나눈 압력의 차이입니다. MD는 u(a) = 0.05a에서 n = 4, 6, 8일 때 4.7e-2, 2.3e-2, 1.3e-2(0.2a, n = 8에서
9.4e-3), full은 3.9e-1, 1.4e-1, 6.6e-2(0.2a, n = 8에서 1.9e-1)입니다. 둘 다 n에 따라 줄고, 평균 팽창의 요소별
상수 압력이 더 나은 응력장입니다.

오류 주입(엔진의 한 줄씩 바꿈): 로그 변형률을 ½(be − I)로, 시험 상태를 Fᵀ Cp⁻¹ F로, be를 시험 상태에 둠, 선형화한
갱신, 접선의 −P F⁻ᵀ 항을 뺌, 같은 고윳값 극한을 0으로, J_bar를 첫 점에서, 평균 팽창 접선에서 J_bar 결합을 뺌,
ep 증분에서 √(2/3)을 뺌, 곡면 J_bar를 같은 가중으로. 모두 등록한 기준이 잡았습니다.

비용(스레드 하나): 곡면 P2 n = 8(미지수 7803개)의 G1 경로(계수 40개)는 MD로 Newton 갱신 296번, 311초, MD 없이
162초가 듭니다. P1 n = 16(미지수 7803개)은 168초입니다.

### 굽힘에서 거친 메시

평균 팽창은 점마다의 체적 변화를 요소 평균으로 바꾸므로, 요소 안에서 달라지는 몫에는 강성이 없습니다. 두께당 요소가 하나인 굽힘에서는 그것이
대부분이어서 외팔보가 1.2~2.7배 처집니다. 2개면 10 %까지, 3개면 많아야 3 %쯤 틀립니다
([푸아송비별 표](../simcase/mechanics_finite_plasticity3d.md#너무-무른-요소의-경고)).

`discarded_volume_change(mesh, displacement=result.displacement_history)`는 변위에서 이 몫을 하중 계수마다 하나씩 잽니다. e = ½ ln(FᵀF)일 때
(tr e − 요소 평균)²/3의 적분을 e : e의 적분으로 나눈 값입니다. 고른 상태에서 0, 요소 하나의 굽힘에서 0.2~0.8, 셋이면 0.05 아래입니다.
`SOFT_VOLUME_CHANGE`(0.06, 잰 뒤에 정함)를 넘으면 두께에 요소를 3개 이상 두십시오. 그때는
`solve_finite_strain_j2_plasticity_3d`가 `SoftMeanDilatationWarning`을 한 번 내며, 경로가 멈추면 수렴한 부분을 보고 냅니다. 결과는 바뀌지 않습니다. 곡면이
있으면 결과의 `geometry_nodes`를 `nodes`로 함께 주십시오.

두께가 요소 하나인 막대는 당기기만 해도 옆으로 움직입니다. 가장 큰 변위의 0.57배까지이며(번갈아 놓은 대각선, 푸아송 비 0.45), 이 값(그때 최대 0.056)도 문서의 경고도 이를
보지 못합니다. **등록, 미충족:** 이를 알리는 경고는 틀린 답의 95 %를 잡으면서 헛경고가 5 % 이하여야 했습니다. 길이가 두께의 3배와 5배인 막대의 틀린 답 231개에서 세 후보 중 가장 나은 것이 80 %를
잡아, 경고를 넣지 않았습니다.

## 한계

- **아무것도 잡지 않는 부분은 풀기 전에 거부합니다.** 따로 떨어진 부분과, 나머지와 선이나 점으로만 만나는 부분은 모두 지지로
  잡혀 있어야 합니다. `ValueError`가 자유로운 움직임의 수를 알려 줍니다. 규칙은 [선형 풀이](elasticity3d.md)와 같습니다.
- 선형 등방 경화뿐입니다. 운동 경화는 없습니다. 소변형 Prager 배응력은 서로 다른 대변형 확장이 여럿 있습니다. 포화
  경화, 속도 의존, 온도, 손상, 이방성, 소성 스핀도 없습니다.
- 고정 하중뿐입니다. 따라가는 압력과 접촉은 없습니다.
- 선형 사면체는 등적 소성 흐름에서 잠깁니다(위). 평균 팽창을 켠 10절점 사면체를 쓰십시오. 선형 사면체용 F-bar는
  없습니다.
- **두께 방향 요소가 적으면 평균 팽창은 굽힘에서 크게 무릅니다.** 요소 하나에서 부피 변화를 평균하는데, 굽힘에서는 그 값이 두께 방향으로
  달라지기 때문입니다. 자중을 받는 1 × 0.1 × 0.1 탄성 외팔보의 처짐은 두께에 칸이 하나, 둘, 셋일 때 보 이론보다 푸아송 비 0에서 72 %, 8 %, 4 %,
  0.3에서 58 %, 6 %, 2 % 컸습니다. `mean_dilatation=False`에서는 2.2 % 안이었습니다. 경고는 없습니다. 두께 방향 요소를 셋 이상으로 늘리거나, 항복하는
  곳이 적으면 `mean_dilatation=False`를 쓰십시오. 두께가 한 칸인 막대는 당기기만 해도 늘어난 길이의 49–76 %만큼 옆으로 움직입니다.
  `mean_dilatation=False`에서는 0–3 %입니다.
- 완전 소성 상태의 응력에는 `K ln J_bar`의 반올림이 실립니다(F1: OpenBLAS 커널 하나에서 응력의 2.0e-10까지).
- 완전 소성에서는 결과가 하중 경로를 증분으로 나누는 방식(반분한 증분 포함)에 달려 있습니다. G1 구 n = 4에서 선 탐색
  규칙을 바꿔 반분하는 증분이 달라지자 u(a) = 0.2a의 안쪽 압력 오차가 약 8배(5.4e-3에서 7.0e-4로) 바뀌었습니다.
  완전 소성 결과는 정한 하중 계수 열에서 비교하고, 결과의 `load_factor`로 반분한 증분을 확인하십시오.
- 완전 소성에서 평균 팽창 Newton 반복은 2차 수렴 단계 전에 선 탐색 갱신이 몇 번 필요합니다(F5c).
- plasticity3d처럼 Newton 갱신마다 희소 LU를 한 번 합니다. JAX와 PyTorch 값은 거부합니다(TypeError).
