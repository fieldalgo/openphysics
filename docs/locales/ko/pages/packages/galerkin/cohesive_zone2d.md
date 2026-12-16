# 평면 탄성체의 응집 영역 박리

[English](../../../../../packages/galerkin/cohesive_zone2d.md) | **한국어**

`galerkin.cohesive_zone2d.solve_cohesive_zone_2d`는 평면 P1 메시의 두 영역이 곧은 모서리로
이루어진 계면을 따라 준정적으로 떨어지는 과정을 소변형, 평면 변형 또는 평면 응력에서
따라갑니다. 두께 0인 계면 요소가 쌍선형 견인–분리 법칙을 가지며, 손상 시작과 진전은 혼합
모드(I과 II)이고 손상은 되돌아가지 않습니다. 하중은 절점 힘 패턴에 미지의 하중 계수를 곱한
것이고, 제어 변위가 이를 끌고 갑니다. 제어 변위는 하중점 변위이거나 균열 입구의 미끄럼 같은
간접 변위입니다. 하중 단계마다 하중–변위 곡선, 계면 요소마다의 손상, 박리 길이와 과정 영역
길이, 소산 에너지·외부 일·변형 에너지를 돌려줍니다.

```python
from galerkin.cohesive_zone2d import (CohesiveLaw2D, solve_cohesive_zone_2d,
                                      split_mesh_at_interface)

mesh, interface = split_mesh_at_interface(two_region_mesh, lower_region="lower",
                                          upper_region="upper")
law = CohesiveLaw2D(cohesive_stiffness=1e16, cohesive_normal_strength=30e6,
                    cohesive_shear_strength=42.4e6, mode_i_fracture_energy=300.0,
                    mode_ii_fracture_energy=600.0, mixed_mode_exponent=2.0)
arms = {("top_end", 1): 1.0, ("bottom_end", 1): -1.0}   # 이중 외팔보를 벌림
result = solve_cohesive_zone_2d(mesh, youngs_modulus=70e9, poisson_ratio=0.3, plane="strain",
                                interface=interface, cohesive_law=law,
                                prescribed_displacement={("right", 0): 0.0, ("right", 1): 0.0},
                                load_pattern=arms, control_pattern=arms,
                                control_displacement=steps, initial_damage=precrack)
result.force_per_depth            # (S,) N/m, 하중 계수 P
result.load_point_displacement    # (S,) m, P와 일 공액인 변위
result.mean_damage                # (S, E) 계면 요소마다의 손상
result.delaminated_length         # (S,) m, 손상 1인 계면 길이
result.dissipated_energy_per_depth   # (S,) J/m
```

## 입력

- `mesh`: 계면 절점이 둘로 나뉜 `galerkin.mesh.Mesh`. 계면 양쪽이 같은 좌표에 각자의 절점을
  가집니다. `split_mesh_at_interface(mesh, lower_region=, upper_region=)`가 이름 붙은 영역을 가진
  메시에서 이를 만듭니다. 두 영역이 공유하는 모서리의 모든 절점이 위 영역 삼각형용 사본을
  얻습니다(세 번째 영역의 삼각형은 그 절점에 닿으면 안 됨). 경계 절점 집합은 원래 절점을 두고
  사본을 더하며, 위 삼각형의 경계 모서리는 번호가 바뀌므로 팔 끝 모서리 같은 태그가 그 팔을
  따라갑니다.
- `interface`: `CohesiveInterface2D(lower_edges=, upper_edges=)`, 짝이 맞는 (E, 2) 절점 쌍. 아래쪽
  모서리 e와 위쪽 모서리 e는 기준 좌표가 같고 끝 j가 끝 j에 놓입니다. 각 쪽은 정확히 삼각형
  하나의 모서리여야 합니다. 법선은 아래 영역에서 위 영역으로 향합니다.
- `youngs_modulus`(Pa)와 `poisson_ratio`: 스칼라 또는 {영역 이름: 값}; `plane`: `"strain"` 또는
  `"stress"`. 등방 선형 탄성 영역.
- `cohesive_law`: `CohesiveLaw2D`, 다음 절 참고.
- `prescribed_displacement`: 동차 지지, {(절점 또는 `boundary_edges` 태그, 성분): 0.0}. 0이 아닌
  값은 거부합니다. 하중은 패턴으로 들어옵니다.
- `load_pattern` f와 `control_pattern` c: {(절점 또는 `boundary_edges` 태그, 성분): 가중치},
  무차원. 태그의 가중치는 그 모서리들에 길이 비례로 퍼지므로(균일 견인의 절점 가중치) 한 태그의
  가중치 합은 준 가중치와 같습니다. 가하는 절점 힘은 P f이고 P(N/m)는 미지수입니다.
- `control_displacement`: 하중 단계마다 c · u의 값 s(m)의 수열. 올라가다 내려가고(제하) 다시
  올라가도 됩니다.
- `initial_damage`: None 또는 계면 요소마다 [0, 1]의 값 (E,). 1은 예비 균열이며 여전히 관입에
  저항합니다.
- Newton 방법의 `relative_tolerance`(기본 1e-8)와 `iteration_limit`(기본 30).

NumPy 값만 받습니다. 숫자 대신 글자를 주면 `TypeError`이고 JAX·PyTorch 값은 거부합니다.

## 응집 법칙

계면 점의 분리는 `[미끄럼, 열림]` = R (u_위 − u_아래)이고 R은 기준 모서리의 행 (t, n)입니다.
두 모드에 공통인 초기 강성 K(`cohesive_stiffness`), 법선·전단 강도 N과 S, 인성 G_Ic와 G_IIc,
지수 η ≥ 1로, Camanho와 Dávila(NASA/TM-2002-211737)의 법칙을 Turon, Camanho, Costa, Dávila(Mech.
Mater. 38 (2006) 1072)의 꼴로 쓰면

- 등가 분리 λ = sqrt(⟨열림⟩² + 미끄럼²), 모드 혼합도 B = 미끄럼²/λ²;
- 시작 δ₀² = (N/K)² + ((S/K)² − (N/K)²) B^η;
- 최종 분리 δ_f = [(N/K)(2G_Ic/N) + ((S/K)(2G_IIc/S) − (N/K)(2G_Ic/N)) B^η] / δ₀;
- 손상 d = 이력 전체에서 δ_f (λ − δ₀) / (λ (δ_f − δ₀))의 최댓값, [0, 1]로 자름;
- 견인 (1 − d) K · 미끄럼과 (1 − d) K · 열림 + d K c(열림). 음의 열림(관입)은 d와 관계없이 손상되지
  않은 K(벌칙 접촉)이고, c = min(열림, 0)을 |열림| < ε = 0.01 N/K(`CONTACT_BAND`)에서 C¹로 매끄럽게 했습니다.
  띠 안에서는 c = −(ε − 열림)²/(4ε)입니다. 정확한 벌칙 접촉에서는 손상된 점 여럿이 거의 0 간극에 있을 때
  (ENF 시험의 예비 균열 면) Newton 방법이 순환합니다. 띠가 이를 없애는 대신, 0 간극의 손상된 점은 닫힘
  견인 d K ε/4를 가집니다(아래 자료로 75 kPa, N의 0.25 %).

비례 경로에서 곡선 아래 넓이는 K δ₀ δ_f / 2 = G_Ic + (G_IIc − G_Ic) B^η, 곧 Benzeggagh–Kenane
인성입니다. 각 순수 모드는 2 G_c / 강도 > 강도 / K여야 합니다. Turon 등(Compos. A 41 (2010)
1857)은 S = N sqrt(G_IIc/G_Ic)이면 모드 혼합도가 바뀔 때 에너지가 생기지 않음을 보였습니다. 이
법칙은 그것을 강제하지 않습니다. `CohesiveLaw2D.evaluate(interface_separation=, damage=)`는 주어진
분리에서 견인, 갱신한 손상, 일관 접선을 돌려줍니다.

## 이산화와 풀이

- 계면 요소는 변위가 선형인 곧은 모서리 쌍이며 두 끝 절점에서 적분합니다(Newton–Cotes, 각
  가중치 L/2). 강성이 큰 계면에서 Gauss 적분이 보이는 견인 진동을 피합니다(Schellekens, de
  Borst, Int. J. Numer. Meth. Eng. 36 (1993) 43). 손상은 이 점들에 있습니다.
- 각 하중 단계는 제약 c · u = s 아래 평형을 경계 행렬 [[K_t, −f], [cᵀ, 0]]에 대한 Newton
  방법(희소 LU)으로 풉니다. K_t는 몸체 강성과 계면의 일관 접선을 더한 것입니다. 변위 제어 단계는 할선
  접선(탄성 예측자)에서 시작하고, 이후 반복과 소산 제어 하위 단계는 처음부터 손상 곡면 위의 점에 연화
  접선을 씁니다.
- 수렴하지 않는 단계는 적응 하위 단계로 나눕니다. 증분을 반으로 줄이고, 수렴한 하위 단계는
  두고, 성공하면 증분을 다시 두 배로 하며, 단계의 1/1024까지 내려갑니다. 그보다 작으면 제어
  변위 자체가 되돌아가는 것이므로(거친 계면 메시에서는 한 점이 끊어지며 놓는 에너지가 단계가
  받을 수 있는 것보다 큼) 그 단계는 소산 제어, 곧 Gutiérrez(Commun. Numer. Meth. Eng. 20 (2004)
  19)와 Verhoosel, Remmers, Gutiérrez(Int. J. Numer. Meth. Eng. 77 (2009) 1290)의 호장법으로
  이어집니다. 제약 (P₀ f · u − P f · u₀)/2 = τ가 하위 단계에서 풀리는 에너지를 정합니다. 경로가
  제어 변위에서 다시 올라가면(snap-back을 지나면) Newton이 더 손상된 상태에서 그 단계의 제어 값을 다시
  시도합니다(경로가 목표를 지났으면 목표 아래의 마지막 오르는 상태에서).
  `substep_count`와 `dissipation_control_substep_count`가 둘을 알려 줍니다.
- 간접 제어는 제어량이 계속 커지는 한 하중점 변위의 snap-back을 따라갑니다. 끝 노치 굽힘
  시험에서는 하중점 처짐이 줄어드는 동안 균열 입구 미끄럼은 커집니다.

## 결과

`CohesiveZone2DResult`(평면: 힘과 에너지는 깊이 1 m당), 단계 S개와 계면 요소 E개:

| 필드 | 모양 | 단위 | 뜻 |
|---|---|---|---|
| `control_displacement` | (S,) | m | c · u |
| `force_per_depth` | (S,) | N/m | 하중 계수 P |
| `load_point_displacement` | (S,) | m | f · u, P의 일 공액 |
| `damage` | (S, E, 2) | 1 | 각 요소 두 끝점의 손상 |
| `mean_damage` | (S, E) | 1 | 그 평균, 요소의 손상 |
| `delaminated_length` | (S,) | m | 손상 1인 계면 길이(초기 손상 포함) |
| `process_zone_length` | (S,) | m | 0 < 손상 < 1인 계면 길이 |
| `dissipated_energy_per_depth` | (S,) | J/m | 각 점의 하중 경로를 따른 ∫ (K λ²/2) dd, 하위 단계의 모드 혼합도에서 정확 |
| `external_work_per_depth` | (S,) | J/m | 모든 하위 단계에 걸친 사다리꼴 ∫ P d(f · u) |
| `strain_energy_per_depth` | (S,) | J/m | 몸체 에너지와 계면 탄성 에너지의 합 |
| `iteration_count`, `substep_count`, `dissipation_control_substep_count` | (S,) | 1 | 단계의 Newton 반복과 하위 단계 |
| `displacement` | (N, 2) | m | 마지막 단계 |
| `interface_separation`, `interface_traction` | (E, 2, 2) | m, Pa | 마지막 단계, 두 점의 [미끄럼, 열림] |

완전히 손상된 점은 정확히 G_c(B) 곱하기 그 길이만큼 소산했으므로, 소산 에너지를 인성으로 나누면
새 균열 길이에 반쯤 쓰인 과정 영역을 더한 값이 됩니다. 외부 일에서 변형 에너지를 뺀 값은 일의
사다리꼴 오차 안에서 이와 같습니다.

## 검증

측정 전에 기준, 참조, 허용치를 미리 등록했고, 측정 전 개정 하나로 소산 제어 대체 경로와 반올림
조항을 더했습니다. 재료: E = 70 GPa, ν = 0.3, 평면 변형, 깊이 1; K = 1e16 Pa/m, N = 30 MPa,
S = N sqrt(2), G_Ic = 300 N/m, G_IIc = 600 N/m, η = 2. 팔 두께 H = 2 mm; 한 변 H/n_t인 정사각형
칸의 구조 메시, n_t = 4, 8, 16. 이중 외팔보(DCB): 길이 60 mm, 예비 균열 20 mm, 먼 끝 고정, 균일한
끝 견인으로 벌림. 끝 노치 굽힘(ENF): 경간 100 mm, 예비 균열 30 mm(a₀/L = 0.6, 하중점 제어로는
불안정), 경간 가운데 1 mm 구간에 하중, 균열 입구 미끄럼으로 제어.

독립 참조:

- 보 이론(등록에서 유도): DCB C = 8a³/(E'H³), G = 12P²a²/(E'H³), 전파 곡선 P(δ) =
  [2(G_Ic E'I)^{3/2}/(3E'Iδ)]^{1/2}. 균열 길이에 상수 보정을 더해도 바뀌지 않으므로 전파 구간의 보
  참조로 씁니다. 보정 보 이론(Williams 1989). ENF C = (3a³ + 2L³)/(8E'H³), G_II =
  9P²a²/(16E'H³)(Castigliano)와 그 보정(Wang, Williams 1992).
- LEFM 연속체: 같은 메시에 길이 a인 견인 없는 틈을 둔 `galerkin.elasticity.solve_elasticity`, 해에서
  얻은 컴플라이언스와 `galerkin.fracture.crack_tip_integrals`의 J 적분에서 얻은 G를 a의 격자에서
  구합니다. ENF는 자유 틈이 관입하므로(K_I/K_II = +1.2) 틈 면을 법선 방향으로 묶습니다(마찰 없는
  양방향 접촉; 그러면 |K_I/K_II| ≤ 0.011).
- 외삽한 연속체(n_t = 16과 32, 2차)는 보정 보 이론과 DCB 컴플라이언스에서 −6.5 %, DCB 임계 하중에서
  +2.3 % 다르므로 그 둘은 보고만 하고 합격 판정에 쓰지 않습니다. ENF 보 공식은 1.3 % 안에서 맞습니다.

이 응집 정식화를 가진 허용 라이선스 참조 풀이기를 찾지 못했으므로, 비교는 해석해와 galerkin의
독립된 LEFM 경로입니다.

등록 연구의 결과는 [검증 결과](#검증-결과)에 있습니다.

## 검증 결과

측정한 엔진: 닫힘 띠를 더한 커밋(등록의 두 번째 개정)의 이 모듈이며, 모든 등록 실행이 이것을 썼습니다. 띠가
없던 엔진으로 처음 돌린 측정은 ENF(n_t = 8, 16)와 제하 실행에서 멈췄고, 그때 끝난 실행은 판정 없이 버렸습니다.

| 기준 | 등록값 | 결과 | 판정 |
|---|---|---|---|
| M1 법칙: 넓이 = G_Ic + (G_IIc − G_Ic)B^η, 최댓값 = Kδ₀ (B = 0 … 1) | 1e-9, 1e-12 | ≤ 2.8e-13, ≤ 1.1e-16 | 충족 |
| M2 접선 대 중앙 차분, 상태 2000개 | ≤ 1e-6 K | 2.8e-9 K | 충족 |
| M3 제하는 할선, 손상 불변 | 1e-12 | 정확(띠 밖 열림 9개; 열림 0에서는 띠의 닫힘 견인 −dKε/4) | 충족(띠 때문에 좁힘) |
| D1 DCB 첫 단계 컴플라이언스 대 같은 메시 LEFM, n_t = 4/8/16 | ≤ 0.5 % | +0.046 / +0.057 / +0.065 % | 충족 |
| D2 DCB P_max / P_c,LEFM(a₀), n_t = 8/16 | [0.90, 1.02] | 0.916 / 0.925 | 충족 |
| D3 DCB 전파 대 같은 메시 LEFM, n_t = 8/16 | ≤ 2 % | 2.25 % / 0.57 % | 등록, 미충족(n_t = 8) |
| D4 DCB 전파 대 보 닫힌 꼴 P(δ), n_t = 16 | ≤ 2.5 % | 0.54 % | 충족 |
| D5 DCB 컴플라이언스 대 외삽 연속체, n_t = 16 | ≤ 2.5 % | −1.70 % | 충족 |
| D6 응집 메시 수렴: r(8) − r(16); e3(16) ≤ e3(8) + 0.002 | ≤ 0.01 | −0.0094; 0.57 % ≤ 2.45 % | 충족 |
| D7 하중 단계 반감(5 → 2.5 µm), n_t = 8 | ≤ 0.1 % | P 0.061 %, P_max 1.4e-12, 박리 길이 같음 | 충족 |
| L LEFM 극한, n_t = 16, N = 15/30/60 MPa | e_peak 감소; e3(60) ≤ e3(15); e_peak(60) ≤ 4 % | L_PENDING | L_VERDICT |
| N1 ENF 첫 단계 컴플라이언스 대 묶은 LEFM, n_t = 4/8/16; 16에서 SBT 대비 | ≤ 0.5 %; ≤ 3 % | +0.014 / +0.018 % / 판정 불가(첫 단계에 손상); +0.51 % | 판정 가능한 곳에서 충족 |
| N2 ENF P_max / P_c,LEFM(a₀), n_t = 8/16; SBT 대비 | [0.90, 1.02]; [0.88, 1.03] | 0.890 / 0.901; 0.901 | 등록, 미충족(n_t = 8) |
| N3 ENF P(CSD) 대 묶은 LEFM, n_t = 16/8 | ≤ 3 % / 4 % | 0.58 % / 2.26 % | 충족 |
| N4 최대 하중 뒤 ENF 하중점 처짐 감소, n_t = 4/8/16 | ≥ 0.5 % | 0.78 / 0.20 / 0.10 %(LEFM: 3.8 / 2.2 / 1.8 %) | 등록, 미충족(n_t = 8, 16) |
| E1 W − U − D, DCB와 ENF(n_t = 16) | ≤ D의 0.5 % | 1.0e-4, 6.5e-5 | 충족 |
| E2 D 증분 대 G_c × 새 균열 길이(DCB 16.4 mm, ENF 10.8 mm) | ≤ 3 % | −0.22 %, −0.23 %(W − U: −0.22 %, −0.23 %) | 충족 |
| I 제하·재하중의 비가역성, n_t = 8 | I1–I4 | δ = 0에서 첫 재하중 단계에서 멈춤 | 등록, 판정 불가 |
| C 모든 등록 실행이 끝남 | — | 제하 실행만 빼고 끝남; 소산 제어 하위 단계: DCB n_t = 4/8 60/48, 단계 반감 실행 128, 나머지 0 | 등록, 미충족 |

숫자가 말하는 것:

- 응집 영역 길이당 요소 30개(n_t = 16)에서 엔진은 전파 구간에서 LEFM 연속체와 보 닫힌 꼴을 재현하고
  (D3, D4: 0.6 %), 모드 I과 모드 II 모두 새 균열 단위 길이당 G_c를 0.25 % 안에서 소산합니다(E2).
- 응집 영역당 15개(n_t = 8)에서는 전파 곡선이 톱니 모양이 되어 등록한 2 %에 대해 2.25 %이고, ENF 최대
  하중은 LEFM보다 11 % 낮습니다(N2). 영역당 7.6개(n_t = 4)에서 DCB 오차는 6.9 %입니다. 추정 응집 영역
  길이당 계면 요소 약 30개를 쓰세요.
- 최대 하중은 최대 하중 전에 과정 영역이 생기므로 LEFM보다 7–11 % 낮습니다(D2, N2).
- 하중점 처짐의 ENF snap-back은 균열 입구 제어로 따라가지만(모든 단계 수렴), 그 크기는 LEFM의
  1.8–3.8 % 대신 0.1–0.8 %입니다. 7 mm 모드 II 과정 영역이 둥글게 만듭니다(N4). 이 크기는 등록 실행 전
  n_t = 4(0.45 %, 더 거친 단계)에서 보았고 그때 공개했으며, 문턱은 그대로 두었습니다.
- 제하 실행을 δ = 0까지 사후에 다시 돌리면 제하는 정확히 할선이고 손상은 그대로입니다(편차 7e-11;
  δ = 0의 힘은 닫힘 띠 때문에 −1.05e-4 P_max). 그러나 완전히 제하된 상태에서의 재하중은 수렴하지
  않습니다(한계 참고). 빠른 시험은 더 작은 DCB에서 제하와 재하중을 확인하며, 거기서는 수렴합니다.
- 보정 보 이론은 보고만 합니다. DCB 컴플라이언스는 그보다 8.1 %, P_max는 4.3 % 낮습니다(연속체 자체가
  −6.5 %, +2.3 % 다름, 위 참조 참고).

## 한계

- 2D, P1 삼각형, 평면 변형 또는 평면 응력, 등방 선형 탄성 영역.
- 작은 변위와 회전: 계면 좌표계는 기준 좌표계이고 몸체는 선형입니다(연구에서 DCB 팔이 약
  0.05 rad 회전하며, 참조도 선형).
- P1 삼각형은 굽힘에서 뻣뻣합니다. 2 mm 팔을 두께 방향 요소 4개로 나누면 DCB 컴플라이언스가 외삽
  연속체보다 19 % 작으므로 보 이론 정확도에는 고운 메시가 필요합니다. 응집 영역은 계면 요소 여러
  개로 풀어야 합니다(연구는 추정 응집 영역 길이당 7.6–43개).
- 절점끼리 맞는 곧은 계면 모서리; 호출 하나에 계면 하나(서로 떨어진 계면 구간 여럿을 그 안에
  나열할 수는 있음).
- 점성 정규화, 속도 효과, 닫힌 균열 면의 마찰, 열·습기 하중, 피로는 없습니다.
- 소산 제어 대체 경로는 제어 변위의 snap-back을 따라가며, 소산 자체의 전환점은 따라가지 않습니다.
- 지지는 동차이고 하중은 하중 패턴으로만 들어옵니다.
- 완전히 제하된 상태에서 재하중하면 수렴하지 않을 수 있습니다(등록 제하 실행 n_t = 8이 첫 재하중
  단계에서 멈춤). 그때 손상된 면 여럿이 닫힘 띠 안에 있습니다.
- 닫힘 띠 때문에 제하 뒤 하중 0에서 작은 힘이 남습니다(연구에서 최대 하중의 1e-4).
- NumPy 값만(JAX·PyTorch 미분 없음).
