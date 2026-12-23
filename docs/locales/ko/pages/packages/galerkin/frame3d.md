# 3D 골조: 보와 트러스 부재

[English](../../../../../packages/galerkin/frame3d.md) | **한국어**

`galerkin.frame3d`는 공간에 놓인 두 절점 직선 부재로 된 골조를 풉니다. 부재는 Timoshenko 보와 트러스 부재입니다.
선형 정해석(`solve_frame_3d`), 고유진동수(`solve_frame_modes_3d`), 선형 좌굴(`solve_frame_buckling_3d`)을 다룹니다.
각 부재는 다섯 가지 단면 가운데 하나를 쓰며, 끝단 해제(힌지), 선 하중, 온도 변화를 가질 수 있습니다.

```python
import numpy as np
from galerkin.frame3d import Member, i_section, solve_frame_3d

nodes = np.array([[0, 0, 0], [0, 4, 0], [6, 4, 0], [6, 0, 0]], float)      # m; x-y 평면의 문형 골조
sec = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=0.3)
steel = dict(section=sec, youngs_modulus=210e9, shear_modulus=81e9, mass_density=7850.0)
members = [Member(0, 1, orientation=(-1, 0, 0), **steel), Member(1, 2, orientation=(0, 1, 0), **steel),
           Member(2, 3, orientation=(1, 0, 0), **steel)]
held = {0: "clamped", 3: "clamped", 1: ("uz", "rx", "ry"), 2: ("uz", "rx", "ry")}
r = solve_frame_3d(nodes, members, held=held, force={1: (2e4, 0, 0)}, line_force_density={1: (0, -5e3, 0)})
r.displacement[1]            # m, 전역 축
r.bending_moment[1][:, 1]    # 보를 따른 Mz, N m, 11개 계산점
r.reaction_force[0], r.reaction_moment[0]
```

## 모델

- **미지수.** 각 절점은 전역 축의 (ux, uy, uz, rx, ry, rz)를 가지며 단위는 m와 rad입니다. 트러스 부재만 만나는
  절점에는 회전이 없습니다. 만나는 모든 부재가 해제한 절점 회전은 미지수에서 빠지며, 그곳에 준 모멘트는 거부합니다.
- **국소 축.** x̂는 부재의 `start` 절점에서 `end` 절점으로 향합니다. ŷ는 부재의 `orientation` 벡터에서 x̂에
  수직인 부분이고, ẑ = x̂ × ŷ입니다. 보에는 `orientation`이 필요하고, 트러스 부재는 이를 쓰지 않습니다.
- **보.** 함수가 Timoshenko 방정식의 정확한 동차해인 두 절점 3D Timoshenko 요소입니다. 처짐은 3차, 단면 회전은
  2차이며, 각 굽힘 평면에서 Φ = 12 E I/(κ G A L²)로 묶입니다(Przemieniecki 1968, §5.6; Friedman과 Kosmatka 1993).
  x–y 평면 굽힘은 Iz와 κy를, x–z 평면 굽힘은 Iy와 κz를 씁니다. 축 신장(EA)과 Saint-Venant 비틀림(GJ)은 선형입니다.
  - 강성이 정확합니다. 그래서 절점값은 절점 하중에 대해 정확하고, 같은 함수의 일관 하중을 쓰면 균일 부재 하중에
    대해서도 정확합니다.
  - 전단 잠김이 없습니다: Φ → 0이면 Euler–Bernoulli Hermite 요소가 됩니다.
- **트러스 부재**(`kind="truss"`). 축 강성만 가지며 핀 접합입니다. 해제, 가로 선 하중, 온도 기울기를 받지 않습니다.
- **끝단 해제.** `released=(("rz", "end"), ...)`는 부재의 `"start"` 또는 `"end"`에서 국소 성분(`ux`, `rx`, `ry`,
  `rz`)을 절점에서 풉니다. 해제된 끝단은 자기 미지수를 가지므로 강성·질량·기하 강성이 일관되며, 응축하지 않습니다.
  양 끝에서 `rx`(또는 `ux`)를 해제한 부재는 기구로 보고 거부합니다.
- **질량.** 같은 함수의 일관 질량입니다: 병진 ρA, 회전 ρIy와 ρIz, 비틀림 ρ(Iy + Iz)(J가 아니라 극관성 모멘트).
  트러스 부재는 선형 병진 질량을 가집니다.
- **좌굴.**
  - 주어진 하중의 정해석이 부재마다 축력 N(x)를 정합니다.
  - 문제는 (K + λ K_G) φ = 0이고, K_G = ∫ N (v'ᵀv' + w'ᵀw') dx + ∫ N (Ip/A) θx'ᵀθx' dx입니다. 둘째 항이 이중
    대칭 기둥의 순수 비틀림 좌굴 P = G J A/Ip를 줍니다.
  - 이 비틀림 계수는 **중복**됩니다: 균일 축력에서 부재의 모든 비틀림 형상이 같은 λ를 가지며, 자유 비틀림
    미지수마다 하나씩입니다. 비틀림 하중이 더 낮은 단면(얇은 벽 열린 단면)에서는 처음 모드들이 모두 비틀림이 되어
    굽힘 하중을 가릴 수 있습니다. 굽힘 하중을 얻으려면 부재의 자유 비틀림 미지수보다 많은 모드를 요청해
    `torsion_energy_fraction`(비틀림 ≈ 1, 굽힘 ≈ 0)을 읽거나, 비틀림 항을 빼는 `torsional_buckling=False`를 주세요.
  - **빠진 것:**
    - 굽힘·비틀림 모멘트의 기하 항, 그래서 횡-비틀림 좌굴이 없습니다. **이때 참된 하중 계수는 훨씬 낮을 수 있습니다.**
      Code_Aster SSLL105의 L자 띠판은 면 안의 하중 0.680 N에서 옆으로 좌굴하는데 이 풀이는 1.648 N을 줍니다. 반대 방향으로는
      1.088 N에서 좌굴하는데 이 풀이는 좌굴을 찾지 못합니다. 첫 하중 계수에서 모멘트가 골조 전체 길이의 보를 좌굴시키는
      모멘트(굽힘은 다른 축의 I로 π √(E I G J)/S, 비틀림은 2π E I/S)의 0.05를 넘으면 `FrameMomentWarning`을 냅니다. 이 항을
      넣은 시제품과 일곱 모양의 골조 675개에서 비교했을 때, 하중 계수가 1 % 넘게 바뀐 경우는 모두 0.058 이상이었습니다. 그보다
      적게 바뀐 골조도 다섯 가운데 하나꼴로 경고했습니다;
    - 뒤틀림 강성, 그래서 I형처럼 열린 단면의 순수 비틀림 좌굴을 낮게 봅니다(Vlasov 뒤틀림이 이를 높입니다);
    - 전단 중심 편심;
    - P-Δ와 큰 회전.

## 단면

각 생성자는 `Section`을 돌려줍니다: A, ŷ와 ẑ에 대한 (Iy, Iz), J, ŷ와 ẑ 방향 전단의 (κy, κz), 응력용 단면점.
표에 어느 값이 정확한지 적었습니다.

| 생성자 | 형상 | 정확 | 근사 |
|---|---|---|---|
| `rectangle_section(width=b, height=h, poisson_ratio=ν)` | b는 ŷ, h는 ẑ 방향 | A, Iy = b h³/12, Iz = h b³/12; J는 Saint-Venant 급수(Timoshenko와 Goodier 1970, §109)를 항이 합의 1e-16보다 작아질 때까지 합함 | κ = 10(1 + ν)/(12 + 11ν), Cowper(1966) |
| `circle_section(radius=r, poisson_ratio=ν)` | 속찬 원 | A, I = π r⁴/4, J = π r⁴/2 | κ = 6(1 + ν)/(7 + 6ν), Cowper |
| `tube_section(tube_outer_radius=ro, tube_inner_radius=ri, poisson_ratio=ν)` | 원형 관 | A, I, J = π(ro⁴ − ri⁴)/2 | Cowper의 속빈 원 κ, m = ri/ro |
| `i_section(height=h, flange_width=b, flange_thickness=tf, web_thickness=tw, poisson_ratio=ν)` | 이중 대칭, 웨브는 ẑ 방향, 필렛 없음 | 세 직사각형의 A, Iy, Iz | J = (2 b tf³ + (h − 2tf) tw³)/3 얇은 벽 근사(Young과 Budynas, *Roark's* 7판, 표 10.7); κz는 Cowper의 얇은 벽 I, κy는 플랜지 면적의 5/6을 A로 나눈 값 |
| `general_section(cross_section_area=, second_moment_of_area=(Iy, Iz), torsion_constant=, shear_correction_factor=(κy, κz), section_points=None)` | 주 도심축의 임의 단면 | 준 그대로 | — |

받지 않는 것: 축이 주축이 아닌 단면(Iyz ≠ 0)과 전단 중심이 도심에서 벗어난 단면.

## 입력과 출력

| 키워드 | 뜻 |
|---|---|
| `nodes` | (N, 3) m |
| `members` | `Member(start, end, section=, youngs_modulus=, shear_modulus=, mass_density=, linear_expansion_coefficient=, orientation=, released=(), kind="beam")` |
| `held` | {절점: `"clamped"` \| `"pinned"`(병진) \| 성분 이름}, 0으로 고정 |
| `prescribed` | {절점: {성분: 값}} m 또는 rad |
| `force`, `moment` | {절점: (3,)} 전역 축의 N과 N m |
| `line_force_density` | {부재: (3,)} N/m, 부재를 따라 균일. 또는 (2, 3)이면 선형 하중의 시작값과 끝값. `line_force_axes`가 `"global"`(기본) 또는 `"local"` |
| `line_loads` | {부재: [(a, b, q_a, q_b), ...]}: a의 q_a (3,)에서 b의 q_b로 선형인 하중, 0 ≤ a < b ≤ L, m와 N/m |
| `point_forces`, `point_moments` | {부재: [(a, F 또는 C (3,)), ...]}, 0 < a < L, m, N, N m(끝의 하중은 절점에 둠) |
| `member_load_axes` | `line_loads`, `point_forces`, `point_moments`의 축: `"global"`(기본) 또는 `"local"` |
| `springs` | {절점: {성분: k}}: 전역 축의 탄성 지지. `ux`, `uy`, `uz`는 N/m, `rx`, `ry`, `rz`는 rad당 N m. 잡거나 지정한 성분에는 거부 |
| `temperature_change` | {부재: ΔT} K, 균일 |
| `temperature_gradient` | {부재: (∂T/∂y, ∂T/∂z)} 국소 축의 단면 가로 방향 K/m. 더운 쪽이 늘어나므로 부재는 그 반대쪽으로 휩니다: 열 곡률 κz = −α ∂T/∂y, κy = +α ∂T/∂z |
| `stations` | 단면력을 보고하는 부재별 점의 개수(기본 11) |

**부재 안의 하중**은 더해집니다: 한 위치의 집중 하중들, 겹치는 구간 하중들. 하중 벡터는 요소 자신의 형상 함수에서 나오므로
절점 값은 정확하게 남습니다. 단면력, 계산점 장, `largest_normal_stress`는 조각마다 하중을 따릅니다: 집중 힘에서 N, V, T가,
집중 모멘트에서 M이 뜁니다. 하중점 사이에서 M은 많아야 삼차식이고, 안쪽의 극값을 찾습니다. 계산점이 집중 하중 위에 정확히
놓이면 하중 **뒤**(부재 끝 쪽)의 단면력을 보고합니다. 좌굴은 하중점 사이 조각마다 기하 강성을 적분합니다. `springs`는 정적,
고유진동, 좌굴에 모두 들어가며, 스프링만으로 지지한 골조도 풉니다.
| `mode_count` | 원하는 모드 또는 좌굴 계수의 개수 |
| `torsional_buckling` | 좌굴만: 축력 비틀림 항을 넣음(기본 `True`); `False`면 굽힘 계수만 |

**`FrameResult`가 담는 것:**
- `displacement`, `rotation` (N, 3)과 부재마다 국소 축 행 x̂, ŷ, ẑ인 `frame` (M, 3, 3);
- 시작 절점으로부터의 거리 `position` (M, S);
- 바깥 법선이 +x̂인 면의 국소 축 단면력: `normal_force` (M, S)(인장 양수), `shear_force` (M, S, 2)(Vy, Vz),
  `torsional_moment` (M, S), `bending_moment` (M, S, 2)(My, Mz). 모멘트는 x̂, ŷ, ẑ에 대해 오른손 규약입니다;
- 고정·지정 성분의 `reaction_force`와 `reaction_moment` (N, 3);
- 스프링의 −k u인 `spring_force`와 `spring_moment` (N, 3)(`strain_energy`에 스프링의 k u²/2가 들어감);
- 준 절점 하중 `applied_force`와 `applied_moment`;
- `strain_energy` ∫ (N²/EA + V²/κGA + T²/GJ + M²/EI)/2;
- `normal_stress(member, section_points=None)`: 각 계산점과 단면점에서 σ = N/A − Mz y/Iz + My z/Iy를 돌려줍니다;
- `largest_normal_stress(member, section_points=None)`: 부재를 따라 |σ|가 가장 큰 값의 (σ, x, 단면점 번호)를
  돌려줍니다. 균일 부재 하중에서 한 단면점의 σ는 x의 이차식이므로 양 끝과 꼭짓점에서 계산합니다. 그래서 계산점에서의
  최대가 아니라 정확한 최대입니다;
- `station_displacement`, `station_rotation` (M, S, 3), 전역 축: 계산점에서 요소의 정확한 변위와 회전. 부재의 끝값(해제한
  끝은 그 끝의 미지수)과 단면력에서 적분합니다: u' = N/EA + αΔT, φ' = T/GJ, θ' = M/EI + 열 곡률, w' = θ + V/κGA.
  절점 변위만으로는 부재 안의 처짐을 놓칩니다. 부재 하나로 된 단순 지지 보에 균일 하중을 주면 절점 처짐은 0이고,
  가운데 계산점이 5wL⁴/384EI + wL²/8κGA를 줍니다. 트러스 부재에는 회전 장이 없고(0), 가로 변위는 선형입니다.

`member_axes(nodes, members)`는 풀지 않고 풀이가 쓰는 (M, 3, 3) 축을 `FrameResult.frame`과 같게 돌려줍니다. 국소 축의
하중 q_local은 전역 축에서 `R.T @ q_local`입니다.

단면력은 부재의 끝단력과 선 하중의 정확한 정역학에서 나오므로 부재 안에서 정확합니다. 전단 응력은 보고하지 않습니다.

**`FrameModesResult`가 담는 것:**
- `frequency` (Hz);
- 가장 큰 병진이 +1이 되도록 맞춘 `mode_displacement`와 `mode_rotation`(1/m)(병진이 없는 모드는 가장 큰 회전이
  +1);
- 그 형상의 φᵀMφ인 `modal_mass` (kg);
- 모드 탄성 에너지 가운데 비틀림의 몫 `torsion_energy_fraction`.

**`FrameBucklingResult`가 담는 것:** `load_factor`, 같은 배율의 `buckling_displacement`와 `buckling_rotation`,
`torsion_energy_fraction`, `prestress`(정해석 `FrameResult`).

**이름을 밝혀 거부하는 것(`ValueError`):**
- 길이가 0인 부재;
- 부재에 평행한 orientation, 또는 보에 orientation이 없음;
- 양수가 아니거나 유한하지 않은 성질;
- (−1, 0.5) 밖의 ν;
- 맞지 않는 I·관 치수;
- 모르는 성분·해제와 해제 기구;
- 트러스 부재의 가로 하중이나 온도 기울기;
- 범위 밖 절점 번호와 어느 부재도 쓰지 않는 절점;
- 기구이거나 지지가 모자란 골조(자유 운동을 밝힘). 이 판정은 길이 단위에 의존하지 않습니다. 자유 강성을
  인수분해하기 전에 Jacobi 척도화(D^-1/2 K D^-1/2, 대각 1)하고, 척도화한 피벗이 1e-12 이하이면 기구로 봅니다.
  정적·고유진동·좌굴 풀이도 척도화한 행렬을 쓰고, 정적 풀이는 보상 잔차(작업 정밀도의 두 배)로 다듬습니다. 같은 골조를 길이
  1e-5 m에서 1e3 m까지 바꾸어도 무차원 결과가 1e-9 안에서 같습니다(`tests/galerkin/test_frame3d_scale.py`).
  부재 3000개의 정상 외팔보도 척도화한 피벗이 1e-8 위에 있고, 반올림 오차는 사슬의 조건수 n^4 근처입니다(부재
  600개에서 끝 처짐의 3e-6 이하);
- 고정이면서 지정인 성분;
- 1보다 작거나 자유 미지수보다 큰 `mode_count`;
- 2보다 작은 `stations`;
- 압축 부재가 없거나 양의 계수가 없는 좌굴.

텍스트 값과 JAX·PyTorch 값은 `TypeError`입니다.

## 검증

구현 전에 보·골조 사전 등록과 그 보정 1에 등록했습니다. Linux x86_64, Python 3.12.3, 한 스레드이며, OpenBLAS
Haswell과 SkylakeX에서 결과가 같습니다.

| 확인 | 사례 | 결과 |
|---|---|---|
| S1 | 외팔보 끝 하중, L/h = 3(Φ = 0.34), 두 평면, 요소 1·7개, PL³/(3EI) + PL/(κGA)와 비교 | ≤ 5e-14(기준 1e-12) |
| S2 | 단순 지간 균일 하중, 요소 2·6개: 중앙 처짐, 부재마다 11개 계산점의 M과 V | ≤ 1e-12 |
| S3 | 축력, 비틀림(원, 관, 직사각형, I), 자유·고정 균일 ΔT, 부호 있는 열 기울기 끝값 | ≤ 1e-12 |
| S4 | 3힌지 문형 골조(기초 핀, 꼭대기 해제): 반력과 모든 부재를 따른 모멘트를 정역학과 비교 | ≤ 1e-12 |
| S5 | 절점 8개·부재 10개의 공간 골조(경사 부재, 해제, 트러스 부재, 선 하중, ΔT)를 시험 안에 교과서 요소 행렬로 쓴 밀집 행렬 해와 비교 | 2.9e-14(기준 1e-10) |
| S6 | 그 골조를 무작위 회전 3개로 돌림: 변위는 회전하고 단면력·진동수는 그대로 | 1.4e-13(기준 1e-11) |
| S7 | 반력·절점 하중·부재 하중의 힘과 모멘트 평형 | 5 m 위 3e4 N 하중에서 모멘트 1.0e-9 N m |
| S8 | 정정 6부재 공간 트러스를 절점법과 비교 | ≤ 1e-12 |
| S9 | 외팔보 L/h = 1000을 Euler–Bernoulli와 비교 | **등록, 미충족**: 1.9e-7(기준 1e-9). 차이는 정확히 전단 항 E/(4κG)(h/L)²이며, 올바른 Timoshenko 요소는 이 항을 남깁니다. Timoshenko 닫힌 해와는 요소 1·10개에서 4e-16과 5e-13(사후) |
| E1 | 빨라진 조립(COO 한 번, 공유하는 요소 행렬, 희소 분해의 대칭 순서)을 이전 엔진과 골조 아홉 개에서 묶음별로 비교 | 여덟 개에서 ≤ 1e-12. 9 × 9 × 6 공간 격자의 모드 형상은 **등록, 미충족**: 2.6e-12(기준 1e-12), 진동수는 1.1e-13. 강성 행렬 차이는 1.3e-16이고, 가까운 모드의 고유벡터가 이를 키웁니다(사후: 이전 엔진도 부재 순서를 바꾸면 1.8e-13 움직임). 변경할 때 커밋 4e0991443의 엔진과 한 번 비교했습니다. 다음: 비교는 되풀이하지 않고, `tests/galerkin/test_frame3d_assembly_speed.py`가 조립한 모든 행렬을 부재별 합과(1e-14), 희소 격자의 절점 평형을 확인합니다 |
| E2 | 보에 선하중이 있는 16 × 16칸, 10층 공간 격자(부재 8,330개)의 시간, 스레드 하나(빨라진 조립 전: 정적 30.2 s, 모드 여섯 개 31.9 s) | 정적은 **등록, 미충족**: 여덟 번의 중앙값 5.1 s, 4.1–6.0 s(기준 5 s). 모드 여섯 개는 중앙값 9.1 s, 8.1–10.9 s(기준 10 s). 정적 시간의 절반쯤이 희소 분해입니다. 다음: 컴파일된 직접 해석기 연구 결과를 본 뒤 분해를 다시 봅니다 |
| F1, F2 | Timoshenko 진동수 L/h = 5, 양단 핀(정확한 2차식)과 외팔(Huang 방정식): 요소 64·128개 사이 차수와 Richardson 값 | 차수 2.001–2.002, Richardson ≤ 4.9e-8(기준 1e-5) |
| F3 | 외팔 막대의 축·비틀림 모드를 요소 32개에서 이산 분산 (ω h/c)² = 6(1 − cos kh)/(2 + cos kh)와 비교, 그리고 차수 | ≤ 1e-10, 차수 [1.9, 2.1] 안 |
| B1 | Euler 좌굴 L/h = 5000, 요소 64개, 네 끝 조건 | ≤ 2.7e-7(기준 1e-6) |
| B2 | Engesser 좌굴(refsol) L/h = 5, 요소 64·128개 사이 차수와 Richardson | 차수 2.000, Richardson ≤ 1.0e-8(기준 1e-5) |
| B3 | 얇은 플랜지 I 기둥의 순수 비틀림 좌굴 P = G J A/Ip, 요소 4·32개; 휨 모드가 먼저인 관 | ≤ 1e-10; torsion_energy_fraction ≥ 0.999, ≤ 1e-3 |
| B3, 사후 | 그 I 기둥, 요소 16개: 처음 15개 계수는 중복된 비틀림 계수; 가장 낮은 굽힘 하중은 항이 있으면 모드 16, `torsional_buckling=False`면 모드 1 | 1e-10까지 같음; torsion_energy_fraction ≤ 1e-3; Engesser(강축)와 1.5e-3 안 |
| C1 | 직사각형 J를 Timoshenko와 Goodier의 β(b/h = 1, 2, 4, 10)와 비교; 원과 관 | 인쇄 자릿수; ≤ 1e-14 |
| X1 | 가는 외팔보(L/h = 20)를 `galerkin.elasticity3d` P2 고체(40 × 2 × 2, 80 × 4 × 4)와 비교 | 보가 세밀한 고체보다 0.40 % 큼(기준 1 %); 고체 변화 0.15 % |
| T1 | 트러스 부재와 온도를 뺀 S5 골조를 저장한 PyNite 3.3.0 값과 비교(Euler–Bernoulli 부재; 여기서 κ = 1e9) | 변위, 회전, 부재 끝단력 ≤ 1e-8 |
| X | 집중 힘·모멘트, 부분 선형 하중(전역·국소 축), 지지 스프링이 있는 골조 셋을 저장한 PyNite 3.3.0 값과 비교(`tests/galerkin/test_crosscheck_pynite_frame3d_loads.py`) | 변위, 회전, 부재 끝단력 ≤ 1e-9 |

**부재 안의 하중과 스프링**(`tests/galerkin/test_frame3d_loads.py`), 따로 적지 않으면 부재 하나:
- 외팔보와 단순 지지 보의 집중 힘을 하중 위치와 부재를 따라 P a²(3L − a)/6EI + P a/κGA, P a²b²/3EIL + P a b/κGA L과
  비교(≤ 1e-10). a에 계산점이 없을 때 최대 응력 (P a b/L) c/I(≤ 1e-12). 집중 모멘트, 축·비틀림 집중 하중, 집중 하중 위의 계산점;
- 삼각형 하중의 최대 모멘트 w₀L²/9√3과 그 위치 L/√3(≤ 1e-12), 외팔보의 삼각형 하중, 부분 하중, 같은 위치·겹치는 하중,
  하중 위치에서 나눈 부재(힌지가 있을 때와 없을 때)(≤ 1e-10);
- 뿌리 회전 스프링 PL³/3EI + PL/κGA + PL²/k, 스프링 둘 위의 보(≤ 1e-10). 0인 스프링은 스프링이 없을 때와 비트 단위로 같음.
  고정 극한으로 1차 수렴(부재 강성의 1e7배에서 1e8배로 가면 오차가 1/10). 밑단 회전 스프링 위의 기둥과 한 끝이 스프링인 보를
  부재 32개에서 특성 방정식과 비교(≤ 1e-5). 길이 1e-5~1e3 m에서 스프링만으로 지지한 골조(≤ 1e-9);
- 가운데 높이에 축 집중 하중이 있는 기둥을 두 구간 좌굴 행렬식과 비교(≤ 1e-5);
- 모든 하중과 스프링이 있는 공간 골조의 평형(≤ 1e-10).

**메시별 진동수 오차**(진동수의 상대 오차, L/h = 5, 직사각형 0.1 × 0.2 m의 약축 굽힘). 오차는 요소 길이의
제곱으로 줄어듭니다: 1e-4를 얻으려면 반파마다 요소가 30개쯤 필요합니다.

| 요소 수 | 양단 핀 모드 1, 2, 3 | 외팔 모드 1, 2, 3 |
|---|---|---|
| 16 | 4.0e-5, 5.8e-4, 2.5e-3 | 5.2e-6, 1.8e-4, 1.2e-3 |
| 32 | 9.8e-6, 1.4e-4, 6.2e-4 | 1.3e-6, 4.5e-5, 3.1e-4 |
| 64 | 2.4e-6, 3.5e-5, 1.5e-4 | 3.2e-7, 1.1e-5, 7.6e-5 |
| 128 | 6.1e-7, 8.8e-6, 3.9e-5 | 7.9e-8, 2.8e-6, 1.9e-5 |

뭉툭한 기둥(L/h = 5)의 좌굴 하중도 2차로 수렴합니다: 양단 고정은 4e-5를 얻는 데 요소 128개가 필요합니다.

다루지 않는 것:
- 뒤틀림 비틀림과 바이모멘트;
- 비대칭·비주축 단면과 전단 중심 편심;
- 테이퍼·곡선 부재와 강체 끝단 오프셋;
- 점 질량과 Winkler 기초, 기울어진 축의 스프링, 인장 전용·간극 스프링;
- 비선형 해석, 횡-비틀림 좌굴, 과도 동역학;
- 전단 응력;
- Studio([골조 문서](../simcase/frame3d.md)는 Studio 없이 돕니다).

macOS와 Windows는 여기서가 아니라 CI가 확인합니다.
