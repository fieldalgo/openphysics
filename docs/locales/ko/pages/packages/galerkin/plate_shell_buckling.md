# 판과 쉘의 선형 좌굴

[English](../../../../../packages/galerkin/plate_shell_buckling.md) | **한국어**

`galerkin.plate_shell_buckling`은 막 초기 응력 아래에서 판, 적층판, 쉘이 좌굴하는 가장 낮은 하중계수를 구합니다. 주어진 하중에
계수를 곱하면 선형화한 강성이 특이해집니다.

**이 값은 완전한 모양의 분기 하중입니다. 결함 민감도는 풀지 않습니다.** 실제 쉘은 선형 좌굴 하중보다 훨씬 낮은 하중에서 무너질 수
있고, 축 압축 원통이 가장 잘 알려진 예입니다. 여기서 나온 계수를 허용 하중으로 쓰지 마십시오. 설계 기준이 정한 감소를
적용하거나, 결함을 넣은 비선형 해석을 하십시오.

| 함수 | 초기 응력 |
|---|---|
| `solve_plate_buckling`, `solve_laminated_plate_buckling` | `membrane_force_per_width` |
| `solve_shell_buckling`, `solve_laminated_shell_buckling` | `membrane_force_per_width`, 또는 하중의 정적 해 |

```python
import numpy as np
from galerkin.mesh import parametric_shell_mesh, rectangle_mesh
from galerkin.plate_shell_buckling import solve_plate_buckling, solve_shell_buckling

plate = solve_plate_buckling(rectangle_mesh(0.3, 0.1, 48, 16), youngs_modulus=70e9, poisson_ratio=0.33, thickness=1e-3,
                             membrane_force_per_width=(-1.0, 0.0, 0.0),
                             supports=dict.fromkeys(("left", "right", "bottom", "top"), "simply_supported"))
plate.load_factor[0]                  # 임계 압축력, N/m

ends = {"right": ("ux", "ry", "rz"), "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")}
mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                             u_range=(0.0, 1.0), v_range=(0.0, np.pi / 2), nx=16, ny=16)
shell = solve_shell_buckling(mesh, youngs_modulus=200e9, poisson_ratio=0.3, thickness=0.05,
                             line_force_density={"left": (1.0e6, 0.0, 0.0)},          # 끝을 따라 N/m
                             held={"left": ("uy", "uz", "rx"), **ends},               # 좌굴할 때
                             prestress_held={"left": (), **ends})                     # 하중을 걸 때
shell.load_factor[0]                  # 1 MN/m에 곱하는 값
```

## 입력

단면, 재료, 지지는 [정적 해석기](shell.md)와 같습니다.

| 키워드 | 뜻 |
|---|---|
| `membrane_force_per_width` | N/m, 인장이 양수. 판: [N_xx, N_yy, N_xy] 또는 `callable(points) -> (Q, 3)`. 쉘: 전체 좌표의 대칭 (3, 3) 텐서 또는 `callable(points) -> (Q, 3, 3)`이며 facet마다 투영합니다. 평형은 검사하지 않습니다 |
| `gauge_pressure`, `traction`, `force` | 쉘: `solve_shell`과 같음 |
| `line_force_density` | 쉘: `{태그: (3,) N/m 또는 callable(points) -> (Q, 3)}`, 태그한 변을 따라 분포한 힘 |
| `pressure_load` | `gauge_pressure`를 주면 반드시 `"fixed_direction"`(아래) |
| `held`, `held_vertices` | 쉘: 좌굴할 때의 지지 |
| `prestress_held`, `prestress_held_vertices` | 쉘: 정적 해의 지지. 기본값은 위와 같음. 좌굴 지지가 초기 응력을 막을 때 줍니다 |
| `mode_count` | 기본값 1 |

**압력은 방향이 고정됩니다.** 실제 압력은 쉘이 좌굴할 때 면을 따라 돕니다. 그 부분은 모형에 없고, 빼면 안전하지 않은 쪽으로
틀립니다. 외압을 받는 긴 원통이나 고리는 압력이 면을 따라 돌면 3EI/R³, 돌지 않으면 4EI/R³에서 좌굴하므로 여기서 나온 계수가 실제의
4/3배일 수 있습니다. 모르고 지나치지 않도록 `pressure_load="fixed_direction"` 없이 `gauge_pressure`를 주면 거부하고, 결과에도
그 선택을 남깁니다. 따라 도는 압력의 강성은 다음 단계 후보입니다. 부호는 [쉘](shell.md#입력)처럼 facet 법선을 따릅니다.

## 결과

`load_factor`: 양의 계수, 오름차순. `reversed_load_factor`: 하중을 뒤집었을 때 같거나 더 일찍 좌굴하면(크기가 첫 양의 계수 이하인
음의 계수) 그 음의 계수, 아니면 nan. 전단이나 섞인 하중에서는 이 값을 확인하십시오. `buckling_displacement`(mode, N + E, 3)는 가장
큰 성분이 +1이고, `buckling_rotation`은 같은 배율(1/m)입니다. `membrane_force_per_width`(T, 3)는 삼각형마다 평균한 초기
응력(쉘은 facet의 `frame`), 그리고 `edges`, `relative_residual`, 쉘에는 `pressure_load`가 있습니다.

## 방법

정적 강성 K와, ½∫N₀ : (∇v ⊗ ∇v)에서 얻은 K_σ로 (K + λ K_σ) x = 0을 풉니다. v는 미지수에 있는 모든 변위 성분입니다. 쉘은 세 성분
모두라 면이 자기 평면 안에서 도는 것도 셉니다. 면내 변위를 풀지 않는 판은 처짐만 셉니다. 하중에서 얻는 N₀는 정적 해석기의
것이고, 삼각형마다 일곱 점에서 A ε − B κ입니다. 회전 β는 K_σ에 들어가지 않고(크기 (h/파장)²의 항), 초기 응력의 모멘트와 전단력도
들어가지 않습니다. 굽힘이 지배하는 초기 응력은 이 모형 밖입니다.

θ = 1/λ로 두고, 먼저 −K_σ x = θ K x의 가장 큰 |θ|를 짧게 구합니다. 압축받는 쉘의 계수들은 서로 몰려 있고 메시가 고울수록 더
그래서, 이 계산이 멈춰 서면 가장 낮은 계수 바로 옆으로 옮겨 풉니다(이동·역행렬). **어느 쪽이든 계수의 수를 셉니다:** K + λK_σ의
음의 피벗 수는 0과 λ 사이의 계수 수와 같으며, 돌려주는 마지막 계수 바로 위에서 센 수가 맞아야 합니다. 뒤집은 하중의 계수도 같은
방법으로 셉니다. 수를 확인할 수 없으면 하중 0에서 시작해 점점 큰 묶음(256개까지)으로 구하고, 묶음의 가장 작은 |θ|보다 큰 양의
θ를 받아들입니다. 어디에도 압축이 없는 초기 응력은 바로 거부합니다. 모형의 크기를 맞추는 방법은 [고유진동수](plate_shell_modes.md#방법)와
같습니다.

## 속도

발표된 긴 원통(R = 2.54 m, L = 20.32 m, t = 6.35 mm, 축 압축, 1/8 모형, 모드 하나)의 시간입니다. 스레드 하나로 쟀습니다. 2026-12-23
전에는 하중 0에서만 찾았고, 분해의 채움이 다섯에서 여섯 배 많았습니다.

| 삼각형 | 미지수 | 전 | 지금 | 풀기 횟수 전 → 지금 |
|---|---|---|---|---|
| 1,312 | 13,735 | 8.4 s | 4 s | 311 → 172 |
| 5,184 | 54,351 | 84 s, 1.9 GB | 19 s | 619 → 173 |
| 20,864 | 218,909 | 약 29분, 9.2 GB 이상 | 2분 41초, 4.3 GB | 세지 않음 |

판처럼 계수들이 떨어져 있으면 덜 빨라집니다. 시험에서 가장 긴 판은 16초에서 19초로 늘었는데, 수를 세려고 한 번 더 분해하기
때문입니다. 고유진동수도 같은 순서로 분해합니다. 쉘 삼각형 8,192개인 패널의 모드 셋이 67초, 2.0 GB에서 26초, 1.3 GB로 줄었습니다.

답은 마지막 자리가 바뀌었습니다. 모든 시험에서 하중 계수는 7.4e-10, 진동수는 4.3e-10, 떨어져 있는 모드의 형상은 2.6e-7 안에서
같습니다(부호는 빼고). 가장 큰 값이 양쪽 부호로 나오는 모드는 부호가 뒤집혀 나올 수 있습니다.

## 검증

[고유진동수](plate_shell_modes.md#검증)와 같습니다. 기준은 제품의 첫 실행 전에 정했고, *본 것*은 시제품으로 값을 본 행입니다. "등록,
미충족"은 보고만 하고 단언하지 않으며, "사후"는 첫 결과 뒤의 것입니다. ν = 0.3, k = 5/6. Navier와 Ritz 해는 같은 저자의
것입니다(원통 식은 독립 검토에서 다시 유도). 시험(등록한 메시는
`OPENPHYSICS_PLATE_SHELL_FULL=1`): `tests/galerkin/test_plate_shell_buckling.py`, 표:
`studies/plate_shell_buckling.py`. "고전값"은 폭당 E h²/(R √(3(1 − ν²)))입니다.

**CI는 등록한 메시를 돌리지 않고** 성긴 기본 시험만 돌립니다. 직접 돌리는 명령입니다(코어 하나로 약 4분, 2026-12-23에
Linux에서 직접 돌려 모두 통과):

```bash
OPENPHYSICS_PLATE_SHELL_FULL=1 python -m pytest -q tests/galerkin/test_plate_shell_buckling.py
```

| 경우 | 기준값 | 기준 | 결과 |
|---|---|---|---|
| B1(본 것) 정사각 판, 단순지지, x 압축, h/a = 0.2–0.001, n = 16, 32, 64 | Mindlin Navier 해 | n = 64에서 1e-3, 차수 ≥ 1.8 | 충족: ≤ 5.7e-4, 차수 1.99 |
| B2 판 a/b = 3, h/b = 0.02, N_y/N_x = 0과 0.5, 폭에 64칸 | 전단을 보정한 Bryan 하중(`refsol.buckling`) | 2e-3, 반파수 같음 | 충족: ≤ 6e-4, (3, 1)과 (1, 1) |
| B3(본 것) 정사각 판 전단, 단순지지와 고정, h/a = 0.1, 0.01 | Legendre Ritz 해 | n = 64에서 8e-3, 차수 ≥ 1.8 | 충족: ≤ 5.9e-3, 차수 1.92–1.98 |
| B3 전단의 두 부호 | 서로 | 1e-9 | **등록, 미충족: n = 16에서 0.12–0.15.** `rectangle_mesh`의 대각선이 한 방향이라 둘은 서로 다른 이산 문제입니다(n = 64에서 0.9 %). 사후, 대각선을 번갈아 두면: 2e-12 |
| B4(본 것) 원통의 1/8, L/R = 2, 축 압축, h/R = 0.05(32 × 32)와 0.01(48 × 48) | 이 모형이 담는 모드의 가장 낮은 Navier 계수: 고전값의 0.930과 0.970 | 1e-2 | 충족: −5e-3과 −4e-3, 둘 다 기준값과 같은 모드. h/R = 0.01에서 32 × 32는 다른 모드에서 −2.3 %였습니다 |
| B5 같음, L/R = 1, h/R = 0.02, 끝에 하중 | 같음 | 32 × 32에서 3e-2, N₀가 균일값에서 1e-10 이내 | 충족: −5.4e-3, 5e-13. 계산된 가장 낮은 모드는 (3, 6)이고 기준값의 모드는 그보다 1.2 % 낮은 (1, 6)입니다 |
| B6 고리(본 것)와 원통, L/R = 2, h/R = 0.02, 둘레 압축 | 4EI/R³, Navier 계수 | n = 32에서 2e-3, 2e-2 | 충족: 1.2e-4, 1.5e-3. 고리의 첫 실행은 압력 부호가 틀려 판정할 값이 없었습니다 |
| B7 [0/90/90/0] 판, h/a = 0.1, n = 64 | FSDT Navier 해 | 3e-3, 차수 ≥ 1.8 | 충족: 2.6e-3, 차수 1.97 |
| B7 같음, h/a = 0.01 | 같음 | 같음 | **등록, 미충족: 4.2e-3**, 차수 1.93. 사후: n = 128에서 1e-3이므로 원인은 메시입니다 |
| B8 스스로 평형인 초기 응력에서 강체 회전 | K_σ r = 0 | 1e-10 | **등록, 미충족: 5e-4**, 비대칭 적층이라 초기 응력에 횡전단력 Q₀가 있고 그 항은 K_σ에 없습니다(독립 검토의 유도: 남는 값이 Q₀ 항과 1.8 % 안에서 같고, 세분해도 없어지지 않음). 사후, Q₀ 없는 평면 판: n = 8, 16, 32에서 7e-5, 5e-6, 3e-7이고 drilling 벌칙에 비례합니다(1e-6배에서 8e-11). 정적 해가 N₀를 그 벌칙과 함께 평형시키기 때문입니다 |
| B9 온 원통, L/R = 2, h/R = 0.05, 24 × 96, 축 이동을 가운데 고리에서 잡음 | 모든 모드의 가장 낮은 Navier 계수: 고전값의 0.841, 모드 (1, 3) | 1e-2, 1/8 모형보다 낮음 | 충족: −4e-3, 모드 (1, 3), 한 쌍 |
| N2 B4, 16 × 16에서 일곱 번째 아래의 계수 개수 | K + λK_σ의 관성 | 6 | 충족: 몰린 값에서 빠진 것이 없습니다 |
| N3 뒤집은 하중: N = (−1, 4, 0), (1, −4, 0), 전단, 압축 | 뒤집은 문제의 풀이 | 더 늦지 않으면 알림 | 충족 |
| P1 필수 진술 없이 준 압력 | 거부 | 거부 | 충족 |
| U1 길이 1e-9–1e3 m, E = 1 Pa와 200 GPa | 1 m, 1 Pa | 1e-9 | 충족 |

## 한계

- **결함도, 좌굴 뒤의 경로도 없습니다**(쉘은 [하중 경로](shell_path.md)). 소성과 좌굴 전의 큰 처짐도 없습니다.
- **대칭 모형은 좌굴 하중을 높게 줄 수 있습니다.** 대칭을 깨는 모드를 빠뜨리기 때문입니다. 위 1/8 원통은 h/R = 0.05에서 고전값의
  0.930인데 온 원통은 0.841입니다. 온 구조를 풀거나, 대칭·반대칭 지지의 모든 조합을 푸십시오.
- 압축 원통의 계수들은 서로 가깝습니다(h/R = 0.01에서 여섯이 3 % 안). 그래서 계산한 모드 형상이 섞이고, 가장 낮은 모드가 메시에 따라
  바뀔 수 있습니다. 형상이 아니라 계수로 판단하고 세분하십시오. [메시 안내](plate_shell_modes.md#메시-고르기)가 여기에도 맞습니다. 성긴
  메시에서 압축 원통의 계수는 너무 낮게 나왔습니다(h/R = 0.01, 16 × 16에서 −9 %).
- B9에서는 축 이동을 가운데 고리에서 잡습니다. 그러면 반파수가 짝수인 모드가 바뀌거나 빠집니다. 가장 낮은 모드는 반파가 하나라 그곳에서
  움직이지 않고, 짝수 가운데 가장 낮은 것은 더 높으며(고전값의 0.896), 잡으면 올라가기만 합니다.
- **전단에는 대각선을 번갈아 둔 메시를 쓰십시오.** `rectangle_mesh`는 대각선이 한 방향이라 전단의 한쪽 부호에
  유리합니다(두 부호의 차가 n = 16에서 12–15 %, n = 64에서 0.7–0.9 %). `parametric_shell_mesh`는 대각선을 번갈아
  두므로, 평면으로 만들면 판 메시가 됩니다:

  ```python
  import numpy as np
  from galerkin.mesh import Mesh, parametric_shell_mesh

  flat = parametric_shell_mesh(lambda p: np.column_stack([p, np.zeros(len(p))]),
                               u_range=(0.0, 0.3), v_range=(0.0, 0.1), nx=48, ny=16)
  mesh = Mesh(flat.nodes[:, :2], flat.triangles, {}, flat.boundary_edges)   # tags left, right, bottom, top
  ```
- 하중은 방향이 고정됩니다(위). 열 초기 응력은 없습니다. 온도장은 먼저 막력으로 바꿔야 합니다.
- 이어진 부분마다 모든 강체 운동을 막아야 합니다.
- 미분은 없습니다. JAX와 PyTorch 값은 거부합니다.
