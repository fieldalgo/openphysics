# 큰 처짐의 쉘, 좌굴을 지나서(`mechanics.shell_large_displacement3d`)

[English](../../../../../packages/simcase/shell_large_displacement3d.md) | **한국어**

[문서 홈](../../index.md)

이 문서 유형은 하중이 커지는 동안 쉘을 따라갑니다. 크게 휘고, 좌굴하고, 뛰어넘은(snap-through) 뒤에도 따라갑니다.
[`mechanics.shell3d`](mechanics_shell.md)의 문서를 받아 Python 없이 [`galerkin.shell_path`](../galerkin/shell_path.md)로 풉니다.
`simcase.run`, 명령줄, [Studio](workspace.md#크게-처지는-셸)가 실행합니다. `run(doc, on_event=콜백)`은
상태가 수렴할 때마다 알리며, 콜백이 문자열을 돌려주면 경로가 거기서 끝납니다. [대변위 골조](overview.md)와 같습니다.

## 작은 처짐에서 큰 처짐으로

`mechanics.shell3d`는 쉘의 모양이 거의 바뀌지 않을 때 맞습니다. 그렇지 않으면 실행이 알리고(`W-SMALL-STRAIN`,
`W-DEFLECTION-LARGE`) 이 유형의 이름을 댑니다. 옮기는 방법:

1. `type`을 `"mechanics.shell_large_displacement3d"`로 바꿉니다.
2. `gauge_pressure`가 있으면 `"pressure_load": "fixed_direction"`을 더합니다.
3. `failure`, `ply_discount` 해석, 강도, `results.mesh_check`가 있으면 지웁니다.

`mechanics.plate2d`는 `{"type": "plane"}` 표면과 고정한 변으로 씁니다.

## 문서

```json
{
  "openphysics": "0.3",
  "name": "Snap-through of a hinged cylindrical roof",
  "geometry": {"length_unit": "mm", "depth": null, "domain": {"xmin": 0, "xmax": 254, "ymin": 0, "ymax": 254}},
  "materials": {},
  "mesh": {"subdivision_count": [12, 12]},
  "physics": {
    "roof": {
      "type": "mechanics.shell_large_displacement3d",
      "surface": {"type": "cylinder", "radius": "2540 mm"},
      "youngs_modulus": "3.10275 GPa", "poisson_ratio": 0.3, "thickness": "6.35 mm",
      "held": {"left": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"], "top": ["ux", "uy", "uz", "ry", "rz"]},
      "point_forces": [{"position": ["0 mm", "0 mm", "2540 mm"], "force": ["0 N", "0 N", "-375 N"]}],
      "path": {"control": "arc_length", "arc_length": {"initial_load_factor": 0.1, "stop_load_factor": 1}}
    }
  }
}
```

`accept`를 뺀 `examples/simcase/shell_roof_snap_through.json`입니다. 곧은 변을 힌지로 받친 얕은 지붕의 4분의 1이고, 가운데를 1500 N으로
누릅니다. 지붕은 그 0.377배까지 견디다가 뛰어넘고, 뒤집힌 채로 하중 전체를 견딥니다. 실행은 12초 걸립니다.

> **4분의 1 모델은 대칭이 아닌 모양을 숨깁니다.** 지붕 전체는 약 516 N에서 한쪽으로 기웁니다. 4분의 1이 뛰어넘는 570 N보다
> 먼저입니다. 구조가 견디는 하중을 찾으려면 전체를 모델링하십시오.

| 키 | 뜻 |
|---|---|
| `failure`를 뺀 `mechanics.shell3d`의 모든 키 | [그 문서](mechanics_shell.md)와 같음: 표면, 단면이나 층, `held`, 하중, 온도 |
| `path` | 하중을 따라가는 방법. 없으면 호장법으로 전체 하중까지 |
| `pressure_load` | `"fixed_direction"`. `gauge_pressure`가 있으면 필요함: 압력은 표면과 함께 돌지 않음 |
| `imperfection` | 표면에서 조금 벗어난 모양, 아래 |

**커지는 것.** 하중 계수 λ가 하중에 곱해지거나, 0이 아닌 `held` 값에 곱해집니다. 둘 다는 아닙니다. λ = 1이 문서에 적은 값입니다.
온도는 λ가 시작하기 전에 모두 작용합니다.

**`path`**는 [대변위 골조](frame_large_displacement3d.md)와 같은 말을 씁니다.

| 키 | 뜻 |
|---|---|
| `control` | `"arc_length"`는 극한점을 지남. `"load"`는 적은 계수에서 풀며 극한점을 지나지 못함 |
| `load_factors` | `"load"`일 때 0보다 크고 커지는 목록. 여러 개를 주십시오. `held` 값으로 움직일 때, 힘이 한 단계 안에서 줄었다가 되돌아오면 알리지 못합니다 |
| `arc_length.initial_load_factor` | 첫 단계(없으면 0.05) |
| `arc_length.maximum` | 가장 긴 단계, 길이: 변위의 제곱평균제곱근(없으면 두께, 쉘 크기의 1/200이 더 크면 그 값) |
| `arc_length.max_steps` | 없으면 200 |
| `arc_length.stop_load_factor` | 없으면 1. `stop_displacement`를 주면 이 멈춤은 없음 |
| `arc_length.stop_displacement` | `{"position": [x, y, z], "component": "ux" \| "uy" \| "uz", "value": 길이}`. 위치는 결함이 없는 쉘의 격자 꼭짓점이며 쉘 크기의 1e-9 안에서 맞아야 함 |

골조의 `initial`, `minimum`, `desired_iterations`, `critical_points`는 이름으로 거부합니다.

**`imperfection`**: `{"amplitude": 길이, "half_waves": {"x": m, "y": n}}`. 완전히 평평한 패널은 좌굴 하중을 지나도 평평하게 남습니다. 실제
패널은 완전하지 않습니다. 하중이 없는 꼭짓점을 표면의 법선 방향으로 다음만큼 옮깁니다.

amplitude · sin(m π (x − xmin)/Lx) · sin(n π (y − ymin)/Ly).

뺀 방향으로는 일정합니다. 예상하는 모양의 반파 개수를 고르고, 거의 완전한 쉘이면 진폭을 두께의 100분의 1로 하십시오. 굽은 표면에서는
부호에 따라 결과가 다릅니다. 반파마다 칸이 4개 이상 있어야 하고, 닫힌 표면에서는 n이 짝수여야 합니다. 대칭 변이 있는 모델에서는 온전한
반파가 그 변에 꺾임을 만들므로, 이 키는 패널 전체의 모델에 쓰십시오.

## 결과

`fields.npz`(`shell3d-path-v1`)에는 상태 S마다 한 줄이 있습니다. 첫 줄은 하중이 없는 쉘입니다.

| 배열 | 모양 | 뜻 |
|---|---|---|
| `load_factor` | (S,) | λ |
| `displacement`, `rotation` | (S, N + E, 3) | m, rad: 꼭짓점, 그다음 `edges`의 가운데 점 |
| `maximum_displacement`, `strain_energy` | (S,) | m, 꼭짓점 가운데 가장 큰 값; J |
| `prescribed_value_work` | (S,) | J, 커지는 `held` 값이 있을 때만: 그 값을 움직이는 데 λ 1당 드는 일 |
| `prescribed_value_stiffness` | (S,) | J, 그 기울기: 힘이 줄어드는 곳에서 음수 |
| `support_force`, `support_moment` | (S, K, 3) | N; 원점에 대한 N m: 변의 순서는 요약의 `support_names` |
| `membrane_force_per_width`, `moment_per_width`, `shear_force_per_width` | (S, T, 3 또는 2) | 삼각형마다 함께 돈 좌표계에서 |
| `negative_eigenvalue_count` | (S,) | 안정한 상태에서 0 |
| `critical_point_after_step`, `critical_point_kind` | (C,) | 각 점 앞의 상태; `"limit"`, `"bifurcation"`, `"both"`, 주어진 하중 계수에서는 `"limit or bifurcation"` |
| `largest_strain`, `largest_facet_rotation` | (S,) | 이론을 얼마나 멀리 쓰고 있는지. 변형률은 삼각형의 가운데에서 읽으므로 [붙잡은 변 옆에서는 작게 나옵니다](#가장-큰-변형률이-빠뜨리는-것) |

#### 가장 큰 변형률이 빠뜨리는 것

가장 큰 변형률은 삼각형 가운데의 값입니다. 붙잡은 변에서 칸의 3분의 1만큼 떨어진 곳이며, 변에서는 더 큽니다. 한 변이 16칸까지인 무작위 패널 70개를 변 쪽으로 촘촘한 격자와 견주니, 참값은 `largest_strain`의 1.5배(중앙값)이고
열 가운데 여덟은 1.1–2.5배였습니다. 모서리에서는 끝이 없을 때가 많습니다. 그래서 2 %를 넘으면 나는 `W-SMALL-STRAIN`이 늦게 날 수 있습니다. 이 종류는 응력을 주지 않습니다. `moment_per_width`와 `membrane_force_per_width`로 구한
응력도 붙잡은 변 옆에서 같은 까닭으로 작게 나옵니다. 처짐이 작으면 `mechanics.shell3d`가 [변의 응력을 말합니다](mechanics_shell.md#변과-모서리의-응력).

요약이 말하는 것:

- **`highest_stable_load_factor`**: 처음 불안정한 상태와 `unsure_steps`의 첫 걸음보다 앞선 안정한 상태들의 가장 큰
  λ입니다. 그 걸음 뒤에서는 쉘이 뛰어넘었을 수 있습니다. 단계 길이에 따라 달라지는 아래쪽 값입니다. 경로가
  불안정한 상태를 만나지 않았으면 경로가 간 데까지일 뿐이며, 노트가 그렇게 말합니다.
- **`critical_points`**: `kind`, `after_step`, `bracket.load_factor`(점을 사이에 둔 두 상태의 λ), 앞뒤의 `negative_eigenvalue_counts`. 골조와
  달리 점 자체의 `load_factor`는 없습니다. 이 엔진은 점의 위치를 정하지 않으며 `refined`는 false입니다.
- **`stable_while`**: "the loads act"(하중이 작용하는 동안) 또는 "the values are held"(값을 붙들고 있는 동안). 움직인 지지가 붙들고 있는
  쉘은, 힘으로 밀면 벌써 뛰어넘었을 곳에서도 안정할 수 있습니다.
- **`force_past_peak`**: `held` 값으로 움직일 때, 미는 힘이 줄어들기 전 가장 큰 곳: 그 앞뒤의 두 상태와, 힘이 가장 큰 상태의 지지 힘.
- `load_above_limit`, `bifurcation_below_full_load`, `end_state`, `stopped`, `temperature_critical_points`, `unsure_steps`, `came_back`, 마지막 상태의
  지지 힘, 영어와 한국어 `notes`, 엔진의 경고 원문.

| 코드 | 뜻 |
|---|---|
| `W-LOAD-ABOVE-LIMIT` | 쉘이 주어진 하중을 견디지 못함: 그 아래에서 뛰어넘음 |
| `W-BIFURCATION-BELOW-LOAD` | 그린 모양이 하중 아래에서 좌굴함. 메시지가 더할 `imperfection`을 알려 줌 |
| `W-FORCE-PAST-PEAK` | `held` 값을 움직이는 힘이 커졌다가 줄어듦: 힘으로 밀면 쉘이 그곳에서 뛰어넘음 |
| `W-CRITICAL-POINT-PASSED` | 주어진 두 하중 계수 사이나 전체 하중을 넘은 곳의 극한점 또는 분기점 |
| `W-PATH-JUMP` | 주어진 하중 계수로 가는 길에 경로가 다른 모양으로 건너뛰었을 수 있음 |
| `W-PATH-BRANCH-UNSURE` | 호장법 단계가 가지를 바꾸었을 수 있거나, 경로가 떠난 상태로 돌아옴 |
| `W-PATH-END-UNSTABLE` | 실제 쉘은 마지막 상태에 머물지 않음 |
| `W-UNSTABLE-BEFORE-LOAD` | 온도만으로 쉘이 좌굴함 |
| `W-SMALL-STRAIN` | 가장 큰 변형률이 2 %를 넘음 |
| `W-FACET-ROTATION` | 한 점이 자기 삼각형에 대해 0.1 rad보다 많이 돎: 그곳의 메시를 촘촘하게 |
| `W-ENGINE` | 그 밖의 엔진 경고, 원문 그대로 |
| `E-PATH-STOPPED` | 단계를 다 썼거나 한 단계가 실패함. 그때까지의 상태는 남고(`error.partial`), `simcase run`은 이를 저장한 뒤 2로 끝남 |

## 한계

- 하중은 방향을 유지하고 변형 전 면적에 작용합니다. 표면을 따라 도는 압력, 변을 따라 주는 하중, 점 지지, 온도만으로 가는 경로는 이 유형에
  없습니다.
- 재료는 탄성으로 남습니다. 층 파손도 항복도 없습니다.
- 다른 가지로 옮겨 가는 기능은 없습니다. `imperfection`이나 작은 옆 하중이 경로를 그리로 이끕니다.
- 변형률은 작아야 하고(2 %), 어느 점도 3 rad 이상 돌 수 없습니다.
- 길이보다 폭이 훨씬 넓은 평평한 칸은 정확도를 떨어뜨립니다. 폭이 길이의 3배인 32 × 1 칸으로 나눈 좁은 기둥은 하중이 약 1 % 낮게 나옵니다.
- 삼각형은 20,000개까지입니다. 코어 하나에서 상태 하나에 삼각형 512개는 0.9초, 2,048개는 5초, 8,192개는 29초(2.3 GB), 20,000개는
  95초(6.2 GB) 걸렸습니다. 경로에는 상태가 10~100개쯤 있습니다. 삼각형이 2,000개 이상이면 `simcase summary`가 추정값을 보여 줍니다.

## 검증

판정 실행 전에 등록했고, 검토 뒤 한 번 고쳤습니다. 시험: `tests/simcase/test_mechanics_shell_path.py`. Linux x86_64, 스레드 하나, OpenBLAS의
Haswell과 SkylakeX 커널.

| 관문 | 확인 | 기준 | 측정 |
|---|---|---|---|
| D1 | 문서 넷(평면, 원통, 구면; 등방, 적층; 힘, 압력, 표면력, `held` 값, 온도; 두 제어)을 시험에 따로 적은 입력으로 부른 엔진과 비교 | 모든 배열과 경고가 비트까지 같음 | 같음 |
| D2 | 위의 지붕을 COMSOL 6.4 튜토리얼이 인용한 Sze, Liu, Lo(2004)의 여덟 점과 비교 | 가장 큰 값의 2 % | 1.32 %(8 × 8 칸: 1.91 %, 16 × 16 칸: 1.08 %) |
| D3 | 양 끝을 돌려 반원으로 만 16칸 띠 | 모멘트 1e-6; 끝 거리 1 % | 1e-12; 0.16 % |
| D4 | 길이의 1e-5만큼 불완전한 기둥을 좌굴 너머로 밀고 탄성 곡선과 비교: 끝 기울기 0.25, 0.5 rad의 하중 | 1 % | 0.006 %, 0.013 % |
| D5 | 표의 코드마다 그것을 내는 문서가 있음. 가지가 의심스러운 경우는 엔진의 대역으로 | 모두 | 모두 |
| D6 | 풀기 전의 거부, 코드와 경로까지 | 15 | 28 |
| D7 | 저장소의 `mechanics.shell3d` 예제를 모두 위의 방법으로 옮겨, 칸 수의 절반과 하중·온도의 1e-4로 `mechanics.shell3d`와 비교 | 1e-3 | 최대 2.6e-5 |
| D8 | 같은 문서를 다른 단위로 | 같은 비트 | 같음 |

D2는 4분의 1 지붕의 뛰어넘기를 확인할 뿐, 지붕 전체가 견디는 하중을 확인하지 않습니다. 역학 자체는
[엔진 문서](../galerkin/shell_path.md#검증)에서 판정합니다.
