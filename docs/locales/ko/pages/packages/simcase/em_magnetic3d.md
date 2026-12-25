# 3D 정자기와 와전류(`em.magnetostatics3d`, `em.eddy_current3d`)

[English](../../../../../packages/simcase/em_magnetic3d.md) | **한국어**

[문서 홈](../../index.md)

두 문서 형식이 `3d` 구성 요소 하나의 자기장을 최저차 Nédélec 사면체에서 풉니다.

- `em.magnetostatics3d`: 직류 포트 전류의 장,
  [`galerkin.magnetostatics3d.solve_magnetostatics_3d`](../galerkin/magnetostatics_3d.md). 선형 문서는 인덕턴스
  행렬(`inductance_matrix_3d`)도 줍니다. 재료는 선형(μr), 비선형(B-H 곡선), 선형 영구 자석 중 하나입니다.
- `em.eddy_current3d`: 주파수 하나에서의 시간 조화 장,
  [`galerkin.eddy_current3d.solve_eddy_current_3d`](../galerkin/eddy_current_3d.md). 유도 전류 밀도, 손실, 포트
  임피던스를 줍니다.

포트는 다발 솔레노이드 코일([`em.induction_heating3d`](em_induction_heating3d.md)과 같음)과, 단자 경계 두 개
사이로 구동하는 고체 도체입니다. 형상, 메시 경로, 경계 이름은 [`thermal.steady3d`](thermal_steady3d.md)의 것입니다.
Studio의 3D 보기가 두 형식을 설정하고 실행하고 보여 줍니다([Studio 3D](studio_3d.md#자기와-압전-종류)).

```json
{
  "openphysics": "0.3",
  "name": "Saturating iron rod inside a long solenoid",
  "geometry": {"version": 1, "components": {"coax": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -4, "xmax": 4, "ymin": -4, "ymax": 4, "zmin": 0, "zmax": 0.5},
    "background": {"material": null},
    "features": [
      {"id": "shell", "name": "shell", "type": "cylinder", "cx": 0, "cy": 0, "r": 3, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "winding", "name": "winding", "type": "cylinder", "cx": 0, "cy": 0, "r": 2, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "gap", "name": "gap", "type": "cylinder", "cx": 0, "cy": 0, "r": 1.5, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "rod", "name": "rod", "type": "cylinder", "cx": 0, "cy": 0, "r": 1, "zmin": 0, "zmax": 0.5, "material": "iron"}]}}},
  "materials": {
    "iron": {"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000, "saturation_flux_density": "1.5 T"}},
    "air": {}},
  "physics": {"field": {"type": "em.magnetostatics3d",
    "coils": {"solenoid": {"type": "solenoid", "center": ["0 mm", "0 mm"], "inner_radius": "1.5 mm",
                           "outer_radius": "2 mm", "zmin": "0 mm", "zmax": "0.5 mm", "turns": 1, "current": "10 A"}}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

`examples/simcase/magnetostatics_iron_rod_in_solenoid.json`입니다: 긴 솔레노이드(0.5 mm에 1회, 10 A: H0 =
2 × 10⁴ A/m) 안의 반지름 1 mm 철 막대가 약 1.44 T로 포화합니다. 와전류 예제는
`examples/simcase/eddy_current_coaxial_line.json`입니다: 같은 원통들을 동축 선로로 쓰고, 구리 내부 도체
(`conductors`, 단자 `rod.bottom` → `rod.top`)로 10 A를 흘려 바깥 벽으로 돌아오게 하며, 표피 깊이가 반지름의 절반인
주파수에서 풉니다.

```python
from simcase import Document, run
static = run(Document.load("magnetostatics_iron_rod_in_solenoid.json"))
static.magnetic_flux_density     # (T, 3) 포트 전류에서의 T
static.magnetic_field()          # (T, 3) 재료마다의 법칙에서 얻은 A/m
static.magnetic_energy           # J (비선형 문서는 static.magnetic_coenergy도)
static.flux_linkage              # (포트,) Wb
static.inductance                # (포트, 포트) H, 선형 문서; 비선형이면 None
line = run(Document.load("eddy_current_coaxial_line.json"))
line.current_density             # (T, 3) 복소 A/m^2, sigma E, exp(-i omega t)
line.magnetic_flux_density       # (T, 3) 복소 T, exp(-i omega t)
line.loss_density, line.induced_power, line.region_power
line.impedance()                 # (포트, 포트) 복소 옴, R - i omega L
line.resistance_inductance()     # (R, L)
```

시간 영역은 [3D 과도 와전류(`em.transient_eddy3d`)](em_transient_eddy3d.md). 정상 상태로 움직이는 도체는
[3D 정상 상태 움직이는 도체(`em.moving_conductor3d`)](em_moving_conductor3d.md).

## 키

| 키 | 형식 | 뜻 |
|---|---|---|
| `physics.<name>.coils` | 둘 다 | 다발 솔레노이드 `{이름: 코일}`, [`em.induction_heating3d`](em_induction_heating3d.md#코일)와 같음 |
| `physics.<name>.conductors` | 둘 다 | 고체 도체 `{이름: {"region": r, "terminals": [유입, 유출], "current": I}}`([도체](#도체)) |
| `physics.<name>.flux_walls` | 둘 다 | n × A = 0인 경계 이름; 나머지 바깥 면은 자연 조건(n × H = 0) |
| `physics.<name>.solver` | 정자기 | `"direct"`(없을 때와 같음)나 `"hx-pcg"`([큰 모델](#큰-모델)) |
| `physics.<name>.frequency` | 와전류 | Hz, > 0, 필수 |
| `physics.<name>.accept` | 와전류 | `{"W-SKIN-DEPTH": "이유"}`: [표피 깊이에 비해 큰 셀](../galerkin/wave_cells.md#표피-깊이)의 경고를 인정함. [손실을 크게 만드는 셀](../galerkin/wave_cells.md#thin-sheets)의 `W-CONDUCTOR-LOSS-MESH`도 같음. 표피 깊이 규칙이 경고하는 도체에서는 그 경고를 받아들였더라도 손실을 따로 판정하지 않습니다 |
| `materials.<m>.relative_permeability` | 둘 다 | 실수, > 0; 없으면 1. 자석에서는 반동(recoil) 투자율 |
| `materials.<m>.electrical_conductivity` | 와전류 | S/m, ≥ 0; 없으면 0 S/m. 상수만 |
| `materials.<m>.bh_model` | 정자기 | 비선형 B-H 곡선([B-H 곡선](#b-h-곡선)) |
| `materials.<m>.remanent_flux_density` | 정자기 | T 단위 [x, y, z]: 선형 영구 자석 B = μ0 μrec H + B_r |
| `mesh.element_size` | 둘 다 | 필수; 특징의 `element_size`는 그 영역을 세분(도체의 것은 표피 깊이를 풀어야 하며, 못 풀면 [`W-SKIN-DEPTH`](#도체의-메시가-표피-깊이에-비해-충분히-고운가)가 알림) |

문서는 포트를 적어도 하나(코일이나 도체 하나; 자석이 있는 정자기 문서는 없어도 됨), 모두 합쳐 8개까지 줍니다. 모든
행렬의 포트 순서는 도체들, 그다음 코일들이며 각각 문서 순서입니다. 포트는 모두 실수 전류 진폭(와전류에서는 첨두 A)으로
같은 위상으로 구동합니다.

이름으로 거부: 정자기 문서의 `frequency`; `em.magnetostatics3d`가 아닌 모든 문서(다른 물리 형식 포함)의 `bh_model`과
`remanent_flux_density`; `element_order`(선형 사면체만); `prescribed_temperature`(열 없음: 유도 가열은
`em.induction_heating3d`); 물리 항목의 전도도·투자율·`bh_model`·잔류 자속 밀도. 값으로 거부(메시 전): 포트가 없거나
8개 초과; 범위를 벗어난 코일 값(유도 가열 종류와 같음); 영역이 구성 요소의 영역이 아니거나, 단자가 서로 다른 경계
이름 두 개가 아니거나, 전류가 양수가 아닌 도체; `flux_walls` 없는 도체; `frequency` ≤ 0; 음의 전도도; ≤ 0이거나
복소수인 투자율; `relative_permeability`나 `remanent_flux_density`와 함께 쓴 `bh_model`, 알 수 없는 형식, 빠지거나
잘못 놓인 키, μi ≤ 1, B_s ≤ 0, galerkin `BHCurve`가 거부하는 표(메시지가 그 규칙을 말함); 포트가 둘 이상인 비선형
문서; 세 성분이 아닌 잔류 자속 밀도. 메시 뒤, 풀이 전: 면이 모두 자속 벽 면이 아닌 단자; 끝이 메시 모서리를 자르거나,
전류가 없거나, 전도 사면체를 지나는(와전류) 코일.

`simcase.solve_magnetic3d(document, mesh)`는 `build_thermal3d_mesh`의 메시(또는 `mesh3d_from_arrays`로 다시 읽은 그
메시)에서 풀고, `run`의 결과를 비트 그대로, 메시 시간 없이 줍니다.

## 도체

도체는 첫 단자 경계에서 둘째 단자 경계로 전류 I를 나르는 영역입니다. 두 단자 모두 자속 벽 위에 있어야 합니다(각 단자의
면이 `flux_walls`가 고르는 면에 속함): 전류는 루프를 닫는 완전 도체로 들어오고 나갑니다. `em.magnetostatics3d`에서
그 전류 밀도는 `galerkin.magnetostatics3d.conduction_current_density`의 직류 전도 전류(영역 안 균일 전도도)이고,
`em.eddy_current3d`에서는 같은 면 사이로 구동하는 galerkin `Conductor`로, 전류가 표피 효과와 근접 효과로 다시
분포합니다. `em.eddy_current3d`와 [`em.transient_eddy3d`](em_transient_eddy3d.md)에서는 금속 한 덩어리에 항목을 하나만
적으십시오. 영역은 특징 id로, 단자는 `rod.bottom`, `rod.top`(도메인의 z 평면 위에 놓인 특징 자신의 면) 같은 경계 이름으로
씁니다.

다음은 저항이 틀리던 경우라, 두 와전류 형식에서 거부합니다.

- **금속 한 덩어리를 구동하는 두 항목.** 단자가 같으면 임피던스 행렬이 없고, 다르면 한 항목의 전류가 다른 항목을 지납니다
  (십자 모양 도체의 저항이 37 % 높았습니다). 같은 전위의 여러 면은 `{"boundary": {"any": ["bar.e1", "bar.e3"]}}` 같은
  선택으로 단자 하나가 될 수 있습니다. 한 덩어리의 단자 셋 이상에 전류를 따로 주는 것은 지원하지 않습니다.
- **단자에서 맞닿은 두 도체.** 영역이 둘이어도 거부합니다. 나란히 맞닿은 구리 막대 둘은 저항이 각각 5분의 1로
  나왔습니다. 전도하지 않는 틈을 두거나 한 영역으로 만드십시오. 단자에서 떨어진 곳에서만 이어진 도체는 받습니다. 이들은
  서로 결합하며, 모든 도체의 둘째 단자가 같은 0 V입니다.
- **도체와 맞닿고 자속 벽에도 닿는, 구동하지 않는 다른 영역의 금속.** 벽이 그 금속을 0 V로 잡아 전류를 끌어갑니다. 이런 팔이
  달린 막대의 저항은 28 % 낮았습니다. 자속 벽에 닿지 않는 금속은 도체와 맞닿아도 되며, 전류의 일부를 나눠 흘립니다.

## 큰 모델

직접 풀이는 행렬을 분해하므로 메모리가 메시보다 빨리 늘어납니다. 물리 항목에 `"solver": "hx-pcg"`를 적으면
[켤레 기울기법](../galerkin/magnetostatics_3d.md#반복-풀이-hx-pcg)으로 풉니다. 10 mm 정육면체 속 솔레노이드를 한 스레드로
한 번씩 잰 값입니다.

| `mesh.element_size` | 풀이 | 전체 시간 | 최대 메모리 |
|---|---|---|---|
| 0.45 mm | 직접 | 70초 | 2.2 GiB |
| 0.45 mm | `hx-pcg` | 36초 | 0.6 GiB |
| 0.30 mm | 직접 | 메모리 부족으로 시스템이 끝냄(13 GiB 넘음) | |
| 0.30 mm | `hx-pcg` | 127초 | 1.6 GiB |

- 문서에 적을 때만 씁니다. 크기를 보고 풀이를 바꾸는 일은 없습니다.
- 자석이 없는 선형 문서만 받으며 PyAMG가 필요합니다(`pip install "galerkin[amg]"`). `bh_model`이나
  `remanent_flux_density`가 있거나 PyAMG가 없으면 메시를 만들기 전에 거부합니다.
- 요약의 `solver`에 실제로 간 길, 반복 수, 마지막 상대 보정, 그 보정의 한계가 있습니다. 한계는 투자율의 비에 따라 1e-10까지 커집니다. 자속밀도의 상대
  오차 추정(`estimated_error`)도 있습니다. 반복이 받아들여지지 않으면 직접 풀이로
  돌아가고, 출력과 요약(`"path": "direct-fallback"`)이 그렇게 알립니다.

**직접 풀이를 시작하기 전에** 메시의 모서리 수와 경계 상자의 납작한 정도로 최대 메모리를 어림해, 쓸 수 있는 메모리와
견줍니다. 기계에 남은 양과 컨테이너 한도가 남긴 양 가운데 작은 쪽입니다. 1.5배를 넘으면 거부하고, 쓸 수 있는
문서에는 `solver`를 알려 줍니다. 그대로 풀면 시스템이 오류 없이 프로세스를 끝내기 때문입니다. 0.6배와 1.5배
사이면 표준 오류로 알림을 낸 뒤 풉니다. 직접 풀이가 거부될 크기의 `hx-pcg` 문서는 직접 풀이로 돌아가지 않고,
반복이 받아들여지지 않으면 거부합니다. macOS에서는 비어 있는 페이지와 비활성 페이지를 쓸 수 있는 메모리로 봅니다. 쓸 수 있는 메모리를 읽을 수 없으면 거부도 알림도 없습니다.
`hx-pcg` 풀이 자체의 메모리는 검사하지 않습니다. 훨씬 적게 쓰지만(미지수 500,194개에 1.6 GiB), 그것도 모자라면 시스템이
알림 없이 끝냅니다.

맞추는 데 쓰지 않은 문서에서 어림이 잰 최댓값의 0.7-1.5배일 것: 등록, 미충족. 처음 식은 납작한 판에서 2.17배였습니다.
납작한 정도를 넣은 식은 문서 여덟에서 0.64-1.25배였고, 그 가운데 둘이 0.7배보다 작았습니다.
같은 모양에서도 크기가 조금 바뀌면 분해의 채움이 크게 뛰고, 모서리 수로는 그것을 알 수 없습니다. 그래서 알림을 낸 뒤에,
드물게는 알림 없이도 메모리가 모자랄 수 있습니다. 알림을 0.6배부터 내는 것은 이 결과를 본 뒤에 정한 것이고, 새 문서로 확인하지
않았습니다.
## 도체의 메시가 표피 깊이에 비해 충분히 고운가?

`em.eddy_current3d`와 [`em.induction_heating3d`](em_induction_heating3d.md), 그리고 정현 구동의 가장 높은 주파수에서
[`em.transient_eddy3d`](em_transient_eddy3d.md)의 실행은 다음일 때 `W-SKIN-DEPTH`로 경고합니다(`mesh.element_size` 경로, `--strict`는 3으로
끝나고 `physics.<name>.accept`로 확인합니다).

```text
q = 전도 사면체의 h^2 / delta^2를 손실로 가중 평균한 값 > 0.65
```

h²는 사면체 변 길이의 제곱 평균, δ = √(2/(ωμσ))입니다. 전류가 흐르지 않는 도체 깊은 곳의 거친 요소는 세지 않습니다. 막대 180개에서 손실은
q가 3까지일 때 0.045 q–0.06 q만큼, 그 너머에서는 어느 쪽으로든 0.25까지 틀렸습니다. 메시지는 몫이 가장 큰 영역과 그 요소의 크기를 말합니다.

| 새 난수 막대 160개로 판정(벽 사이의 선이나 코일 속의 막대, 반지름이 표피 깊이의 0.3–12배) | 문턱 | 측정 |
|---|---|---|
| 손실이나 저항이 0.05 넘게 틀렸는데 경고 없음 | 각진 둘레가 넓이를 1 % 이하로 자른 막대에서 없음 | 22개 중 0, 전체 71개 중에서도 0 |
| 모두 0.02 안인데 경고 | 5 % 이하 | **미충족**: 24개 중 3개, 그중 둘은 표피 깊이당 요소 0.2–0.3개로 우연히 맞음 |
| 경고한 92개 중 90개를 말한 크기로 다시 풂(2개는 170초를 넘김) | 경고 없고 손실의 오차 0.05 이하 | **미충족**: 1개는 여전히 경고, 가장 큰 오차는 0.047 |

막대 둘은 인덕턴스가 0.051과 0.053 작은데 경고가 없었습니다. 주기마다 12–60걸음인 정현 구동의 과도 문서 40개에서는 0.05를 넘는 오차 15개 중
1개가 말이 없었고(0.061, 주기당 17걸음), 다시 푼 16개 중 1개는 주기당 13걸음에서 0.083이 남았습니다. 시간 간격은 판정하지 않습니다.

**도체의 크기에 비해 긴 요소.** q는 이것을 보지 못합니다. 표피 깊이가 물체의 크기와 비슷하거나 더 크면 구의 손실은 0.40까지 작고 덩어리의 손실은
0.24까지 큰데도 경고가 없었습니다. 그래서 `em.eddy_current3d`와 `em.induction_heating3d`는 얻은 장에서 손실의 오차도 셈해, 0.05를 넘으면
같은 코드로 경고합니다.

```text
( |Re j omega int nu e_B . e_B dV| + |int sigma e_E . e_E dV| ) / Re(I^T Z I)
```

I^T Z I는 장의 이차 범함수라, 그 오차는 장의 오차 e를 같은 범함수에 넣은 값입니다. e는 사면체의 장과, 같은 재료의 사면체들로 절점에서 평균한 장의
차이로 잡습니다. 굽은 물체의 각진 표면이 깎은 부피는 들어 있지
않습니다. 구에서는 장에 오차가 없어도 부피만큼 손실이 틀릴 수 있습니다. 그것은 `W-CURVED-VOLUME`가 구는 1.2 %, 원기둥은 1 %를 넘을 때 알립니다. 권하는 크기는 지금 크기의 1/4보다 작지 않습니다. 그 크기에 메시가 가질 수 있는 것보다 많은
사면체가 필요하면 메시지가 그렇게 말하고, 이 종류에는 2차 요소가 없으므로 [`em.eddy_current_axisymmetric`](em_axisymmetric.md)이나 대칭면으로 자른 일부를
가리킵니다.

| 새 문서 139개를 두 경고로 판정: 판과 관은 닫힌 해, 네모 막대와 코일 속의 구와 코일 밑의 덩어리는 촘촘한 풀이와 견줌 | 문턱 | 측정 |
|---|---|---|
| 손실이 0.05 넘게 틀렸는데 경고 없음 | 없음 | 57개 중 0(구 8개는 `W-CURVED-VOLUME`만) |
| 0.02 안인데 경고 | 10 % 이하 | 44개 중 1개 |
| 경고한 87개를 말한 크기 중 작은 쪽으로 많아야 두 번 다시 풂: 0.05 넘게 틀렸는데 경고 없음 | 없음 | **미충족**: 69개 중 1개, 덩어리 하나가 가장 촘촘한 풀이와 0.067, 외삽값과 0.159 다름 |
| 두 번 안에 끝나지 않음 | 15 % 이하 | **미충족**: 87개 중 18개, 그중 13개가 구이고 대부분 철 |

한도 0.05는 독립된 검토의 문서 168개에서 골랐습니다. 거기서 q만으로는 틀린 83개 중 51개가 조용했고, 33개가 구, 18개가 덩어리였습니다. 철로 된 구는
사면체가 2만–3만 개 넘게 필요할 수 있고 촘촘한 풀이끼리도 0.1 다르니, 메시 둘을 견주십시오. 스스로 전류를 나르는 관은 판정하지 못했습니다.

[`em.transient_eddy3d`](em_transient_eddy3d.md)는 q로만 판정합니다. **거기서는 경고가 없다고 메시가 충분한 것은 아닙니다.** 이 경고는 손실과 저항에 대한
것입니다. 인덕턴스가 0.05 넘게 틀린 네모 막대 14개 중 6개는 경고가 없었습니다.
`bh_model`은 비투자율 1로 세며, 정현이 아닌 구동은 판정하지 않습니다.

## B-H 곡선

```json
"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000, "saturation_flux_density": "1.5 T"}
"bh_model": {"type": "table", "magnetic_flux_density": {"unit": "T", "values": [0, 0.2, ...]},
             "magnetic_field": {"unit": "A/m", "values": [0, 87.3, ...]}}
```

- `frohlich`: galerkin `FrohlichBH`, B = μ0 H + H / (a + b H), a = 1/(μ0 (μi − 1)), b = 1/B_s: 초기 기울기 μ0 μi, 철의
  분극은 B_s에서 포화하고 기울기는 μ0으로 갑니다.
- `table`: galerkin `BHCurve`, H(B)는 표의 모양 보존 PCHIP 보간입니다. 표는 (0, 0)에서 시작하고, 엄격히 증가하는 점이
  3개 이상이며, 마지막 구간의 기울기가 μ0보다 작지 않아야 합니다. 마지막 점 너머의 기울기는 μ0입니다.

`em.magnetostatics3d`에서 **상수** `relative_permeability`가 100 이상인 영역이 부피의 1 % 이상에서 2 T를 넘으면 `W-SATURATION`을 냅니다. 그 재료에 `bh_model`을 주십시오
([한계의 근거](em_magnetostatics2d.md#포화를-넘은-철)). 코일이나 도체가 여럿이거나 영구자석이 있으면 `bh_model`을 쓸 수 없습니다. 그때는 그 재료의 곡선이
그 영역의 자기장 세기 H에서 갖는 값 B(H)/(μ0 H)를 상수로 주고, H가 더 바뀌지 않을 때까지 다시 푸십시오. 자속 밀도에서 읽으면 두 답 사이를 오가므로 꼭 H에서 읽으십시오. 무작위 평면·축대칭
철심 20개에서 닫힌 것은 한 번에 가라앉았고, 막대와 틈이 있는 철심은 12번에도 가라앉지 않을 때가 있었습니다. 그때의 쇄교 자속은 곡선 답의 0.98–1.28배였습니다(사후). `em.eddy_current3d`는 이것을 확인하지 않습니다.

비선형 문서는 galerkin의 Newton 반복(에너지에 대한 Armijo 선 탐색)으로 여기(excitation) 하나에 대해 풀므로, 포트를
정확히 하나 받습니다. 결과에는 인덕턴스 행렬이 없습니다: 요약은 에너지, 공에너지, 포트의 쇄교 자속, Newton
기록(`newton`: 반복 수, 상대 잔차, 상대 보정)을 줍니다. `magnetic_field()`는 곡선마다의 H(|B|)를 B 방향으로 계산하며,
저장 장의 `relative_permeability`는 그때 할선 |B| / (μ0 |H|)입니다. 멈춘 Newton 반복(엔진의 50회 안에 허용 오차에 닿지
않거나, 선 탐색이 감소를 찾지 못하거나, 잔차가 유한하지 않음)은 `physics.<entry>`에서 `E-SOLVE-STOPPED`로 거부되며, 엔진의
말(멈춘 반복)과 다음 단계 하나를 담습니다: 먼저 더 작은 코일·도체 전류로 풀고, 여러 번의 실행에 걸쳐 전류를 올리라는
것입니다. 결과는 돌려주지 않습니다. 엔진의 다른 거부는 그대로 `E-CONTRACT`입니다.

## 결과

`em.magnetostatics3d-result-v1`과 `em.eddy_current3d-result-v1`, 배치 `magnetic3d-p1-tet-regions-v1`이며,
`summary.json`, `fields.npz`, `model.json`, `log.txt`로 저장합니다(`joule.steady3d`가 결과를 저장하는 방식). 장은
사면체에 있습니다(사면체마다 상수).

| 배열 | 형식 | 모양 | 단위 | |
|---|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | 둘 다 | (N, 3), (T, 4), (T,) | m | 메시 |
| `relative_permeability` | 둘 다 | (T,) | 1 | B-H 매질에서는 할선 값, 자석에서는 μrec |
| `current_density` | 정자기 | (T, 3) | A/m² | 원천: 포트 전류의 밀도 |
| `magnetic_flux_density`, `magnetic_field` | 정자기 | (T, 3) | T, A/m | |
| `electrical_conductivity` | 와전류 | (T,) | S/m | |
| `current_density` | 와전류 | (T, 3) 복소 | A/m² | 포트 전류에서의 σE, exp(−iωt)(다발 코일 전류 제외) |
| `magnetic_flux_density` | 와전류 | (T, 3) 복소 | T | exp(−iωt) |
| `joule_power_density` | 와전류 | (T,) | W/m³ | 시간 평균 손실 ½σ\|E\|², galerkin `induction_loss_density_3d` |

정자기 요약은 자기 에너지(와 공에너지), 포트마다의 쇄교 자속, 포트가 있는 선형 문서에서는 쇄교 꼴
b_i · a_j / (I_i I_j)와 에너지 꼴의 인덕턴스 행렬을 더합니다. 와전류 요약은 주파수, 임피던스 행렬(re와 im,
exp(−iωt): R − iωL), 풀이의 Z = R + jωL에서 얻은 저항·인덕턴스 행렬 R = Re Z와 L, 전체와 영역마다의 유도 전력, 포트마다의
R과 L을 더합니다.

## 검증

기준은 구현 전(2026-12-20)에 등록했습니다. 시험: `tests/simcase/test_em_magnetic3d.py`. 기준값은 시험 안에서 NumPy와
SciPy만으로 쓰며, EC1의 손실은 `tests/simcase/induction3d_reference.py`의 닫힌 꼴을 씁니다. 형상은 예제의 것입니다:
높이 h = 0.5 mm의 z 방향 동심 원통(막대 a = 1 mm, 틈 b = 1.5 mm까지, 권선 c = 2 mm까지, 껍질 R = 3 mm까지), 높이 전체에
걸친 솔레노이드(따로 적지 않으면 n = 2000회/m, I = 10 A)라서 장은 무한 솔레노이드의 것입니다. 메시 셋은
`element_size` 0.5, 0.354, 0.25 mm(L0, L1, L2)입니다. τ(r)는 권선 경사이고 ∫τ²는 2π∫_b^c τ² r dr를 뜻합니다.

| | 검사 | 기준 | L0, L1, L2(차수) |
|---|---|---|---|
| MS1 | 공심: L을 μ0 n² h [πb² + ∫τ²]와 비교 | L2에서 ≤ 1e-2, 감소, 차수 ≥ 1.0 | 3.52e-2, 1.54e-2, 8.76e-3(2.01) |
| MS1 | r < b에서 B_z를 μ0 n I와 비교, 부피 상대 L2 | L2에서 ≤ 2e-2 | 7.5e-4 |
| MS2 | 철 막대 μr = 100: L을 μ0 n² h [μr πa² + π(b² − a²) + ∫τ²]와 비교 | L2에서 ≤ 1e-2, 감소 | 2.02e-2, 9.06e-3, 5.08e-3 |
| MS2 | 막대의 B_z를 μ0 μr n I와 비교 | L2에서 ≤ 2e-2 | 4.8e-3 |
| MS3 | Frohlich 막대(μi 1000, B_s 1.5 T), H0 = 2e4 A/m: B_z를 B(H0) = 1.4406 T와 비교 | L2에서 ≤ 2e-2, 감소 | 8.97e-3, 6.88e-3, 3.96e-3 |
| MS3 | 에너지를 ∫_0^B(H0) H dB · πa²h(구적) + 공기 부분과 비교 | L2에서 ≤ 2e-2 | 2.36e-2, 1.07e-2, 5.85e-3 |
| MS3b | H0 = 0.01 A/m, 선형 막대 μr = μi와 비교 | ≤ 1e-4 | 8.4e-6(에너지는 선형보다 1.1e-5 작음) |
| MS3c | 같은 법칙의 12점 표(B = 0, 0.2 … 2.0, 2.4 T): B_z를 PCHIP(B) = H0인 B = 1.4353 T와 비교 | L2에서 ≤ 2e-2, 감소 | 8.88e-3, 6.88e-3, 3.92e-3 |
| MS3d | H0 = 2e5 A/m: B_z를 B(H0) = 1.7424 T와 비교 | L2에서 ≤ 2e-2 | 3.0e-3 |
| MS3d | 쇄교 자속을 n h [B(H0) πa² + μ0 n I (π(b² − a²) + ∫τ²)]와 비교 | L2에서 ≤ 2e-2 | 6.1e-3 |
| MS6 | 자석 막대(z 방향 B_r 1.2 T, μrec 1.05), 포트 없음: B_z를 B_r와 비교 | L2에서 ≤ 2e-2 | 2.7e-3 |
| MS6 | 같은 막대를 10 A 솔레노이드 안에: B_r + μ0 μrec n I와 비교 | L2에서 ≤ 2e-2 | 2.7e-3 |
| MS4 | 직류 동축 선로(막대 단자, 벽 z0, z1, 껍질): L을 μ0 h/(2π) [ln(R/a) + 1/4]와 비교 | L2에서 ≤ 1e-2, 감소, 차수 ≥ 1.0 | 7.21e-3, 3.68e-3, 2.20e-3(1.71) |
| MS5 | 에너지를 ½ Σ L_ij I_i I_j와, L의 쇄교 꼴을 에너지 꼴과 비교(L2의 MS1, MS2, MS4) | ≤ 1e-10 | ≤ 5.4e-13 |

Newton(L2의 MS3부터 MS3d): 반복 7, 2, 7, 5회, 최종 상대 잔차 1.1e-16, 1.6e-16, 1.5e-16, 1.5e-16.
L0의 MS3는 이 사례가 그 메시에서 멈춘 뒤 더한 galerkin 선 탐색의 반올림 규칙이 있어야 수렴합니다(8회,
[3D 정자기](../galerkin/magnetostatics_3d.md)); 그 전에는 엔진이 그 메시를 거부했습니다.

| | 검사 | 기준 | δ/a = 1: L0, L1, L2 | δ/a = 0.5: L0, L1, L2 |
|---|---|---|---|---|
| EC1 | 솔레노이드 안 막대(σ 5.8e7 S/m; 막대 요소 δ/2, δ/2.83, δ/4): 전체 손실을 Lommel 닫힌 꼴과 비교 | L2에서 ≤ 1e-2, 감소 | 2.66e-2, 1.11e-2, 6.08e-3 | 1.57e-2, 1.01e-2, 5.42e-3 |
| EC1 | 코일 R을 Z = jωμ0 n² h [π(b² − a²) + ∫τ² + πa² 2J1(ka)/(ka J0(ka))]의 실수부와 비교 | L2에서 ≤ 2e-2, 감소 | 2.66e-2, 1.11e-2, 6.08e-3 | 1.57e-2, 1.01e-2, 5.42e-3 |
| EC1 | 코일 L을 Im Z / ω와 비교 | L2에서 ≤ 1e-2, 감소 | 3.38e-2, 1.45e-2, 8.30e-3 | 4.05e-2, 1.55e-2, 9.95e-3 |

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| EC2 | 유도 가열 예제를 `em.eddy_current3d` 문서로 바꿔 `em.induction_heating3d`와 비교 | 손실 밀도와 유도 전력이 비트 동일 | 동일 |
| EC3 | a/δ = 2의 동축 선로(막대에만 σ): R과 L을 Z/h = k J0(ka)/(2πaσ J1(ka)) + jωμ0/(2π) ln(R/a)와 비교 | L2에서 ≤ 2e-2, 감소 | R 1.67e-2, 1.08e-2, 6.06e-3; L 8.23e-3, 4.24e-3, 2.69e-3 |
| I1 | 예제마다, 시험이 자기 권선 장·곡선·벽·단자로 부른 galerkin 호출과 비교; 다시 읽은 메시에서도 | B, A(또는 E), 에너지(또는 임피던스)의 SHA-256 같음 | 같음 |
| I2 | 같은 문서를 m 단위로 | ≤ 1e-10 | 충족 |
| I3 | 솔레노이드 도우미를 `simcase.coils3d`로 옮긴 뒤의 유도 가열 시험 | 변화 없음 | 유도 가열 예제 SHA 같음; 그 시험 통과 |
| — | 이름과 값에 따른 거부, 오류 진단은 하나씩 | 코드와 경로 | 충족 |
| — | `simcase explain`이 코일·도체·B-H 값을 SI 값으로 나열; `simcase fix`가 `"10A"`, `"1.5T"`를 `"10 A"`, `"1.5 T"`로 고치고 고친 문서가 비트 동일하게 풀림 | | 충족 |

같은 시험이 Haswell과 SkylakeX OpenBLAS 커널(스레드 하나)에서도 통과합니다.

## 한계

- 선형 영구 자석만; 자석과 B-H 곡선을 함께 쓰지 않습니다(엔진이 거부). 비선형 와전류와 히스테리시스는 없습니다.
- 비선형 문서는 포트 하나만 받고 인덕턴스 행렬이 없습니다(증분·할선 인덕턴스를 계산하지 않음).
- z에 평행한 축의 다발 솔레노이드와, 자속 벽 단자 사이의 고체 도체만 받습니다. 포트는 모두 같은 위상의 실수 전류
  진폭으로 구동합니다. 전압 구동, 벽에 건 장, 자기력·토크는 없습니다.
- 최저차 Nédélec 사면체만; 장은 요소마다 1차로 수렴하고 에너지와 포트 값은 더 빨리 수렴합니다. 곡면은 표본화되므로,
  측정한 차수에는 원통의 면 오차가 들어 있습니다.
- **이 층에 대한 독립 도구의 저장값은 없습니다.** 엔진 페이지는 각자의 비교를 기록하고, 이 페이지는 문서 층을 닫힌
  꼴과 직접 엔진 호출로 검사합니다.
