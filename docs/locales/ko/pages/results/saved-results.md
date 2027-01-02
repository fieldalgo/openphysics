# 저장한 장 읽기와 ParaView 내보내기

[English](../../../../results/saved-results.md) | **한국어**

[문서 홈](../index.md)

[두 재료 벽](../packages/simcase/layered_wall_tutorial.md)을 실행해 `out/wall-base/`를 만드세요.
이 안내는 저장된 simcase 해석 결과에 관한 것이며 실험 workspace의 입력·session 형식과 다릅니다.
그림을 내보내는 것만으로 재현 가능한 계산을 저장한 것은 아닙니다.

## 원래 결과 묶음 보존하기

| 파일 | 보존하는 이유 |
|---|---|
| `model.json` | 이번 해석과 함께 저장한 모델 문서 |
| `summary.json` | 결과·layout 버전, 단위, 위치, shape, 영역 배정 |
| `fields.npz` | 수치 장과 layout 메타데이터; `save_fields: true` 필요 |
| `log.txt` | 실행 진단 |
| `view.vtu` | 선택적 보기용 복사본이며 위 파일을 대신하지 않음 |

실행마다 새 폴더 또는 빈 폴더를 별도로 사용합니다. 이 벽 예제에서는 기존 결과 파일을
덮어쓰지 않고 보호합니다. 해석 후 결과 객체의 문서나 메시를 고쳐서 수정한 모델을 푼 것처럼
저장하지 마세요. 입력을 바꿨다면 다시 해석합니다. 이 묶음만으로 전체 Git·의존성 출처가
기록되는 것은 아닙니다. 수치 주장을 재현할 때는 코드 revision, 환경, 외부 데이터 버전을
별도로 함께 기록하세요.

## 배열 위치와 단위를 함께 읽기

벽 예제를 실행한 뒤 저장소 루트에서 다음 블록을 실행합니다.

```python
import json
from pathlib import Path
import numpy as np

folder = Path("out/wall-base")
summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
print(summary["field_layout"])
print(summary["regions"])
with np.load(folder / "fields.npz", allow_pickle=False) as fields:
    print(summary["field_units"]["temperature"])           # K
    print("Temperature (K):", fields["temperature"].min(), fields["temperature"].max())
    print("Thermostat input (W/m):", fields["reaction_heat_rate_per_depth"].sum())
    print("Convection out (W/m):", fields["outward_convective_heat_rate_per_depth"].sum())
```

배열 이름에는 단위가 없습니다. 각 배열의 단위는 `summary["field_units"]`에 있습니다
(`temperature`는 K, `heat_flux`는 W/m^2, `_per_depth` 비율은 W/m).
`temperature`는 노드 값이고 `heat_flux`는 요소 벡터입니다. `triangle_regions`는
`summary["region_names"]`를 가리키는 요소별 ID(단위 없음)이며 재료 ID나 온도가 아닙니다.
해당 영역 항목이 재료를 지정하고 여러 영역이 같은 재료를 쓸 수 있습니다.
범용 reader를 작성하기 전 `field_units`, `field_locations`, `field_shapes`, `field_layout`을
확인하세요. 모든 물리가 같은 배열을 반환하지는 않습니다.

## 보기용 파일 열기

예제의 `--export`는 이미 `view.vtu`를 만듭니다. 재해석 없이 기존 저장 결과를 내보내려면
아직 존재하지 않는 다른 이름을 선택하세요.

```python
from simcase.export import export_fields
export_fields("out/wall-base/fields.npz", "out/wall-base/second-view.vtu")
```

ParaView에서 VTU를 열고 Apply를 누릅니다. point data `temperature`로 색칠한 뒤
cell data `triangle_regions`로 바꿔 경계를 확인합니다. 필요하면 메시 모서리도 표시하세요.
열유속은 cell data `heat_flux`의 x 성분 또는 크기로 봅니다. VTU의 FieldData `units`와
`conventions`에 각 배열의 단위와 부호 문장이 기록됩니다. cell data를 point data로
바꾸는 것은 표시용 보간이며 솔버 정확도가 좋아지는 것이 아닙니다. 실행을 비교할 때는
같은 색상 범위를 사용하세요. 영역 이름·물성·경계 tag가 모두 VTU에 복사되는 것은 아니므로
NPZ와 summary를 보존합니다.

## 시간 이력

지원되는 과도 열 layout의 저장 결과에서 `export_time_series`는 저장된 시각별 VTU와
PVD 모음을 만듭니다. 보간하거나 다시 해석하지 않습니다. ParaView에서 PVD를 열고 시간
제어를 사용하세요. PVD와 VTU 파일은 함께 이동해야 합니다. 시간은 초이며 frame 번호가
아닙니다. 초기 frame에는 온도·열유속이 있지만 완료 단계의 reaction·residual·storage rate는
없습니다. 전체 명령은 [과도 내보내기 안내](../packages/simcase/overview.md)를 따릅니다.

## Studio CAD 실행 기록

Studio CAD 실행 기록(`cad-steady-heat-v3`, `cad-transient-heat-v1`, `cad-electric-v1`,
`cad-joule-v1`, `cad-structural-v1`)은 메시와 장을 직접 담고 있으므로, `fields.npz`가 아니라 기록에서
내보냅니다.

`simcase.export`는 dict로 읽은 기록(`record`)에서 다음을 씁니다.

- `export_cad_record(record, "run.vtu")`: 저장 시각이 없는 기록의 VTU 하나
- `export_cad_record(record, "run.vtu", time_index=2)`: 과도 기록에서 저장 시각 2의 VTU
- `export_cad_record(record, "series.zip")`: 과도 기록의 모든 저장 시각을 ZIP 하나로
- `export_cad_time_series(record, "series", name="heat")`: 과도 기록에서 저장 시각마다 `heat_<k>.vtu`와
  `heat.pvd`
- `write_cad_msh(record, "run.msh")`: 메시를 Gmsh MSH 4.1로(`meshine.write_msh`)
- `export_cad_xdmf(record, "run.xdmf")`: 저장된 모든 시각(또는 한 단계)을 XDMF 파일 하나로. Studio
  서버는 이것을 제공하지 않습니다([XDMF](../packages/simcase/overview.md#xdmf와-abaqusnastran-메시))

이 함수들은 Studio 서버의 내보내기가 답하는 바이트를 씁니다. 과도 기록은 `time_index`로 0부터
(저장 시각 수 − 1)까지 받고, 없으면 `fields_<k>.vtu`와 `fields.pvd`의 ZIP(`export_cad_time_series`가
`name="fields"`로 쓰는 파일들)을 씁니다. 저장 시각이 없는 기록은 -1만 받습니다. 그 밖의 색인은
`code` `CAD_SCHEMA`인 `export.Refused`를 일으킵니다.

VTU에는 기록 절점(미터) 위의 사면체, 정수 cell data `regions`(각 사면체의 기록 `field.region_names`
번호)가 들어갑니다. 기록에 있는 대로 point data `temperature`(K), `electric_potential`(V; 절연체에만
속한 절점은 NaN), `displacement`(m)와 cell data `current_density`(A/m^2), `von_mises_stress`(Pa), `principal_stress_1`, `_2`, `_3`(Pa, 주응력을 큰 것부터)도
들어가며, 다른 layout과 같은 FieldData `units`·`conventions`가 붙습니다. MSH는 바디마다 그 ID를 이름으로
하는 볼륨 physical group, 기록이 보이는 노출 면마다 면 참조를 이름으로 하는 면 physical group을 가지며,
`gmshio.read_msh`와 Gmsh가 읽습니다. 메시는 기록의 분리 메시 그대로라 떨어진 접촉은 같은 점에 절점 둘을
둡니다. 기존 파일은 덮어쓰지 않습니다.

## 뷰어 선택 전 지원 범위 확인

| 저장 layout 계열 | VTU / PVD |
|---|---|
| Dirichlet·단열 직사각형 정상 열 | VTU |
| flux/convection 직사각형 정상 열 (`thermal2d-p1-node-cell-boundary-v3`), 하중 배열 포함 | VTU |
| flux/convection 필드를 포함한 정상 재료 영역 열 (`thermal2d-p1-node-cell-regions-v2`, 축대칭 `thermal-axisymmetric-p1-node-cell-regions-v2`) | VTU |
| 직사각형·영역 과도 열 | 한 시각은 VTU, 저장한 전체 시각은 PVD |
| 열유속·대류 변이 있는 직사각형 과도 열(`thermal2d-transient-p1-node-cell-boundary-v2`), step별 하중 배열 두 개 포함 | 한 시각은 VTU, 저장한 전체 시각은 PVD |
| format 0.3 이전에 저장한 열·전기·Joule·역학·도파관 모드·공동 layout (`RETIRED_LAYOUTS`, 예: `thermal2d-p1-node-cell-regions-v1`, `electric-joule2d-p1-v1`, `mechanics2d-p1-v1`, `em-modes2d-p1-node-centroid-v1`, `cavity3d-edge-v1`) | 이름으로 거절; 문서를 format 0.3으로 다시 만들어 다시 실행 |
| 진공 PEC 공동 (`cavity3d-edge-v2`) | VTU, `node_coordinates`는 미터 |
| 전기 전도·Joule 가열 (`electric-joule2d-p1-v2`; 영역 `electric2d-p1-node-cell-regions-v2`, `electric-joule2d-p1-node-cell-regions-v2`, `electric-joule2d-temperature-p1-node-cell-regions-v2`) | VTU |
| 직사각형 탄성·열탄성 (`mechanics2d-p1-v2`, `thermoelastic2d-p1-v2`), 변형률·응력은 이름 있는 성분 스칼라 | VTU |
| 영역 탄성·열탄성 (`mechanics2d-p1-regions-v2`, `thermoelastic2d-p1-regions-v2`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음 |
| 3D 구성 요소의 정상 열 (`thermal.steady3d`, `thermal3d-p1-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/thermal_steady3d.md#결과)) |
| 3D 구성 요소의 정상 전기 전도 (`electric.steady3d`, `electric3d-p1-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/electric_steady3d.md#결과)) |
| 3D 구성 요소의 정상 Joule 가열 (`joule.steady3d`, `joule3d-p1-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/joule_steady3d.md#결과)) |
| 3D 구성 요소의 과도 열 (`thermal.transient3d`, `thermal3d-transient-p1-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/thermal_transient3d.md#결과)) |
| 지지된 3D 구성 요소의 고유진동수 (`mechanics.modes3d`, `modes3d-p1-node-regions-v1`, `modes3d-p2-node-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/mechanics_modes3d.md#결과)) |
| 지지된 3D 구성 요소의 선형 좌굴 (`mechanics.buckling3d`, `buckling3d-p1-node-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/mechanics_buckling3d.md#결과)) |
| 지지된 3D 구성 요소의 조화 응답 (`mechanics.harmonic3d`, `harmonic3d-p1-node-tet-regions-v1`, `harmonic3d-p2-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/mechanics_harmonic3d.md#결과)) |
| 3D 구성 요소의 음향–구조 연성 응답 (`mechanics.vibroacoustic3d`, `vibroacoustic3d-p1-node-tet-regions-v1`, `vibroacoustic3d-p2-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/mechanics_vibroacoustic3d.md#결과)) |
| 무한 유체 속의 고체 (`mechanics.vibroacoustic_exterior3d`, `vibroacoustic-exterior3d-p1-node-tet-regions-v1`, `vibroacoustic-exterior3d-p2-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#결과)) |
| 3D 유체의 음압 (`acoustics.pressure3d`, `acoustics-pressure3d-p1-node-tet-regions-v1`) | [ParaView](../packages/simcase/overview.md#paraview로-보기), 또는 `fields.npz`를 읽음([배열](../packages/simcase/acoustics3d.md#결과)) |
| 3D 유체의 음향 모드 (`acoustics.modes3d`, `acoustics-modes3d-p1-node-tet-regions-v1`) | [ParaView](../packages/simcase/overview.md#paraview로-보기), 또는 `fields.npz`를 읽음([배열](../packages/simcase/acoustics3d.md#결과)) |
| 지지된 3D 구성 요소의 과도 응답 (`mechanics.transient3d`, `transient3d-p1-node-tet-regions-v1`, `transient3d-p2-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/mechanics_transient3d.md#결과)) |
| 지지된 3D 구성 요소의 정적 압전 (`piezoelectric.static3d`, `piezoelectric3d-p1-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/piezoelectric_static3d.md#결과)) |
| 3D 구성 요소의 하중 아래 정적 응력 (`mechanics.elasticity3d`, `elasticity3d-p1-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/mechanics_elasticity3d.md#결과)) |
| 3D 구성 요소의 정상 열 후 열응력 (`mechanics.thermoelastic3d`, `thermoelastic3d-p1-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/mechanics_thermoelastic3d.md#결과)) |
| 다중물리 문서에서 결합된 온도의 열응력 (`mechanics.thermoelastic3d`, `thermoelastic3d-coupled-p1-node-tet-regions-v1`, `element_order` 2이면 `thermoelastic3d-coupled-p2-node-tet-regions-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([3D 성분의 같은 사슬](../packages/simcase/multiphysics_document.md#3d-성분의-같은-사슬)) |
| 3D 구성 요소의 과도 Joule 가열 (`joule.transient3d`, `joule3d-p1-node-tet-regions-history-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/joule_transient3d.md#결과)) |
| 3D 구성 요소의 열전 소자 (`thermoelectric.steady3d`, `thermoelectric3d-p1-node-tet-regions-v1`; `thermoelectric.transient3d`, `thermoelectric3d-p1-node-tet-regions-history-v1`) | 아직 내보내지 않음(지원하지 않는 layout으로 거절); `fields.npz`를 읽음([배열](../packages/simcase/thermoelectric3d.md#결과)) |
| 재료·손실 벽이 있는 공동 (`cavity3d-edge-complex-v2`) | VTU, 복소 장은 exp(−iωt)의 `_real`/`_imag` 쌍 |
| 도파관 모드 (`em.modes2d`, `em-modes2d-p1-node-centroid-v2`) | 단일 지점은 VTU, sweep은 PVD(`export_sweep`); `node_coordinates`는 미터, 복소 모드는 exp(−iωt)의 `_real`/`_imag` 쌍; subspace sweep(`em-modes2d-subspace-raw-v2`)과 `field_layout` 없이 저장된 결과는 거절 |

영역 경로와 직사각형 boundary-v3 경로는 물리 조건이 비슷해도 layout이 다릅니다.
내보내기 미지원이 해석 실패를 뜻하지는 않습니다. 정확한 범위와 해석은
[영역 내보내기](../packages/simcase/thermal_regions2d.md)와 [결과 신뢰성](index.md)을 읽으세요.
