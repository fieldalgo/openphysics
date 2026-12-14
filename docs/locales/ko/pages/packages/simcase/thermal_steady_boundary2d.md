# 정상 외향 열유속·대류 문서

[English](../../../../../packages/simcase/thermal_steady_boundary2d.md)

## 구현과 검증 상태

이 checkout은 기존 열 엔진을 이용해 `thermal.steady2d` 경계 확장을
`Document.from_dict`, JSON 읽기, 검증, 문서 summary, `run(Document)`,
`ThermalRunResult`, CLI와 JSON/NPZ 저장에 연결합니다.
[직사각형 가이드](thermal_steady2d.md)는 경계 키가 없는 기본 layout을 설명합니다.
같은 checkout에서 만든 서로 일치하는 패키지를 사용하세요.

[독립 검증 보고서](steady_boundary_independent_validation.md)는 고정 수용 기준,
원문 검토와 제한된 직접 경로 실측을 구분합니다. 전체 source·설치본·플랫폼 수용은
정확한 커밋의 CI 로그와 산출물에서 확인해야 합니다. 시험 정의만으로 통과를
뜻하지는 않습니다. 아래 예제는 재현 절차와 해석적 기대값이며 실측 검증 범위를
넓히지 않습니다.

## 입력과 지원 범위

형식 `"openphysics": "0.3"`, 단일 `thermal.steady2d` physics, 균질 직사각형, P1 삼각형,
양의 상수 등방 `thermal_conductivity`(예: `"2 W/(m K)"`), 부호 있는 상수
`heat_source_density`(예: `"0 W/m^3"`, 없으면 열원 없음)를 사용합니다. 형상은
`length_unit`을 선언하고 모든 값은 자기 단위를 함께 써서 SI로 읽습니다.
`subdivision_count`는 양의 JSON 정수 두 개입니다. Study는 single, plots는 false입니다.

| Physics 필드 | 계약 |
| --- | --- |
| `prescribed_temperature` | 필수 side→온도 매핑; 각각 0 K보다 큼 |
| `inward_heat_flux` | 선택적 side→부호 있는 상수 매핑, W/m^2, 물체 안쪽이 양 |
| `convection` | 선택적 side→객체 매핑; 정확히 `heat_transfer_coefficient`, `ambient_temperature` 포함 |
| `heat_transfer_coefficient` | h >= 0, 예: `"4 W/(m^2 K)"` |
| `ambient_temperature` | 0 K보다 큼; h=0일 때도 검사 |

엔진은 외향 flux g를 받으며 simcase는 `0.0 - inward_heat_flux`(정확한 부호 반전)를 넘깁니다.
형식 0.2 `outward_flux_w_m2` 키는 이 규칙을 메시지에 담아 거부합니다.

Side 이름은 정확히 left/right/bottom/top입니다. 지정하지 않은 자연 경계는
단열입니다. Null, 수치 필드의 불리언, 비유한 수, 알 수 없는 키, callback,
side 상수 대신 배열은 거절합니다. 부호 있는 열원과 외향 flux는 유효합니다.
입력 비음수 Kelvin은 문서 정책이며 유한한 음수 계산 온도는 clamp 없이 보존합니다.

같은 지정 모서리 온도는 중복을 제거하고 상충 값은 거절합니다.
한 side의 flux와 대류는 가산됩니다. 각 조건 종류는 완전하고 중복 없는 외곽
edge를 선택해야 하며 내부·중복·역방향 중복 edge는 허용하지 않습니다.
양 끝점이 Dirichlet인 edge는 flux나 h가 0이어도 거절합니다.
한 끝점만 Dirichlet이면 허용하며 consistent edge load 전체를 유지합니다.
서로 다른 side 이름만으로 끝점이 겹치지 않는다고 판단할 수 없습니다.

Dirichlet이 비어 있으면 실제 비어 있지 않은 경계에 양수 h가 있어야 합니다.
h=0은 온도를 고정하지 않습니다. 호환되는 pure Neumann 데이터도 상수 영공간이
남으므로 비호환 데이터와 함께 거절합니다. 임의 pin이나 평균 온도 gauge를
삽입하지 않습니다. 임의·분리 형상, 온도 의존 재료, 과도 flux/Robin,
연성 및 Studio 열 렌더링은 범위 밖입니다.

## 부호·단위·열수지

양수 g는 영역 밖으로 나가는 열입니다. Robin 열은 T가 주변 Ta보다 높으면
외향 양수입니다. q=-k grad(T)일 때 약형은 다음과 같습니다.

```text
q.n = g + h*(T-Ta)
A = K+H
rhs = fQ+B-G
G_i = integral_boundary(g*N_i)
B_i = integral_boundary(h*Ta*N_i)
C = H*T-B
r = (K+H)*T-(fQ+B-G)
reaction = r on Dirichlet nodes, zero on free nodes
total_outward = sum(G+C-reaction)
sum(fQ) = total_outward
```

K와 H의 단위는 W/(m K)입니다. 모든 절점 load, rhs, residual, reaction과
적분 열량률은 면외 깊이당 W/m이며 q는 W/m²입니다.
`generated_heat_rate_per_depth`는 합성 rhs가 아닌 체적 열원 fQ를 유지합니다.
Thermostat 기여만 -sum(reaction)이며 flux나 대류가 있으면 전체 외향 열량과
다릅니다. 과도 storage나 heat-content 양을 추가하지 않습니다.

길이 ell의 직선 edge에서 consistent line 적분은 다음과 같습니다.

```text
H_e = h*ell/6 * [[2,1],[1,2]]
G_e = g*ell/2 * [1,1]
B_e = h*Ta*ell/2 * [1,1]
```

경계 질량을 lump하거나 고정 끝점 load를 버리면 안 됩니다. 엔진의 shifted 평가와
물리 residual·열수지 guard가 기준입니다.

## 계약 예제

단위 정사각형의 선형 정답은 T=300-7x K, qx=14 W/m²입니다.
내장 `thermal_boundary` 예제는 h=4 W/(m² K), Ta=290 K입니다.
오른쪽 T=293 K, g=2, h*(T-Ta)=12이고 왼쪽 thermostat은 -14 W/m를 기여합니다.
이는 해석적 기대값이며 측정값이 아닙니다.

```json
{
  "openphysics": "0.3",
  "name": "Steady additive outward flux and convection",
  "geometry": {"length_unit": "m", "depth": null,
               "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}},
  "materials": {},
  "physics": {"heat1": {
    "type": "thermal.steady2d",
    "thermal_conductivity": "2 W/(m K)",
    "heat_source_density": "0 W/m^3",
    "prescribed_temperature": {"left": "300 K"},
    "inward_heat_flux": {"right": "-2 W/m^2"},
    "convection": {"right": {"heat_transfer_coefficient": "4 W/(m^2 K)",
                             "ambient_temperature": "290 K"}}
  }},
  "mesh": {"subdivision_count": [8, 8]},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

## API·CLI·출력 파일

결합 checkout의 일치하는 패키지를 설치한 뒤 저장소 루트에서 다음 portable
Python 예제를 실행합니다. CLI subprocess에도 같은 interpreter를 사용하고,
UTF-8을 명시하며 새 임시 경로를 선택합니다. 재현 절차이며 이 문서 작성 중
실행하지 않았습니다.

```python
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from simcase import Document, ThermalRunResult, run

env = {**os.environ, "PYTHONIOENCODING": "utf-8", "PYTHONUTF8": "1"}
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    env[key] = "1"
with tempfile.TemporaryDirectory(prefix="steady-boundary-") as directory:
    root = Path(directory)
    model = root / "thermal_boundary.json"
    example = subprocess.run(
        [sys.executable, "-m", "simcase", "example", "thermal_boundary"],
        check=True, capture_output=True, text=True, encoding="utf-8", env=env,
    )
    model.write_text(example.stdout, encoding="utf-8")
    subprocess.run(
        [sys.executable, "-m", "simcase", "validate", str(model)],
        check=True, env=env,
    )
    subprocess.run(
        [sys.executable, "-m", "simcase", "run", str(model),
         "-o", str(root / "cli_results")],
        check=True, env=env,
    )
    document = Document.load(model)
    result = run(document, verbose=False)
    assert isinstance(result, ThermalRunResult)
    summary = result.summary()
    result.save(root / "api_results")
    assert summary["result_format"] == "thermal.steady2d-result-v4"
    json.dumps(summary, allow_nan=False)
```

Context가 끝나면 임시 출력을 제거합니다. 결과를 보존하려면 호출자가 소유하고
아직 존재하지 않는 영구 경로를 선택하세요. CLI 종료 코드는 성공 0,
잘못된 입력 2, solver/save 또는 기존 대상 실패 1입니다.
열 PNG를 생성하지 않습니다. Studio는 전용 열 경로로 이 문서를 검증·실행하고
결과를 보여 줍니다([Studio 정상 열전도](thermal_studio.md) 참고).

`summary()`는 JSON-safe dictionary를 반환합니다. `result_format`,
`field_layout`, `boundary_enabled`는 캡처한 layout을 식별합니다.
공개 배열 속성 이름은 아래와 같습니다.
온도에 광학 유효굴절률이나 모드 정규화를 붙이지 않습니다.

## 버전과 원시 필드 계약

매핑 키 중 하나라도 존재하면 빈 객체여도
`thermal.steady2d-result-v4`, `thermal2d-p1-node-cell-boundary-v3`를 선택합니다.
둘 다 없으면 `thermal.steady2d-result-v3`, `thermal2d-p1-node-cell-v2`와 배열 9개입니다.
빈 기본값을 삽입하거나 비어 있지 않은 값으로 버전을 추론하지 마세요. Null은 잘못된
입력입니다. 형식 0.2 식별자(`-result-v1`, `-result-v2`, `-cell-v1`, `-boundary-v2`)는
은퇴했습니다.

| NPZ 배열 | Shape | 위치 / 의미 | 단위 |
| --- | --- | --- | --- |
| `node_coordinates` | (N,2) | 절점, SI 좌표 | m |
| `triangles` | (M,3) | 정수 CCW 연결 정보 | (구조) |
| `temperature` | (N,) | 절점 | K |
| `heat_flux` | (M,2) | 삼각형 중심, -k grad(T) | W/m^2 |
| `generated_heat_rate_per_depth` | (N,) | 절점, 열원 fQ만 | W/m |
| `reaction_heat_rate_per_depth` | (N,) | 절점, 구속이 주입하는 열 | W/m |
| `residual_heat_rate_per_depth` | (N,) | 절점, A*T-rhs | W/m |
| `prescribed_node_ids` | (D,) | 정렬·중복 없는 지정 정수 ID | (구조) |
| `prescribed_temperature` | (D,) | 대응하는 지정값 | K |
| `outward_prescribed_heat_rate_per_depth` | (N,) | 절점, G; 경계 layout만 | W/m |
| `ambient_convective_heat_rate_per_depth` | (N,) | 절점, B; 경계 layout만 | W/m |
| `outward_convective_heat_rate_per_depth` | (N,) | 절점, C; 경계 layout만 | W/m |
| `applied_heat_rate_per_depth` | (N,) | 절점, fQ+B-G; 경계 layout만 | W/m |
| `outward_radiative_heat_rate_per_depth` | (N,) | 절점; 비어 있지 않은 `radiation`이 있을 때만 | W/m |
| `outward_natural_convective_heat_rate_per_depth` | (N,) | 절점; 비어 있지 않은 `natural_convection`이 있을 때만 | W/m |

Robin만으로 고정하면 두 지정 배열의 shape은 (0,)이며 node ID는 정수입니다.
전체 residual은 위 A와 rhs를 사용합니다. 소비자는 `allow_pickle=False`로 읽고
format/layout, 단위, shape, 유한한 수치 타입과 metadata를 검사해야 합니다. 누락된 경계
필드에 임의의 0을 채우면 안 됩니다. Summary에는 `field_units`(구조 배열은 단위 없음),
`field_locations`, `field_shapes`, `field_components`, `diagnostics`, `defaults_applied`,
`resolved_inputs`, `{"value", "unit"}` 꼴의 경계 매핑, 고정 절점 수, 온도 극값,
`timing.wall_time`이 있습니다. NPZ에는 scalar `result_format`, `field_layout`,
`metadata_json`도 저장하며 metadata JSON은 summary와 같습니다. Python object 배열은 없습니다.

경계 layout의 열수지 값(각각 `{"value", "unit"}`)은 `generated_heat_rate_per_depth`,
`outward_prescribed_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`,
`outward_reaction_heat_rate_per_depth`, `outward_heat_rate_per_depth`,
`heat_rate_imbalance_per_depth`, `relative_conservation_residual`,
`maximum_residual_heat_rate_per_depth`입니다. 부호 있는 불균형은 전체 외향 열량에서 열원을
뺀 값입니다. 수용된 실행의 `relative_conservation_residual`은 큰 메시에서 1e-10을 넘을 수 있습니다. 열수지가 그 합 자체의 반올림 바닥도 허용하기 때문입니다([정상 2D 열](../galerkin/thermal_steady2d.md#한계)). 정규화 값은 그 절댓값을 절점 열원·반력·G·C 기여의 절댓값 합으로 나누며 양의
부동소수점 하한을 사용합니다. 잔차 최대값은 W/m 차원량이며 자유 절점이 없으면 0입니다. 경계
layout은 기본 layout의 `relative_residual`을 게시하지 않습니다. K만 사용하는 정규화는 Robin
엔진의 guard가 아닙니다. Summary 검사가 엔진의 원래 물리 residual·열수지 guard나 독립 수용을
대체하지 않습니다.

## 복사와 자연대류

`thermal.steady2d`(이 직사각형 경로, [영역 경로](thermal_regions2d.md#복사와-자연대류)와 그 축대칭 꼴)와
[`thermal.steady3d`](thermal_steady3d.md#키)는 경계 키 두 개를 더 받습니다. 각각 변(여기서는
left/right/bottom/top)이나 경계 이름을 객체 하나에 대응시킵니다.

| 키 | 필드 | 값 | 기본값 |
| --- | --- | --- | --- |
| `radiation` | `emissivity` | [0, 1]의 JSON 수 | 필수 |
| `radiation` | `ambient_temperature` | 0 K 초과, 예: `"300 K"`, `"25 degC"` | 필수 |
| `natural_convection` | `heat_transfer_coefficient` | h_ref >= 0, 예: `"5 W/(m^2 K)"` | 필수 |
| `natural_convection` | `ambient_temperature` | 0 K 초과 | 필수 |
| `natural_convection` | `reference_temperature_difference` | ΔT_ref > 0, K 단위(`degC`는 거부) | `"1 K"` |
| `natural_convection` | `exponent` | n, [0, 1]의 JSON 수 | 0.25 |

복사 경계에서는 면적당 ε σ (T⁴ − T∞⁴)의 열이 나갑니다. T∞의 넓은 주변을 마주한 회색면이며, 면 사이 형상계수는
없습니다. 자연대류 경계는 면적당 h (T − T∞)를 잃고

```text
h = h_ref * (|T - T∞| / ΔT_ref)^n
```

입니다. 곧 h_ref는 온도 차가 ΔT_ref일 때의 계수이며, n = 1/4은 층류 자연대류입니다. galerkin은
h0 = h_ref / ΔT_ref^n을 받습니다(`natural_convection={tag: (h0, T∞, n)}`). ΔT_ref가 1 K이면 h0은 정확히
h_ref입니다. 온도는 galerkin의 Newton 반복으로 비선형 수지를 풉니다. 두 항과 같은 경계의 `convection`,
`inward_heat_flux`는 한 번의 풀이에서 더해집니다. 빈 객체는 키가 없는 것과 같습니다.

단위: `emissivity`와 `exponent`는 무차원 수입니다. `"0.5"` 같은 문자열은 `E-UNIT-UNKNOWN`으로, `"50 %"`는
`E-UNIT-NOT-ACCEPTED`로 거부합니다. 온도는 `degC`와 `°C`를 정확히 읽습니다(`"25 degC"`는 298.15 K). 섭씨
온도 차는 거부합니다(`E-DEGC-NOT-ABSOLUTE`). `W/(m^2 K)`와 `W/(m^2*K)`는 같게 읽습니다.

거부하는 것, 각각 그 키의 경로에서:
- [0, 1] 밖의 방사율이나 지수, 음의 계수, 0 K 이하의 주변 온도나 고정 온도(`E-DOMAIN`, 판독기의 물리량
  범위가 거부), 0 K 이하의 `reference_temperature_difference`(`E-DOMAIN`, `must be > 0`)
- `prescribed_temperature` 이름이기도 한 이름, 또는 3D 경로에서 고정 이름이 붙든 면을 고르는 이름(메시에서 확인,
  `E-CONTRACT`, `convection`과 같음)과 모르는 이름(같은 경로에서
  모르는 `convection` 이름과 같은 코드·경로·문구)
- 지정 온도가 없을 때 온도를 붙드는 키가 없음: `convection`이나 `natural_convection`의 양의
  `heat_transfer_coefficient`, 또는 양의 `emissivity`(`physics.<n>.prescribed_temperature`에서
  `E-KEY-MISSING`, 문구가 세 키를 부름)
- 축대칭 경로에서 대칭축 위의 두 키, 값이 0이어도(그 키에서 `E-CONTRACT`, `convection`처럼: 축은 자연
  정칙성을 가짐)
- 수렴하지 않는 Newton 풀이(`physics.<n>`에서 `E-DOMAIN`, galerkin의 문장과 Newton 반복 횟수를 밝히고 복사·자연대류
  값과 온도를 확인하라고 함)

과도 종류는 이 키를 받지 않습니다(`E-KEY-UNKNOWN`). Studio의 열 양식은 이 변경에 들어 있지 않습니다.

이 경로에서 비어 있지 않은 키는 `thermal.steady2d-result-v5`와 배치 `thermal2d-p1-node-cell-boundary-v4`를
냅니다. 경계 배치에 더해 입력(`radiation`, `natural_convection`, 기본값 채움), 열수지 값
`outward_radiative_heat_rate_per_depth`와 `outward_natural_convective_heat_rate_per_depth`(W/m, 몸체 밖이 양수),
같은 이름의 (N,) NPZ 배열을 담습니다. 두 열률은 `outward_heat_rate_per_depth`, 불균형, 정규화 결손에 모두
들어갑니다. 키가 없는 문서는 v3나 v4 그대로입니다. Studio 열 경로는 이런 문서를 실행하고 결과를 payload 형식
`studio-thermal-steady-v3`(평면 영역은 `studio-thermal-steady-regions-v3`)로 보내며, 비어 있지 않은 키의 열률 배열을
담습니다. 페이지는 그 배열을 검사하지만 아직 그리지 않습니다([Studio의 정상 열](thermal_studio.md)). 빈 객체는 키가
없는 것과 같습니다.
`export_fields`는 배치를 이름을 밝혀 거부합니다: `layout '<layout>' holds radiation and natural convection heat
rates; its VTU export is not supported yet: read them from fields.npz`.

### 문서 경로의 검증

결과 전에 등록했습니다.
`tests/simcase/test_thermal_radiation_natural_convection.py`(시험 56개)에 있습니다. 두 항의 물리는 galerkin에서
닫힌 해와 비교해 검증하며, 여기의 검사는 문서 경로만 다룹니다.

| 검사 | 내용 | 결과 |
| --- | --- | --- |
| B1 | 직사각형, 영역, 축대칭, 3D 경로에서 복사, 자연대류, 둘 다와 대류: 온도, 열률, Newton 잔차가 같은 메시와 값으로 galerkin을 직접 부른 것과 같음 | 12개 모두 `np.array_equal` |
| B2 | 읽기, 쓰기, 읽기가 문서를 유지함 | 4개 경로에서 같음 |
| B3 | 저장소의 모든 문서가 전과 같은 수용, 코드, 경로, 문구, 정규 해시로 읽힘. 새 키가 없는 예제 결과는 시간 외에 바이트까지 같음. 슬롯 표는 두 정상 종류에서만 바뀜 | 문서 154개와 예제 결과 7개 불변. 슬롯 표: 20줄, steady2d와 steady3d만 |
| B4 | 단위 표기: `"50 %"`, `"0.5"`, 0.5, `"25 degC"`/`"25 °C"`, ΔT_ref로 `"1 degC"`와 `"1 K"`, `W/(m^2 K)`와 `W/(m^2*K)` | 위와 같음. 298.15 K 정확 |
| B5 | 위의 거부, 고정 이름이 붙든 면을 고르는 3D 이름(메시에서 확인), Newton 실패(반복 한도를 0으로 강제), 과도 종류 | 위의 코드와 경로 |

두 항과 대류를 함께 준 예제 실행의 보존 잔차는 1.0e-14(직사각형), 3.9e-12(영역), 3.8e-16(축대칭),
1.4e-16(3D)로 1e-10 기준 안입니다. 시험 하나는 등록 뒤에 더했습니다. 빈 `radiation`이나 `natural_convection` 객체가
2D 실행을 `AttributeError`로 멈추게 했습니다(이 페이지를 쓰다가 찾음). 이제 네 경로 모두에서 그 키가 없는 문서와
같은 형식, 요약 키, 온도를 냅니다.

## 형상·수명·검증 한계

유한한 좌표만으로 side를 구분할 수 있다고 보장하지 않습니다. Helper는 축별
절대 좌표와 extent 중 큰 값에 machine eps의 64배를 곱한 tolerance를 사용합니다.
Tolerance가 extent의 절반에 도달하거나 side-edge 분류가 겹치거나 직사각형이
불완전하거나 node/edge tag가 잘못되면 거절합니다. Dirichlet identity는
가까운 내부 절점도 포함할 수 있는 넓은 좌표 mask 대신 검증된 외곽 edge 끝점에서
얻습니다. 큰 원점·아주 짧은 edge는 좌표 정밀도 부족으로 거절할 수 있습니다.
형상 guard를 완화하는 대신 더 작은 좌표 원점을 선택하세요.

Runtime은 입력 문서를 복사·검증해 선언된 단위 scale을 즉시 복구하고,
canonical JSON, 메시 절점·삼각형과 지정 데이터를 캡처합니다.
Summary/save는 검증 전에 문서 값을 비교하고 정규화 후 다시 검사합니다.
기본 필드를 삭제한 변경을 검증 과정의 기본값 복원으로 숨길 수 없습니다.
Name/results 변경은 거절하며 키 순서만 바뀐 것은 무관합니다.
메시·지정 배열은 캡처한 값·dtype과 같아야 합니다. 출력 옵션은 실행 전에
정하세요. 저장 model은 해당 계산을 설명하며 caller 원래 문서 변경은 격리됩니다.

Raw 실수 수치·유한성 검사는 문서·메시 snapshot 검사보다 먼저 수행합니다.
따라서 다른 입력도 변경됐더라도 비유한 raw 값 자체를 먼저 거절합니다.
Fields 비활성화 시에도 snapshot 검사가 raw 검증을 우회하지 않습니다.
이는 일관성 검사이며 암호학적 인증·권한 검증이 아닙니다.
노출된 모든 result 객체를 동결하거나 caller가 바꾼 유한 해를 독립적으로
다시 풀어 인증하지 않습니다. Run/capture/save 중 동시 변경은 지원하지 않습니다.

저장은 [새 출력 소유권 계약](thermal_steady2d.md#출력-소유권과-실패)을
유지합니다. 새 대상에 `.incomplete`, `model.json`, UTF-8 `log.txt`,
선택적 `fields.npz`를 쓰고 `summary.json`을 마지막에 씁니다.
`save_fields=false`는 NPZ만 생략하며 raw 유한성·shape·연결 정보·CCW와
유한 JSON 검사를 생략하지 않습니다. 전체 해는 메모리에 유지됩니다.
비유한 reduction/JSON은 NaN/Infinity로 내보내지 않고 거절합니다.
저장·정리 전체에 caller 독점이 필요하며 check/use 교체 race,
원자적 게시·crash rollback은 보장 밖입니다. Windows hard-link 기능과
실제 Windows/macOS 실행은 별도로 평가해야 합니다. 기존 소유권 실패도
근거로 보존합니다.

n8/16/32/64 마지막 두 구간의 온도 L2 차수 >=1.8, flux 차수 >=0.9,
정규화 residual·열수지 1e-10, SI 상사성 1e-9를 유지합니다. 기존 구적과 독립
음성 대조는 별도 gate입니다. 상수 JSON 경계 데이터로 sine/callback MMS를
직렬화하지 않습니다. 시험 선언·helper 진단·공개 API/CLI·설치 소비자·정확 CI는
서로 다른 근거 단계입니다. Linux 결과로 Windows/macOS 수용을 입증하지 않습니다.
