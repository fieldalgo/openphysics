# 3D 정전기 문서(`em.electrostatics3d`)

[English original](../../../../../packages/simcase/em_electrostatics3d.md)

`em.electrostatics3d`는 버전 1 `3d` 구성 요소 하나에서, 선형 유전체 안에 정해진 전위로 묶인 도체들의 정전기
전위를 풀고, 원하면 그 도체들의 맥스웰 정전 용량 행렬을 줍니다. 풀이는 1차(P1) 사면체에서 galerkin의
[`solve_electrostatics_3d`와 `capacitance_matrix_3d`](../galerkin/electrostatics_3d.md)이며, 자유 전하 없이
`−div(ε0 εr grad V) = 0`입니다. 전하는 C, 저장 에너지는 J, 행렬은 F입니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Spherical capacitor",
  "geometry": {"version": 1, "components": {"capacitor": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -15, "xmax": 15, "ymin": -15, "ymax": 15, "zmin": -15, "zmax": 15},
    "background": {"material": null},
    "features": [
      {"name": "shell", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 10, "material": "ptfe"},
      {"name": "core", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 5, "material": null}]}}},
  "materials": {"ptfe": {"relative_permittivity": 2.1}},
  "physics": {"field": {
    "type": "em.electrostatics3d",
    "prescribed_electric_potential": {"core": "1 V", "shell": "0 V"},
    "capacitance_matrix": {"ground": ["shell"]}}},
  "mesh": {"element_size": "1 mm"}
}
```

이것은 `examples/simcase/em_electrostatics3d_spherical_capacitor.json`입니다. 반지름 5 mm의 빈 구(안쪽 도체,
그 벽은 특징 id `core`로 부름)와 바깥 구면(`shell`) 사이의 PTFE 껍질입니다.
`examples/simcase/em_electrostatics3d_layered_plate.json`은 `meshine.extrude` 경로의 10 mm × 10 mm 2층 유전체
평행판 축전기입니다.

## 입력

- **형상**: 버전 1 `3d` 구성 요소 하나, [`thermal.steady3d`](thermal_steady3d.md)의 경로로 메시합니다. 슬래브 `layers`
  특징 하나뿐이면 `meshine.extrude`(태그 `z0`, `z1`, `left`, `right`, `bottom`, `top`), 그 밖은 meshloom(상자,
  프리즘, 원기둥, 구; 실험적)입니다. 빈 특징(`material: null`)은 구멍이며, 특징 id를 이름으로 주면 그 벽이 속이 찬
  도체입니다. `mesh.element_size`는 필수입니다.
- **재료**: 로컬 레코드 또는 `"physmat:vacuum"`. `relative_permittivity`는 재료마다 0보다 큰 실수 하나, 기본값
  1(진공)입니다. 정적·무손실·등방 풀이이므로 복소 유전율과 텐서는 거부합니다.
- **`prescribed_electric_potential`**(이름 하나 이상): `{경계: 볼트}`. 이름 하나가 도체 하나이며, 그 이름이
  고르는 바깥 면들의 절점입니다(영역의 면이나 태그, meshloom 경로에서는 특징 id나 부분 이름). 요약이 도체마다
  전하를 줍니다.
- 어떤 이름도 갖지 않은 바깥 면은 **절연**(법선 전기 변위 D가 0)이며, 그런 면이 있는 메시 태그마다
  `physics.<n>.prescribed_electric_potential.<태그>`에서 `I-DEFAULT-BOUNDARY`로 알립니다.
- **`capacitance_matrix`**(선택): `{"ground": [이름, ...]}`. 접지 이름은 `prescribed_electric_potential`의
  이름이며 0 V 기준이 됩니다. 행렬의 도체는 나머지 이름들이며, 적힌 순서를 따릅니다. 열 `j`는 도체 `j`를 1 V,
  다른 도체와 접지를 0 V로 둔 풀이이고, 성분 `(i, j)`는 도체 `i`의 전하입니다.
  `prescribed_electric_potential`에 적은 전위는 행렬에 들어가지 않습니다. 풀이와 행렬은 분해 하나를
  함께 쓰므로, 행렬을 함께 구해도 풀이만 할 때보다 조금 더 걸릴 뿐입니다.
- **`solver`**(선택): `"direct"`(기본값) 또는 `"amg-pcg"`. 뒤의 것은 galerkin의
  [반복 풀이](../galerkin/electrostatics_3d.md#반복-풀이-amg-pcg)이며 `galerkin[amg]`가 필요하고, 절점 한도를 100,000개에서
  1,500,000개로 올립니다. 그보다 훨씬 먼저 `mesh.element_count_limit`(문서에 적지 않으면 사면체 600,000개)이
  메시를 막으므로, 큰 문서에서는 그 값도 올려야 합니다. 100,000개까지는 받아들여지지 않은 반복을 분해로 풀고, 출력과 요약에 그렇게 적습니다.
  그보다 크면 거부합니다. 이 키가 없는 문서의 답은 전과 비트까지 같습니다.

## 공유 절점: `prescribed_electric_potential`의 순서가 정함

[2D](em_electrostatics2d.md)와 같이 **두 이름이 함께 갖는 절점은 먼저 적힌 이름의 전위를 받고**, 뒤의 도체는
그 절점을 뺍니다(galerkin은 절점을 공유하는 도체를 거부합니다). 요약의 `corner_nodes_taken_from`이 이름마다 그런
절점 수를 셉니다. 자기 절점이 하나도 남지 않은 이름은 거부합니다. 메시 면을 함께 갖는 두 이름은 같은
전위가 아니면 거부합니다. 두 이름이 같은 전위로 함께 갖는 절점의 전하는 그곳에 닿은
면의 넓이에 비례해 둘에 나눕니다(2026-12-23까지는 먼저 적힌 이름에 모두 셈).

나누기에 등록한 기준은 거울 대칭인 두 단자의 값이 0.1 % 안에서 같은 것이며, 2D에서는 충족합니다(최대 7e-5). 3D에서는
**등록했으나 미충족**입니다. 거울 대칭인 두 전극이 0.25 mm에서 0.46 %, 0.125 mm에서 0.28 % 다릅니다(전에는 27 %와 9 %).
사면체 메시 자체는 거울 대칭이 아닙니다.

**`W-POTENTIAL-JUMP`**([2D](em_electrostatics2d.md)와 같음): 전위가 다른 두 이름의 면이 모서리를 함께 가지면, 요소가 작아질수록
전하가 끝없이 커지고 저장 에너지와 가장 큰 |E|도 그렇습니다. `capacitance_matrix`는 적은 전위와 상관없이 도체들을 1 V 차이로
두므로, 행렬의 도체끼리 또는 도체와 접지가 모서리를 함께 가지면 `capacitance_matrix`에 경고가 붙습니다. 꼭짓점 하나만 함께
가지면 전하가 유한하므로 경고가 없습니다.

## 문서에서 받지 않는 것

다음 키는 이름으로 거부합니다(`E-CONTRACT`). 이것들은 galerkin을 직접 쓰세요: `free_charge_density`,
`element_order`(P1만), `open_boundary`와 `plane`([열린 공간 풀이](../galerkin/electrostatics_3d_open.md)),
`reference_electric_potential`, 물리 항목 안의 `relative_permittivity`. 내부 면(두께 0인 판)은 도체로 받지
않습니다. 이름은 바깥 면을 골라야 합니다.

## 경고: 거친 메시

**`W-FIELD-RESOLUTION`**(`mesh.element_size`): 메시 때문에 도체의 전하, 정전 용량 행렬의 항, 저장 에너지 가운데 하나가 2 %보다 많이 틀린
것으로 어림될 때 납니다. 메시지는 무엇이 얼마나 틀렸는지와 요소 크기를 적고, 크기를 따로 정한 모양이 있으면 그 크기도 하나씩 적습니다. `--strict`는 3으로
끝납니다. 판단한 뒤에는 까닭을 적으세요. `"accept": {"W-FIELD-RESOLUTION": "only the ratio of two charges counts"}`.
어림하는 방법은 [준정전](em_electroquasistatic2d.md#경고)과 같습니다. 풀이의 오차와, 도체 하나만 1 V인 풀이의 오차를 곱합니다.

- **절연된 면 위의 납작한 전극**: 전극의 가장자리에서 전기장이 무한대이고, 어림은 실제 오차의 절반쯤입니다(아래 표본에서 0.28~0.91배). 그 표본에서는 3.5 %까지 틀린 것을
  알리지 못했고, 이런 문서 204개의 독립 검토에서 어림이 가장 큰 오차의 0.43배 이상이었으므로 4.7 %쯤까지는 그럴 수 있습니다. 권한 요소 크기로 다시 풀어도 오차가 3 %쯤 남을 수 있습니다. 가장자리에 더 작은 요소를 주거나 메시 두 개를 견주세요. 준정전 문서도 같은 어림을 쓰지만
  거기서는 재지 않았습니다.
- 어림일 뿐 한계가 아닙니다. 평평한 면 때문에 굽은 물체의 부피가 달라지는 것은 보지 못합니다. 같은 검토에서 구는 3.9 %까지 틀린 것을 알리지 못했고, 5 % 넘게 틀린 것은 모두 알렸습니다. 같은 종류 가운데 가장 큰 것의 0.5 %보다 작은 항과 한 점의 전기장은
  판단하지 않습니다.
- **드는 시간:** 도체 하나만 1 V인 풀이가 도체마다 필요합니다. 청한 행렬의 열에서 가져오거나, 이미 있는 분해로 풉니다. 직접 풀이의 0.04~0.6배가 걸렸습니다.
- **반복 풀이**(`"solver": "amg-pcg"`) 뒤에 행렬이 없으면 도체마다 한 번 더 반복하되, 잔차 1e-2까지만, 모두 합쳐 풀이 반복 횟수의 3분의 1까지만 합니다. 접지를 뺀 도체가 둘이나 셋이면 충분했습니다.
  일곱이면 메시에 따라 셋이나 넷과 에너지만 판단했습니다. 상대 오차가 가장 큰 작은 전하부터 봅니다. 남은 도체는 **`W-CHARGE-NOT-JUDGED`**가 이름을 대고 `--strict`는 3으로 끝납니다. **`capacitance_matrix`를 청하면** 모두 판단합니다. 절점 17,000~210,000개에서 검사는 행렬이 든 풀이의
  0.09~0.24배, 행렬이 없는 풀이의 0.36~0.53배가 걸렸습니다.
- 전위, 전하, 행렬은 이 검사가 없을 때와 마지막 비트까지 같습니다. 검사하다 메모리가 모자라도 결과는 남고, `estimated_mesh_error_of`에 어림하지 못했다고 적습니다.

## 거부

풀기 전: `prescribed_electric_potential` 없음(`E-KEY-MISSING`), 모르는 경계 이름(`E-SELECTION-UNKNOWN`), 내부 면,
복소나 텐서(`E-VALUE-FORM`) 또는 0 이하(`E-DOMAIN`) 유전율, 로컬도 `"physmat:vacuum"`도 아닌 재료
(`E-MATERIAL-UNKNOWN`), 도체가 아니거나 두 번 적힌 접지 이름, 행렬 도체를 남기지 않는 접지, `3d`가 아닌 구성 요소,
`{"type": "single"}` 아닌 연구, `results.plots`, PyAMG 없는 `"solver": "amg-pcg"`(`E-CONTRACT`). 메시 뒤: 절점 100,000개를 넘는 메시(`mesh.element_size`에서
`E-MESH-COUNT`: 풀이마다 강성 행렬을 분해함; `"solver": "amg-pcg"`이면 1,500,000개), 면을 고르지 못하거나 자기 절점이 없는 이름, 그리고 galerkin 자체
거부를 `physics.<n>`에서 그 말 그대로(`E-CONTRACT`).

## 결과

`result_format` `em.electrostatics3d-result-v1`, `field_layout` `em-electrostatics3d-p1-node-tet-regions-v1`.
`fields.npz`:

| 배열 | 모양 | 단위 / 뜻 |
|---|---|---|
| `node_coordinates` | (N, 3) | m |
| `tetrahedra`, `tetrahedron_regions` | (T, 4), (T,) | 연결; 영역 번호(요약의 `region_names`) |
| `electric_potential` | (N,) | 절점의 V |
| `electric_field` | (T, 3) | 사면체별 V/m |
| `electric_flux_density` | (T, 3) | 사면체별 C/m²(D = ε0 εr E) |
| `relative_permittivity` | (T,) | 사면체별 |
| `capacitance` | (K, K) | F, `capacitance_matrix`가 있을 때만 |

요약은 메시 경로, 영역별 재료·부피·εr, 도체별 절점 수와 전위, `corner_nodes_taken_from`, 전위 최소·최대, 가장 큰
|E|, 도체별 `charge`(C)와 `stored_energy`(J), 메시가 남긴 것으로 어림한 가장 큰 오차
(`estimated_mesh_error`, 상대값)와 그것이 무엇의 오차인지(`estimated_mesh_error_of`), 그리고 `capacitance_matrix`가 있으면 행렬
`capacitance`(`unit` F, `values` `[i][j]`), `capacitance_conductors`, `capacitance_ground`, `matrix_layout`을 줍니다.
`"solver": "amg-pcg"`이면 `solver`도 줍니다. `requested`, `path`(`amg-pcg`, 또는 풀이나 행렬의 한 열이라도 분해했으면
`direct-fallback`), 풀이의 `iterations`와 `last_correction`입니다. Studio의 3D 실행은 이 문서를 받지 않으며(종류로 거부), 헤드리스로
실행합니다(`results.plots` false).

## 검증(2026-12-16)

구현과 측정 전에 등록, `tests/simcase/test_em_electrostatics3d.py`.

| 검사 | 결과 |
|---|---|
| ES3-1: `run`이 쓴 메시에서 시험 자신의 인자로 부른 galerkin 직접 호출과 비교; 전위, E, D, εr, 전하, 저장 에너지, 정전 용량 행렬의 SHA-256 | 같음: 배포 문서 둘(extrude와 builder 경로) |
| ES3-2: 2층 평행판, 10 mm × 10 mm, εr 2인 1 mm 위에 εr 5인 2 mm, P1에서 정확, C = ε0 A / (d1/ε1 + d2/ε2)와 비교: 전하, 균형, 에너지, 1 × 1 행렬(상대 1e-10), 절점 전위(1e-10 V0) | 충족: 2.1e-16, 2.5e-15, 2.3e-15, 2.3e-15; 5.9e-15 V(절점 7,623개) |
| ES3-3: 동심 구 a = 0.5 m, b = 1 m, εr 1, meshloom 중첩 구, C = 4π ε0 εr ab/(b − a)와 비교: h = 0.1, 0.07, 0.05 m 모두에서 부호 있는 오차 > 0; 마지막 두 크기의 차수 ≥ 1.8; 가장 고운 오차 ≤ 2.5e-3; 절점 수가 galerkin 게이트 EC3와 같음; 풀이 전하가 C11과 같고 균형(1e-10) | 충족: +8.58e-3, +3.60e-3, +1.65e-3, 절점 3,701, 9,899, 25,882개(galerkin EC3 값); 차수 2.43, 2.33; 세 크기에 28.5초 |
| ES3-4: 각 거부, 코드와 경로, 엔진 호출 없음 | 충족(15건) |
| ES3-5: `save`가 `summary.json`, `model.json`, `log.txt`, `fields.npz`를 쓰고, 같은 디렉터리에 두 번째 저장은 거부 | 충족 |

메시 경고의 기준은 실행 전에 등록했습니다(2026-12-24). 참값은 요소를 절반과 3분의 1로 줄인 같은 문서에서 얻었습니다.
표본은 상자 안에 도체(구, 상자, 원기둥)가 하나에서 셋 있거나 층을 쌓은 문서 60개와, 절연된 바닥에 납작한 전극이 한둘 있는 문서 40개입니다.

| 검사 | 부피가 있는 도체와 층 | 납작한 전극 |
|---|---|---|
| 전에 말없이 5 %보다 많이 틀린 양이 있던 문서 | 60개 가운데 26개 | 40개 가운데 31개 |
| ESM-1: 그런 문서는 모두 경고함 | 충족: 26개 모두 | 충족: 31개 모두 |
| ESM-2: 모든 양의 오차가 0.5 % 미만인 문서는 경고하지 않음 | 충족: 8개 가운데 0개 | 그런 문서가 없음 |
| ESM-3: 오차가 1 %를 넘는 양의 85 % 이상에서 어림이 오차의 0.5~2배 | 407개 가운데 343개(84.3 %), 중앙값 1.03배: **등록했으나 미충족** | 183개 가운데 74개, 중앙값 0.47배: **등록했으나 미충족** |
| ESM-4: 검사 시간이 풀이 시간 이하 | 충족: 중앙값 0.42배, 최대 0.62배(처음 만들었을 때는 1.6, 1.9배) | 충족: 중앙값 0.32배, 최대 0.55배(1.2, 1.7배) |

첫 표본의 나머지 64개 가운데 60개에서는 어림이 오차의 두 배를 넘었고, 3.2배까지 컸습니다. 가장 큰 오차가 0.9–1.9 %인 문서 10개에도 경고가 났습니다. ESM-3이 납작한 전극에서 어긋난 까닭은, 어림이 전기장이 요소 사이에서 매끄럽다고 보는데 전극 가장자리의 특이한 전기장은 그렇지 않기 때문입니다.

반복 풀이 뒤의 시간은 검사를 빠르게 바꾸기 전에 따로 등록했습니다(납작한 전극 2~7개, 절점 17,000~210,000개, 세 번 돌린 중앙값).

| 검사 | 결과 |
|---|---|
| ESM-5: 반복 풀이 뒤의 검사는 풀이의 0.5배 이하 | 행렬이 있으면 0.09~0.24배. 없으면 전극 둘과 셋은 0.36~0.46배, 일곱은 0.47, 0.51, 0.53배: **등록했으나 미충족** |
| ESM-6: 직접 풀이 뒤에는 1.2배 이하, 절점 17,000개와 73,000개 | 충족: 0.04~0.36배 |
| ESM-7: 1e-2까지만 반복해도 1 %를 넘는 어림이 자기 크기의 10분의 1 넘게 바뀌지 않음, 납작한 전극 문서 40개 | 충족: 어림 92개, 최대 2.6 % |
| ESM-8: 같은 문서는 같은 어림을 비트까지 냄 | 충족: 세 번씩 |

ESM-5가 어긋난 까닭은, 한도가 세는 반복 말고도 요소를 훑는 셈에 시간이 들기 때문입니다. 반복 횟수의 3분의 1은 이 시간을 본 뒤에 골랐습니다. 절반이면 전극 일곱 개에 행렬이 없을 때 풀이의 0.56~0.61배가 걸렸습니다.

ES3-3 오차가 양수라는 것은 정리가 아닙니다. 이산화는 C를 키우지만, 다면체 구는 C를 양쪽으로 당깁니다(안쪽 구가
작아지면 줄고, 바깥 구가 작아지면 늚). 이 기준은 같은 메시에서 잰 galerkin EC3 측정에 기댑니다.

검증하지 않음: Studio, 설치된 휠, macOS와 Windows, 직접 풀이로 절점 26,000개를 넘는 메시.
`"solver": "amg-pcg"`로는 절점 1,347,921개, 행렬 도체 둘의 2층 문서가 저장까지 127초와 134초, 6.6 GiB에 끝났습니다(스레드
하나, 2026-12-23).
