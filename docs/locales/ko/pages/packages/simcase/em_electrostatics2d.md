# 2D 정전기 문서(`em.electrostatics2d`)

[English original](../../../../../packages/simcase/em_electrostatics2d.md)

`em.electrostatics2d`는 버전 1 구성 요소 하나의 재료 영역에서, 선형 유전체 안에 정해진 전위로 묶인 도체들의
정전기 전위를 풉니다. 구성 요소는 `2d`(깊이 1 m당, 구성 요소의 `depth`에 대한 합계 포함) 또는
`axisymmetric`((r, z), 회전 전체 합계)입니다. 풀이는 1차(P1) 삼각형에서 galerkin의
[`solve_electrostatics`](../galerkin/electrostatics.md)(축대칭은 [2πr 형식](../galerkin/electrostatics_axisymmetric.md))이며,
자유 전하 없이 `−div(ε0 εr grad V) = 0`입니다.

```json
{
  "openphysics": "0.3",
  "name": "Parallel-plate capacitor with two dielectric layers",
  "geometry": {"version": 1, "components": {"capacitor": {
    "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
    "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2},
    "background": {"material": "air"},
    "features": [{"name": "substrate", "type": "rect", "x": 0, "y": 0, "w": 4, "h": 1,
                  "material": "substrate"}]}}},
  "materials": {"air": {"relative_permittivity": 1}, "substrate": {"relative_permittivity": 4.4}},
  "physics": {"field": {
    "type": "em.electrostatics2d",
    "prescribed_electric_potential": {"bottom": "0 V", "top": "5 V"}}},
  "mesh": {"element_size": "0.25 mm"}
}
```

이것은 `examples/simcase/em_electrostatics_two_layer_capacitor.json`이고,
`examples/simcase/em_electrostatics_coax_axisymmetric.json`은 축대칭 구성 요소의 동축 축전기 한 구간(안쪽 반지름
1 mm에 1 V, 바깥 반지름 2 mm에 0 V)입니다.

## 입력

- **형상**: 버전 1 구성 요소 하나, `2d` 또는 `axisymmetric`, 배경 재료(유전체) 필수. 빈 특징(`material: null`)은
  구멍이며, 그 테두리가 경계 `outer`입니다. 이름을 주면 전극입니다. 메시는 열 문서의 영역 메시입니다
  (`mesh.element_size`, `minimum_angle`, `controls`).
- **재료**: 로컬 레코드 또는 `"physmat:vacuum"`. 영역별 `relative_permittivity`는 실수이고 0보다 커야 하며, 기본값
  1(진공)입니다. 정적·무손실 풀이이므로 복소 유전율은 거부합니다.
- **`prescribed_electric_potential`**(이름 하나 이상): `{경계: 볼트}`. 이름 하나가 도체 하나이며, 그 메시 변의
  절점들을 그 전위로 묶습니다. 요약이 도체마다 전하를 줍니다. 경계 이름은 영역의 변, `boundary_tags` 태그,
  `outer`, 바깥 경계 선택입니다.
- 어떤 이름도 갖지 않은 경계는 **절연**(법선 전기 변위 D가 0)이며, 각각을
  `physics.<n>.prescribed_electric_potential.<경계>`에서 `I-DEFAULT-BOUNDARY`로 알립니다.
- 축대칭 구성 요소에서 대칭축은 경계가 아니며(정칙성이 자연 조건), 이름 `axis`는 거부합니다.

## 예제: 회로 기판 배선의 임피던스

[`em_electrostatics_board_trace.json`](../../../../../../examples/simcase/em_electrostatics_board_trace.json)은 1.6 mm FR-4(비유전율 4.4) 위의 폭 3 mm,
두께 0.035 mm 배선이고 아래가 접지입니다. **손실이 없는 이런 선로의 임피던스는 두 번 실행하면 나옵니다.** 한 번은 그대로, 한 번은 모든
`relative_permittivity`를 1로 둡니다. 1 V에서 `signal`의 전하가 1 m당 정전 용량 C와 C₀입니다. 그러면

Z₀ = 1 / (c √(C C₀)), 유효 비유전율 = C / C₀, 신호 속도 = c / √(C / C₀), c = 299,792,458 m/s.

| 폭 | C | C₀ | Z₀ | 유효 비유전율 | Hammerstad 식의 Z₀(두께 없는 배선) |
|---:|---:|---:|---:|---:|---:|
| 2 mm | 95.5 pF/m | 30.0 pF/m | 62.3 Ω | 3.18 | 63.6 Ω |
| 3 mm | 121.5 pF/m | 36.9 pF/m | 49.8 Ω | 3.29 | 50.8 Ω |
| 4 mm | 147.1 pF/m | 43.6 pF/m | 41.7 Ω | 3.38 | 42.5 Ω |

요소를 절반으로 줄이면 3 mm 배선이 49.9 Ω입니다. 실행이 쓰는 최대 전기장은 이런 값이 아닙니다. 배선의 날카로운 꼭짓점에 있고, 그곳의 전기장에는
끝이 없어 요소 크기를 1, 1/2, 1/4로 하면 5.6, 8.7, 12.0 kV/m입니다. [`sipi` 패키지](../sipi/overview.md)는 이것과 손실을 Python 호출 한 번으로 구합니다.

- **도체는 빈 곳으로 그리십시오.** `"material": null`로 두고 `selections`에서 테두리에 이름을 붙입니다: `{"signal": {"boundary": "trace"}}`.
- **배선이 둘이면 이름도 둘이어야 합니다.** `outer`는 모든 빈 곳의 테두리를 한 전위로 묶은 것입니다. 둘 이상을 묶고 있으면 실행이 알립니다.
- 바깥 변은 배선 폭과 기판 두께의 몇 배 떨어뜨리고 0 V로 두십시오.

## 공유 절점: `prescribed_electric_potential`의 순서가 정함

**두 이름이 함께 갖는 절점은 문서에 먼저 적힌 이름의 전위를 받고**, 뒤의 도체는 그 절점을 뺍니다. 이웃한 변의
두 전극이 만나는 모서리가 그런 절점입니다. galerkin은 절점을 공유하는 두 도체를 거부합니다. 요약의
`corner_nodes_taken_from`은 이름마다 다른 이름이 가져간 절점 수를 알려 줍니다(`left`를 먼저 적으면
`{"bottom": {"left": 1}}`). simcase는 JSON 객체를 읽고 쓸 때 키 순서를 지킵니다. 이 규칙은 모서리에만
씁니다. 변과 그 위의 선택처럼 메시 변을 함께 갖는 두 이름은 같은 전위가 아니면 거부합니다.

두 이름의 **전위가 같으면** 함께 갖는 절점의 전하를 그곳에 닿은 변의 길이에(축대칭 구성 요소에서는 길이 × 2πr에)
비례해 둘에 나눕니다. 한 절점에서 셋 이상이 만나고 그중 하나의 전위가 다르면 나누지 않고 먼저 적힌 이름에 모두 셉니다. 2026-12-23까지는 먼저 적힌
이름에 모두 세어, 나란한 같은 전극 둘이 0.25 mm 요소에서 8.85와 6.38 pC/m로 나왔고, 이제는 7.61과 7.61 pC/m입니다. 합은 바뀌지
않았습니다.

**`W-POTENTIAL-JUMP`.** 전위가 다른 두 이름이 절점을 함께 가지면 순서는 거의 상관없지만 전하에 극한이 없습니다. 각 θ인
모서리 옆에서 D가 ε V/(θ r)이므로, 요소를 반으로 줄일 때마다 이름마다의 전하가 깊이 1 m당 (ε V/θ) ln 2만큼 커집니다(직각에서
2 ε V/π · ln 2). 그때 전하, 저장 에너지, 가장 큰 |E|는 메시의 값이며, 나중에 적은 이름에 이 경고가 붙습니다. 두 전극 사이에
틈을 두거나, 모서리에서 떨어진 전극의 전하를 쓰세요. 전위가 같거나 틈이 있으면 경고가 없습니다. 대칭축 위의 공통점은 전하가
유한하므로 역시 경고가 없습니다. 다만 축 위의 그런 점에서도 가장 큰 |E|는 1/h로 커지므로, 그곳에서 떨어진 값을 쓰세요.

## 문서에서 받지 않는 것

galerkin 풀이는 문서보다 많은 것을 받습니다. 다음 키는 이름으로 거부합니다(`E-CONTRACT`): `free_charge_density`,
`element_order`(P1만), `open_boundary`, `capacitance_matrix`. 이것들은 `galerkin.electrostatics`를 직접 쓰세요.

## 거부

풀기 전: `prescribed_electric_potential` 없음(`E-KEY-MISSING`), 모르는 경계 이름(`E-SELECTION-UNKNOWN`), 대칭축,
내부 선택, 복소(`E-VALUE-FORM`) 또는 0 이하(`E-DOMAIN`) 유전율, 로컬도 `"physmat:vacuum"`도 아닌 재료
(`E-MATERIAL-UNKNOWN`), 빈 배경, 평면 형상 블록, `{"type": "single"}` 아닌 연구, `results.plots`. 메시 뒤: 메시 변이
없는 이름(`E-SELECTION-UNKNOWN`), 모든 절점을 앞 이름이 가진 이름, 그리고 galerkin 자체 거부를 `physics.<n>`에서
그 말 그대로(`E-CONTRACT`).

## 결과

`result_format` `em.electrostatics2d-result-v1`, `field_layout` `em-electrostatics2d-p1-v1`(평면) 또는
`em-electrostatics-axisymmetric-p1-v1`. `fields.npz`:

| 배열 | 모양 | 단위 / 뜻 |
|---|---|---|
| `node_coordinates` | (N, 2) | m; (x, y) 또는 (r, z) |
| `triangles`, `triangle_regions` | (M, 3), (M,) | 연결; 영역 번호(요약의 `region_names`) |
| `electric_potential` | (N,) | 절점의 V |
| `electric_field` | (M, 2) | 삼각형별 V/m |
| `electric_flux_density` | (M, 2) | 삼각형별 C/m²(D = ε0 εr E) |
| `relative_permittivity` | (M,) | 삼각형별 |

요약은 도체별 절점 수와 전위, `corner_nodes_taken_from`, 전위 최소·최대, 가장 큰 |E|, 도체별 전하와 저장
에너지를 줍니다. 평면 구성 요소는 `charge_per_depth`(C/m)와 `stored_energy_per_depth`(J/m), 그리고 구성 요소
깊이에 대한 `charge`(C)와 `stored_energy`(J), 축대칭은 회전 전체의 `charge`와 `stored_energy`입니다. 두 도체의
정전 용량은 전하를 전위차로 나눈 값입니다. Studio는 이 문서를 열지 않습니다.

## 경고: 거친 메시

**`W-FIELD-RESOLUTION`**(`mesh.element_size`): 메시 때문에 도체의 전하나 저장 에너지가 2 %보다 많이 틀린다고 어림될 때 나옵니다. 어느 것이 얼마나 틀리는지와 쓸 요소 크기를
적으며, 제 크기를 따로 가진 도형이 있으면 그것의 크기도 적습니다. `--strict`는 3으로 끝납니다. 판단을 마쳤으면 까닭을 적으십시오:
`"accept": {"W-FIELD-RESOLUTION": "비만 중요함"}`. 요약의 `estimated_mesh_error`(상대값)와 `estimated_mesh_error_of`에 가장 큰 어림이 있습니다.

- 어림은 [준정전](em_electroquasistatic2d.md#경고)의 것과 같습니다. 두 풀이의 오차를 곱하며, 둘째 풀이는 그 도체만 1 V인 것입니다. 한계가 아니라 어림입니다. 같은 종류에서
  가장 큰 값의 0.5 %보다 작은 값과 한 점의 장은 판단하지 않습니다.
- 큰 부분들이 서로 지워지는 전하는 작고 상대 오차가 큽니다. 어림은 구한 값에 대한 비이고, 그때는 구한 값 자체가 훨씬 클 수 있습니다.

## 검증(2026-12-16)

구현 전에 등록, `tests/simcase/test_em_electrostatics2d.py`.

| 검사 | 결과 |
|---|---|
| E1: `run`이 넘긴 메시에서 시험 자신의 인자로 부른 galerkin 직접 호출과 비교; 전위, E, D, εr, 전하의 SHA-256 | 같음: 배포 문서 둘 |
| E2: P1이 정확히 갖는 닫힌 해, 각 척도의 1e-10: 2층 평행판 축전기(절점 전위, 깊이당 전하 V0 W / (d1/(ε0ε1) + d2/(ε0ε2)), 에너지, 깊이 합계); 공유 모서리, 두 키 순서 | 충족 |
| E3: 동축 축전기(a = 1 mm, b = 2 mm, L = 4 mm, εr = 4)와 Q = 2π ε0 εr L V0 / ln(b/a), V = V0 ln(b/r)/ln(b/a): h = 0.05 mm에서 \|ΔQ\|/Q ≤ 1e-3, 최대 \|ΔV\| ≤ 1e-3 V0; 차수 ≥ 1.8 | 충족: \|ΔQ\|/Q 0.2, 0.1, 0.05 mm에서 6.4e-4, 1.6e-4, 4.0e-5(차수 2.00); 0.05 mm에서 최대 \|ΔV\|/V0 8.9e-5 |
| E4: 위 거부 각각, 코드와 경로, 엔진 호출 없음 | 충족 |
| E5: `save`가 `summary.json`, `model.json`, `log.txt`, `fields.npz`를 쓰고, 같은 디렉터리에 두 번째 저장은 거부 | 충족 |

검증하지 않음: Studio, VTU 내보내기, 설치된 휠, macOS와 Windows.

메시 경고. 새 씨앗에서 재기 전에 등록했습니다(2026-12-24). `tests/simcase/test_static_mesh2d.py`. 무작위 문서 150개로 절반은 축대칭이며, 유전체 하나와 전극 한둘이 있고, 요소는 가장 작은 변의
0.15~2배입니다. 참값은 요소를 1/4과 1/8로 줄인 값에서 외삽했습니다. 경고를 만들기 전에는 5 % 넘게 틀린 문서 20개 가운데 20개가 말이 없었습니다.

| 확인 | 등록 기준 | 측정 | 판정 |
|---|---|---|---|
| 5 % 넘게 틀렸는데 알리지 않은 문서 | 5 % 이하 | 27개 중 0 | 충족 |
| 1 % 안에서 맞았는데 알린 문서 | 5 % 이하 | 31개 중 0 | 충족 |
| 1 % 넘게 틀린 양에서 어림이 오차의 0.5~2배 | 85 % 이상 | 383개 양 중 382, 가운데 값 1.12 | 충족 |
| 알려 준 요소 크기에서 5 % 안 | 95 % 이상 | 80개 중 79. 하나는 7.3 % 틀림 | 충족 |
| 검사 시간 / 풀이 시간, 전극 한둘, 가운데 값 | 1 이하 | 0.81, 최대 1.75 | 충족 |
| 배포한 문서, 배열 | 조용함, 같음 | 조용함, 비트까지 같음 | 충족 |

1~5 % 틀린 문서는 92개 가운데 54개에서 알렸습니다. 검사는 전극 하나를 뺀 나머지마다 행렬을 인수분해하므로, 전극이 하나에서 넷인 독립 검토에서는 가운데 값이 풀이의 1.34배, 최대 3.6배였습니다.

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.
