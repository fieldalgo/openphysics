# 3D 준정전 문서(`em.transient_electroquasistatic3d`, `em.electroquasistatic3d`)

[English original](../../../../../packages/simcase/em_electroquasistatic3d.md)

`3d` 구성 요소에서 전도와 분극을 함께 풉니다. 물리 항목, 재료, 경고, 결과는 [2D 문서](em_electroquasistatic2d.md)와 같고, 메시와
도체는 [`em.electrostatics3d`](em_electrostatics3d.md)와 같습니다. 이 쪽에는 다른 점만 적습니다. 풀이는 1차(P1) 사면체에서
galerkin의 [3D 준정전 해석](../galerkin/electroquasistatic.md)입니다. **자기 유도가 없습니다.** 표피 효과, 인덕턴스, 파동 전파가
없습니다. 절연 파괴와 방전도 모형에 없습니다.

```json
{
  "openphysics": "0.3",
  "name": "Conductance and capacitance of two electrodes between grounded plates (3D)",
  "geometry": {"version": 1, "components": {"cell": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -6, "xmax": 6, "ymin": -4, "ymax": 4, "zmin": -4, "zmax": 4},
    "background": {"material": "liquid"},
    "features": [
      {"name": "near_west", "type": "box", "xmin": -3.7, "xmax": -1.3, "ymin": -1.2, "ymax": 1.2,
       "zmin": -1.2, "zmax": 1.2, "material": "liquid", "element_size": "0.2 mm"},
      {"name": "near_east", "type": "box", "xmin": 1.3, "xmax": 3.7, "ymin": -1.2, "ymax": 1.2,
       "zmin": -1.2, "zmax": 1.2, "material": "liquid", "element_size": "0.2 mm"},
      {"name": "west_electrode", "type": "sphere", "cx": -2.5, "cy": 0, "cz": 0, "r": 1, "material": null},
      {"name": "east_electrode", "type": "sphere", "cx": 2.5, "cy": 0, "cz": 0, "r": 1, "material": null}]}}},
  "materials": {"liquid": {"relative_permittivity": 80, "electrical_conductivity": "0.01 S/m"}},
  "physics": {"field": {
    "type": "em.electroquasistatic3d",
    "frequency": {"unit": "Hz", "values": [1000, 1000000]},
    "prescribed_electric_potential": {"west_electrode": "1 V", "east_electrode": "-1 V", "z0": "0 V", "z1": "0 V"},
    "admittance_matrix": {"ground": ["z0", "z1"]}}},
  "mesh": {"element_size": "1 mm"},
  "study": {"type": "single"}
}
```

이것은 `examples/simcase/em_electrode_pair3d.json`입니다. `near_` 상자 둘은 요소를 작게 한 액체입니다. 전체를 1 mm로 하면
구가 부피의 12.7 %를 잃고(`W-CURVED-VOLUME`), 전극 하나의 컨덕턴스가 가장 고운 메시(절점 41,392개)의 값보다 8.5 % 큽니다. 여기서는
1.3 % 큽니다. `examples/simcase/em_charging_layered_plate3d.json`은 2D 예제의 두 층
이완을 판으로 푼 것입니다.

## 2D와 다른 점

- **형상과 메시**: [`em.electrostatics3d`](em_electrostatics3d.md)와 같습니다. 판 `layers` 형상 하나뿐이면 압출로, 다른 모양은
  meshloom으로 메시합니다. `mesh.element_size`가 필요합니다.
- **도체**: 이름은 바깥 면을 고릅니다. 영역의 면, 태그, 또는 빈 형상(그 벽이 전극)입니다. 몸체 안의 두께 0인 판은 받지 않습니다.
- **합계**: 전하, 전류, 전력, 에너지, 어드미턴스가 모두 합계(C, A, W, J, S)이고 `_per_depth`가 없습니다.
- **배열**: 삼각형 대신 `tetrahedra`와 `tetrahedron_regions`이고, 장의 성분은 셋입니다.
- **`W-POTENTIAL-JUMP`**는 모서리를 함께 가질 때 납니다. 꼭짓점 하나에서만 닿은 두 도체의 전하는 유한합니다.
- **`W-QUASISTATIC`**은 자기장을 정확히 구하지 못해 어림합니다. 이어진 전도 영역을 한 몸으로 보고, 단자 전력에서 차지하는 몫에
  ωμ0|σ − iωε|D²/3을 곱합니다. D는 경계 상자에서 전류에 수직인 가장 긴 변입니다. 한쪽 끝에서 먹이는 전극 사이의 층에는 맞고
  고리에는 너무 크므로 «up to»라고 알립니다.
- **영역 이름**: 압출로 만든 메시에서는 영역이 재료의 이름을 가집니다.

## 크기

절점 **75,000개**까지이며 메시 뒤, 풀기 전에 확인합니다(`E-MESH-COUNT`). 시각은 20,001개, 결과 배열은 2 GiB까지입니다.
절점 73,955개인 두 층 판은 같은 걸음 다섯에 38초와 1.3 GiB, 주파수 하나에 28초와 2.0 GiB가 들었습니다(4코어 Linux 기계의
스레드 하나, 한 번씩). 새 걸음 길이와 주파수마다 다시 분해합니다.

## 검증 (2026-12-24)

2D 확인과 함께 구현 전에 등록했습니다. `tests/simcase/test_em_electroquasistatic3d.py`.

| 확인 | 기준 | 결과 |
|---|---|---|
| K1: 종류마다 문서 셋의 배열과 galerkin을 직접 부른 값 | SHA-256 같음 | 같음 |
| K2: 두 층의 이완, τ/80 걸음으로 5τ까지: 계면 전위, 계면 전하, 나른 전하 | 1e-5 | 1.4e-6, 2.3e-6, 1.1e-6 |
| K2: 1e-13 s~1e4 s, 10배당 20점에서 같은 것: 계면 전위 | 5e-4 | 1.5e-4 |
| K3: 0번의 용량 분압, 60τ 뒤의 저항 분압(10 V에 견줌) | 1e-12, 1e-10 | 2.7e-16, 3.6e-16 |
| K4: 1e-3, 50, 1e6 Hz에서 손실 콘덴서 셋의 임피던스, 병렬 R·C, tan δ | 1e-12 | 충족 |
| K7: 떠 있는 구리: 첫 걸음부터 한 전위, 알짜 전하, 단자 전하의 합 | 1e-12 | 충족 |
| K8: 전도도가 없을 때 `em.electrostatics3d`와: 전하, 정전용량 행렬 | 1e-12 | 충족 |
| K9: nm, um, mm, m로 쓴 한 모양 | 1e-9 | 충족 |

- K7, 0번에서도 한 전위: 전극 사이 1.5 V에서 0.70 V 차이, 기준 1e-12: **registered, not met**(미충족). 2D와 같이 0번에서는 아직
  전도가 없습니다. 시험은 첫 걸음부터 확인합니다(post hoc).

이 확인들은 평평한 층이라 1차 요소가 정확히 담습니다. 굽은 물체의 메시 오차는 galerkin의 것입니다
([세분화에 따른 구](../galerkin/electroquasistatic.md#세분화에-따른-구c4a)). 메시를 잘게 하여 비교하세요. 위상과 시간 풀이의 비교는
2D에서만 했습니다.
