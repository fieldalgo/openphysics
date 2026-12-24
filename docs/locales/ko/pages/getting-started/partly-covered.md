# 문제의 일부만 풀리는 경우

[English](../../../../getting-started/partly-covered.md) | **한국어**

[문서 홈](../index.md) · [OpenPhysics로 풀 수 있는 문제](../capabilities.md)

무엇을 풀 수 있는지는 [기능 표](../capabilities.md)에 있습니다. 이 문서는 그 표가 일부만 덮는 흔한 문제에서 오늘 어디까지
되는지, 나머지는 무엇으로 구하는지를 적습니다. 수치는 2026-12-24에 잰 것입니다.

| 문제 | 지금 되는 것 | 되지 않는 것 | 나머지는 이렇게 |
|---|---|---|---|
| [관이나 덕트 속의 물](#관-속의-물) | 레이놀즈 수 약 2300까지의 층류 | 난류의 압력 손실과 열전달 | 마찰 계수 식 |
| [방음 덮개](#벽을-지나는-소리) | 벽 하나를 지나는 소리(벽의 휨 포함), 안쪽 공기의 모드 | 안에 공기가 있고 밖이 트인 상자 전체 | 벽의 결과와, 흡음재의 측정된 흡음률 |
| [팬이 달린 방열판](#팬이-달린-방열판) | 핀 사이의 층류 공기, 열전달 계수를 준 금속 | 팬의 특성 곡선, 난류, 공기까지 든 방열판 전체를 한 번에 | 통로 하나로 계수를 구한 뒤 금속을 풀기 |
| 스피커 | 상자와 포트의 조율([예제](../packages/simcase/acoustics3d.md#예제-스피커-상자)), 움직이는 면이 트인 공기로 내는 소리([Python](../packages/galerkin/acoustics3d_boundary.md)) | 드라이버(코일, 자석, 콘을 한 모델로) | 콘의 속도는 드라이버의 틸레–스몰 자료로 |
| 렌즈 | 임의의 모양을 지나는 광선([Python](../packages/galerkin/ray_tracing.md)), 문서로는 공과 프리즘([`em.rays3d`](../packages/simcase/tracing3d.md)) | 문서로 쓰는 렌즈 모양, 회절, 초점의 밝기 | 공차와 코팅은 광학 설계 프로그램으로 |
| 초음파 센서 | 압전 원판의 공진([`piezoelectric.modes3d`](../packages/simcase/piezoelectric_modes3d.md))과 전압에 대한 응답 | 원판과 그것이 트인 공기로 내는 소리를 한 번에 | 첫 실행의 면 속도를 [트인 공기의 Python 풀이](../packages/galerkin/acoustics3d_boundary.md)에 넣기 |
| 자기 부상 | 한 축 위 자석 사이의 힘([Python](../packages/galerkin/magnetostatics.md)), 움직이는 도체 위 코일의 항력([`em.moving_conductor3d`](../packages/simcase/em_moving_conductor3d.md)) | 움직이는 도체 위의 부상력(13–22 % 낮게 나왔고 어떤 메시에서는 부호도 틀렸으며, 알리는 경고가 없음), 뜬 자석이 그 자리에 머무는지 | 영구 자석만으로는 서로를 안정하게 띄울 수 없음(언쇼의 정리). 안내, 회전, 제어가 필요함 |

## 관 속의 물

먼저 레이놀즈 수 Re = ρ v D / μ를 셈하십시오. 약 2300을 넘으면 난류이고, 실제 압력 손실을 주는 문서 종류가 없습니다.
[Spalart–Allmaras 풀이](../packages/galerkin/rans.md)는 실험적이고 평면용이며 설계에 쓸 것이 아닙니다.

- **층류**(호스 속의 기름, 가는 관의 물): 축대칭 구성 요소의 [`flow.navier_stokes2d`](../packages/simcase/flow2d.md)를 씁니다.
  12 mm 호스에서 2 m/s로 흐르는 0.04 Pa s 기름(Re 522)은 17,793 Pa/m를 잃고, 하겐–푸아죄유 식은 17,778입니다.
- **난류**: 다르시–바이스바흐 식 Δp = f (L/D) ρ v²/2를 씁니다. 매끈한 관이고 Re가 약 100,000까지면 f = 0.316 / Re^0.25(블라시우스)이고,
  거친 관은 콜브룩 식에서 f를 얻습니다. 25 mm 관에서 1.5 m/s로 흐르는 물은 Re 37,350이고 10 m에 약 10.2 kPa를 잃습니다.
  층류 식은 0.77 kPa라고 합니다.

## 벽을 지나는 소리

[`mechanics.vibroacoustic3d`](../packages/simcase/mechanics_vibroacoustic3d.md)는 판을 양쪽 공기와 함께 풉니다. 아래는 50 mm 공기층
둘 사이의 1 mm 강판 벽입니다. 한쪽 공기를 1 mm/s로 움직이고, 다른 쪽에서는 소리가 되돌아오지 않고 나갑니다.

```json
{
  "openphysics": "0.3", "name": "1 mm steel wall between two layers of air",
  "geometry": {"version": 1, "components": {"c": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100, "zmin": 0, "zmax": 101},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
      {"name": "source", "thickness": 50, "material": "air"},
      {"name": "wall", "thickness": 1, "material": "steel"},
      {"name": "room", "thickness": 50, "material": "air"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"},
                "air": {"speed_of_sound": "343 m/s", "mass_density": "1.2 kg/m^3"}},
  "physics": {"wall": {"type": "mechanics.vibroacoustic3d",
    "supports": {"left": "roller", "right": "roller", "bottom": "roller", "top": "roller"},
    "outward_normal_velocity": {"z0": "-1 mm/s"},
    "specific_acoustic_impedance": {"z1": "411.6 Pa s/m"},
    "frequency": {"unit": "Hz", "values": [125, 250, 500, 1000]}, "element_order": 2}},
  "mesh": {"element_size": "20 mm"}
}
```

벽을 지난 소리의 압력은 ρ c ω |u|이고, u는 실행이 알려 주는 벽의 변위입니다. 같은 음원이 벽 없이 보낼 파동 ρ c × 1 mm/s와
견주면 250 Hz에서 15.3 dB, 500 Hz에서 28.2 dB, 1000 Hz에서 39.5 dB 작습니다. 125 Hz에서는 2.8 dB **큽니다**. 벽과 그 뒤의 공기가
공진하기 때문이며, 실제 작은 상자에서도 일어납니다.

- 네 변이 `roller`이면 벽이 한 덩어리로 움직입니다. `"fixed"`와 실제 크기를 쓰면 소리를 더 통과시키는 휨 모드가 보입니다.
- **상자 전체는 풀리지 않습니다.** [고체 둘레의 트인 공기](../packages/galerkin/vibroacoustics3d_exterior.md) 풀이는 안쪽 공기를
  받지 않고, 문서의 공기는 도메인에서 끝납니다. 결과를 좌우하는 일이 많은 틈과 흡음재도 이 벽에는 없습니다.

## 팬이 달린 방열판

1. **통로 하나로 열전달 계수를 구합니다.** 팬이 내는 속도로 핀 사이의 공기를
   [`thermal.conjugate2d`](../packages/simcase/conjugate_heat.md)로 풉니다. 틈의 두 배를 길이로 한 Re가 약 2300 아래인지 확인하십시오.
   여기의 예: 3 mm 틈 양쪽에 두께 0.5 mm, 길이 40 mm인 알루미늄(200 W/(m K)), 양쪽에 50 W/m씩, 틈으로 3 m/s, 300 K로 들어오는
   공기(0.026 W/(m K), 1.85e-5 Pa s, 1.18 kg/m³, 1190 J/(m³ K)).
2. **입구는 공기에만 줍니다.** 공기를 모양으로 그리고 그 변을 `selections`에 `{"inlet": {"boundary": "air.left"}}`로 이름 붙이십시오.
   `left`라는 이름은 금속의 끝까지 입구 온도로 잡습니다. 그러면 100 W/m 가운데 81이 그리로 빠지고, 핀은 30.7 K가 아니라 5.3 K만 올랐습니다.
   `W-INLET-CONDUCTION`이 이것을 알립니다. 요약의 `inward_heat_rate_per_depth`(3D는 `inward_heat_rate`)가 경계마다의 열을 보여 주며,
   입구의 값은 0에 가까워야 합니다. 금속 앞에 틈과 같은 폭의 덕트를 몇 mm 두면 모서리도 정리됩니다: 30.9 K.
3. **여기서 자주 나는 경고 둘.** `W-TEMPERATURE-OUTSIDE-DATA`는 공기 어딘가가 준 온도 어느 것보다 조금 차갑다는 뜻이고,
   `W-ENERGY-BALANCE`는 들어온 열과 나간 열이 1 % 넘게 다르다는 뜻입니다. 둘 다 벽의 얇고 더운 층이 메시에 안 잡혔다는 말입니다.
   금속의 온도가 멈출 때까지 요소를 줄이십시오. 여기서는 0.3 mm와 0.15 mm가 0.05 K 다릅니다.
4. **계수**는 핀 면적당 열을, 핀의 평균 온도에서 공기의 평균 온도(입구와 출구의 가운데, 304.7 K)를 뺀 값으로 나눈 것입니다. 여기서는
   48 W/(m² K)이고, 평행판 사이에서 온도가 발달하는 일정 열유속의 Shah–London 식은 52입니다.
5. **금속 전체**를 그 계수와 공기 온도를 `convection`으로 준 [`thermal.steady3d`](../packages/simcase/thermal_steady3d.md)로 풉니다. 밑판 3 mm에
   높이 20 mm 핀을 둔 한 칸에 2 W를 넣으면 4초 만에 330.6 K가 나오고, 핀 공식은 330.5 K입니다.

같은 한 칸을 공기까지 `thermal.conjugate3d`로 풀면 1.5 mm 요소에서 7분이 지나도 끝나지 않았습니다.
