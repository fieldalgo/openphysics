# 음향 문서의 얇은 스크린(`acoustic_screens`)

[English](../../../../../packages/simcase/acoustic_screens.md) | **한국어**

[문서 홈](../../index.md)

`acoustic_screens`는 천, 펠트, 철망, 필름을 기체 안이나 [다공성 흡음재](acoustics_porous_regions.md) 위에 놓습니다. [`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md)(평면과 축대칭, `"wall_model": "boundary_layer"`)와
[`acoustics.pressure3d`](acoustics3d.md)의 키입니다. 구멍이 뚫린 강체 판에는 [`perforated_plates`](acoustics_perforated_plates.md)를 쓰십시오.

## 예제

[`screen_absorber.json`](../../../../../../examples/simcase/screen_absorber.json)은 강체 벽 50 mm 앞의 늘어진 천입니다. 중요한 부분입니다.

```json
"acoustic_screens": {"cloth": {"specific_acoustic_impedance": "400 Pa s/m", "surface_mass_density": "0.1 kg/m^2"}}
```

`python -m simcase run examples/simcase/screen_absorber.json`을 실행하면 200, 500, 1000, 1716 Hz에서 흡음 계수 0.0127, 0.343, 0.930, 0.965가 나옵니다. 같은 천을 움직이지 않게 잡아 두면 0.117, 0.484, 0.867, 1.000입니다. **약 500 Hz 아래에서 가벼운 천은 소리를 막지 않고 소리와 함께 움직입니다.**

## 키

| `acoustic_screens.<이름>`의 키 | 뜻 |
|---|---|
| `specific_acoustic_impedance`(Pa s/m) | 유동 저항 R: 천을 지나는 정상 유동의 압력 차이를 속도로 나눈 값 |
| `surface_mass_density`(kg/m², g/m²) | 소리가 움직이는 늘어진 스크린의 면적당 질량 m |
| `between` | 3D에서만, 필수: 두 영역이 맞닿은 면이 스크린입니다([판과 같음](acoustics_perforated_plates.md#3차원)) |
| `frame_contact` | `bonded`. [골격이 움직이는](acoustics_porous_regions.md#움직이는-골격) 흡음재 위의 천에 필요하고 다른 곳에서는 거부합니다. 골격이 천을 떠받치므로 R이 있어야 하며, 임피던스는 R뿐입니다 |
| `accept` | `W-PERFORATED-PLATE-RIM`에 대한 {코드: 이유} |

- 처음 둘 중 하나는 있어야 합니다. **R만 있으면 움직이지 않는 스크린, m만 있으면 공기가 통하지 않는 늘어진 필름, 둘 다 있으면 늘어진 천입니다.**
- 2D에서 항목의 이름은 두 영역 사이의 경계 선택입니다.
- 스크린과 타공판은 한 문서에 함께 있을 수 있고, 저마다 다른 자리에 놓습니다.

임피던스는 exp(−iωt)에서 1/Z = 1/R + 1/(−iωm)입니다. 천과 기체가 같은 압력 차이를 받으며 나란히 움직이기 때문입니다. R − iωm이 아닙니다. 그러면 무거운 천이 자기 구멍을 지나는 유동까지 막게 됩니다.

## 결과

주파수와 스크린마다 풀이에 쓴 복소 임피던스 `interior_transfer_impedance`와 잃는 파워 `interior_impedance_dissipation_per_depth`(W/m) 또는 `interior_impedance_dissipation`(W)이 나옵니다. 출력하는 파워 수지에 스크린의 몫이 있고, 저장한 메시는 판에서처럼 스크린을 따라 갈라져 있습니다.

## 경고와 거부

- `W-POROUS-FRAME`: 질량인 스크린(문서의 어느 주파수에서 −Im Z가 Re Z의 10배 초과)이 다공성 영역 위에 있습니다. 접착되어 있으면 골격의 용수철 위에 얹힌 셈인데, 강체이거나 무른 골격에는 그것이 없습니다. 그냥 얹혀 있으면 바꿀 것이 없습니다. 다공성 영역의 `accept`로 확인합니다.
- `W-PERFORATED-PLATE-RIM`(3D): 스크린이 선형 요소가 부정확한 기체 안에서 끝납니다.
- 메시를 만들기 전에 거부: R과 m이 모두 없는 경우; 0보다 크지 않은 값; `specific_acoustic_impedance`를 직접 받는 기체의 바깥 경계; 다른 스크린이나 판이 있는 자리; `"wall_model": "resolved"`; `acoustics.modes3d`.

## 검증

기준은 코드를 쓰기 전에 정했습니다. 비교 대상은 강체 벽 50 mm 앞에 놓은 스크린의 운동을 푼 것이며, 측정과는 비교하지 않았습니다.

| 검사 | 기준 | 측정값 |
|---|---|---|
| D1 `run`과 엔진 직접 호출, 2D와 3D | 바이트 일치 | 일치 |
| D4 움직이지 않는 천, 늘어진 천, 필름의 흡음 계수, 네 주파수: 2D; 3D, 3 mm 요소 | 1e-3; 1e-2 | 3.2e-8; 4.1e-5 |
| D7 무른 폼 위에 얹힌 필름, 367 Hz: 0.688 | 1e-3 | 충족 |
| D8 2D의 파워 수지; 천의 손실과 천의 운동 | 1e-10; 1e-3 | 충족 |
| D9 g/m²와 kg/m² | 1e-10 | 충족 |
| D10 모든 거부; `W-POROUS-FRAME` 한계 바로 안과 밖 | 정확히 일치 | 모두 |
| D11 저장 파일; 이전 음향 예제 | 정확히 일치; 바이트 일치 | 모두 |

코드에 일부러 넣은 오류 열한 개가 모두 검사에 걸리며, 직렬로 더한 R − iωm도 그 하나입니다. 3D에서 기체 안에서 끝나는 스크린과 meshloom 경로는 풀어 보지 않았습니다.

## 한계

평평하고 늘어진 스크린만 다룹니다. 굽힘 강성과 장력이 없으므로 팽팽한 막의 공진은 나오지 않습니다. R은 주파수와 소리 크기에 따라 변하지 않습니다. 두께도 없습니다. 몇 밀리미터 두께의 펠트는 [다공성 영역](acoustics_porous_regions.md)이 낫습니다. `simcase.acoustic_places(document)`는 2D 문서에서 판, 스크린, 붙인 막을 둘 수 있는 자리를 알려 줍니다. Studio에서는 2D 경계층 화면에서 스크린을 더하고 고치며([작업 공간](workspace.md#2d-화면의-경계층-손실-음향)), 3D 화면은 없습니다. macOS와 Windows에서는 확인하지 않았습니다.
