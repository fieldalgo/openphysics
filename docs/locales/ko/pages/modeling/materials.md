# 재료 데이터와 유효 범위 선택

[English](../../../../modeling/materials.md) | **한국어**

[문서 홈](../index.md)

관심 있는 물리량·파장·온도에 맞는 재료 레코드를 선택합니다. 재료 이름만으로
OpenPhysics 해석에 필요한 모든 계수가 정해지지는 않습니다. 이 가이드는
[physmat API](../packages/physmat/overview.md)와
[영역별 재료 모델](../packages/galerkin/multimaterial.md)을 연결합니다.

## 사용 전에 레코드 확인하기

```python
import physmat
from physmat.units import q

si = physmat.material("Si")
vacuum_wavelength = q("1550 nm", "vacuum_wavelength")    # 1.55e-06 m
print(si.source)
print(si.valid_vacuum_wavelength)                         # (low, high) in m
print(si.refractive_index(vacuum_wavelength=vacuum_wavelength))

conductivity = si.properties["thermal_conductivity"]
print(conductivity.unit, conductivity.source)
thermal_conductivity = si.property("thermal_conductivity", temperature=300.0)
print(thermal_conductivity)
```

`physmat`은 SI 값을 받습니다. 진공 파장은 `simcase` 문서의 형상 단위와 무관하게
**미터**이고 온도는 켈빈입니다. 문자열은 `TypeError`가 나므로 텍스트는
`physmat.units.q`로 바꾸세요. 내장 Si 레코드의 범위는 1.357–11.04 µm이고
(`valid_vacuum_wavelength`가 m로 줍니다) 1.55 µm는 그 안에 있습니다. 모델 범위를
벗어나면 `refractive_index`가 `physmat.OutOfRange`를 일으킵니다. 공개 API에는
외삽 스위치가 없으며, 외삽했더라도 그 타당성이 확보되지는 않습니다.
선택한 레코드의 출처와 범위를 확인하세요. 같은 물질이라도 시편이나 측정 조건이
다른 레코드가 존재할 수 있습니다.

위 Si 열전도율은 300 K의 핸드북 값인 148 W/(m K)입니다. 출처는 광학 모델의
출처와 별도로 각 물성에 붙어 있습니다. `temperature`는 필수이지만, 상수
`Property`는 어느 온도에서나 같은 상수를 반환합니다. 온도 의존 법칙이나 유효 온도 구간이 생기지 않습니다.
함수형 물성도 표현할 수 있지만, 허용하는 계수 형태는 각 solver가 결정합니다.

## 물리량 구분하기

| 입력 | 의미와 단위 | 확인할 내용 |
|---|---|---|
| 광학 `n`, `k` | 굴절률과 소광계수, 무차원 | 파장 범위·분산·흡수 부호 규약 |
| 열전도율 | W/(m K) | 시편·온도·등방성/이방성 가정 |
| 밀도·비열 | kg/m³·J/(kg K) | 곱은 체적 열용량 J/(m³ K) |
| 전기전도율 | S/m | 전기 모델과 명시적 온도 의존 법칙 |
| Young 탄성계수·Poisson 비·열팽창계수 | Pa·무차원·1/K | 역학 가정과 무응력 기준 온도 |

광학 소광계수 `k`는 열전도율이 아니며, 광학 유전율이 DC 전기전도율을 제공하지도
않습니다. `physmat`에는 열·역학·전기 물성도 있습니다. 이름으로 읽는 문서 종류가 있고,
나머지는 수치를 옮겨야 합니다([다음 절](#라이브러리-재료를-문서에-넣기)). 없는 물성은 `KeyError`를 발생시키며, 관련 없는 광학 값으로
대체하면 안 됩니다.

## 라이브러리 재료를 문서에 넣기

먼저 라이브러리에 무엇이 있는지 봅니다. 이름은 정확히 같아야 하고, 목록은 셋입니다.

```python
import json
import physmat

print(physmat.names())                      # optical records: SiO2, Si, Cu, H2O, ...
print(physmat.thermomechanical_names())     # one constant per property, at 293.15 K: copper, silicon, liquid_water, ...
print(physmat.temperature_table_names())    # tables over temperature: copper_vs_temperature, ...
for key, prop in physmat.material("copper").properties.items():
    print(key, prop.value, prop.unit, prop.relative_uncertainty)
```

같은 물질이 세 목록에 모두 있을 수 있고 이름은 서로 다릅니다. `Cu`는 광학 레코드, `copper`는 상수,
`copper_vs_temperature`는 표입니다. 열과 역학에서는 상수부터 쓰십시오.

**이름을 그대로 받는 물리가 있습니다.** 영역의 재료 자리에 `"physmat:copper"`라고 씁니다. `materials`에는 아무것도 넣지 않습니다.

| 물리 종류 | 라이브러리에서 읽는 것 |
|---|---|
| `em.modes2d` | `refractive_index` |
| `thermal.steady2d`, `thermal.steady3d`, `thermal.buoyant2d`, `thermal.buoyant3d`, `thermal.low_mach_buoyant2d` | `thermal_conductivity` |
| `thermal.transient_buoyant2d` | `thermal_conductivity`, `mass_density`, `specific_heat_capacity` |
| `mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d`, `mechanics.frame_large_displacement3d` | `youngs_modulus`, `poisson_ratio`, `mass_density`, `linear_expansion_coefficient` |
| `fsi.steady2d`, `fsi.transient2d` | `youngs_modulus`, `poisson_ratio`, `mass_density` |

부력 유동과 `fsi`에서는 고체에만 해당합니다. 유체에는 문서 자신의 레코드가 필요합니다.

[layered_wall.json](../../../../../examples/simcase/layered_wall.json)을 `copper_wall.json`으로 복사하고, `left_layer` 도형의
`"material": "high_k"`를 `"material": "physmat:copper"`로 바꿔 실행해 보십시오.

```sh
python -m simcase run copper_wall.json -o copper_wall
```

로그에 쓰인 값이 나옵니다(293.15 K에서 396.9 W/(m K)). 벽의 오른쪽 면은 319.990 K이며, 직렬 열저항
0.01/396.9 + 0.03/1 + 1/50 m² K/W로 계산한 값과 같습니다.

**그 밖의 물리는 이름을 거부합니다**(`E-CONTRACT`. 전자기 종류는 대부분 `physmat:vacuum`만 받습니다). 이때는 수치를 문서의
레코드로 옮깁니다. 문서의 키와 `physmat`의 키는 이름이 다른 것이 있습니다.

```python
KEYS = {"youngs_modulus": "youngs_modulus", "poisson_ratio": "poisson_ratio", "mass_density": "density",
        "linear_expansion_coefficient": "thermal_expansion", "thermal_conductivity": "thermal_conductivity",
        "specific_heat_capacity": "specific_heat"}          # document key: physmat key

def record(name, *keys):
    properties = physmat.material(name).properties
    out = {}
    for key in keys:
        prop = properties[KEYS[key]]                        # KeyError: the library does not give it
        out[key] = prop.value if prop.unit == "-" else f"{prop.value!r} {prop.unit}"
    return {**out, "source": f"physmat {name}, constants at 293.15 K"}

print(json.dumps(record("copper", "youngs_modulus", "poisson_ratio"), indent=2))
```

출력된 객체를 `materials`에 원하는 이름으로 넣고, 영역의 재료에는 그 이름을 `physmat:` 없이 씁니다. 그 물리가 읽는
키만 옮기십시오. 읽는 키는 각 문서에 있고, 다른 키 가운데에는 거부되는 것이 있습니다. 과도 열은
`volumetric_heat_capacity`를 읽으며, 이는 `density`와 `specific_heat`의 곱입니다. 물리가 표를 읽는 경우에는 물성 하나만 표
이름으로 줄 수도 있습니다. 예:
[`"thermal_conductivity": "physmat:copper_vs_temperature"`](../packages/simcase/thermal_conductivity_table.md#physmat의-표).

`simcase material`은 다른 일을 합니다. [3D 균질화](../packages/simcase/homogenization.md#결과를-재료로-쓰기)의 결과를
재료로 바꾸는 명령입니다.

## 모델에 배정하기

광학 JSON에서는 내장 재료 이름 또는 지원되는 사용자 정의 상수 `n`/`k`, Sellmeier
정의를 사용합니다. 문서의 파장·Sellmeier 길이 입력은 값마다 단위를 붙여
[simcase 단위 계약](../packages/simcase/overview.md)을 따르고, `physmat` 직접 호출은
미터를 받습니다. `physmat.constant_model`과 `physmat.sellmeier_model`은 같은 두 모델
형식을 SI 값으로 만듭니다.

열 모델에서는 [영역 열 계약](../packages/simcase/thermal_regions2d.md)의 명시적인
열전도율·열용량 필드를 사용합니다. 각 도형과 배경의 재료, 도형이 덮지 않은 공간,
겹치는 도형의 우선순위를 확인하세요.
[두 재료 벽 튜토리얼](../packages/simcase/layered_wall_tutorial.md)에서 저장된 영역
배정과 열유속을 확인할 수 있습니다.

온도 의존 Joule 발열에는 `electrical_conductivity`를 [Joule 계약](../packages/simcase/electric_joule.md)의
`linear_resistivity` 모델(`reference_conductivity`, `reference_temperature`,
`resistivity_temperature_coefficient`와 그 `valid.temperature` 범위, 각각 단위와 함께)로 주거나,
[Python 워크플로](../packages/galerkin/temperature_joule_tutorial.md)에 법칙을 입력합니다. 광학 열광학 계수가 있다고 자동 연성 해석이 활성화되지는 않습니다.

## 선택을 재현할 정보 보존하기

재료 출처·선택한 레코드·계수·단위·파장 또는 온도 구간·피팅 설정을 모델과 함께
보관합니다. Drude–Lorentz 피팅 오차는 피팅 표본에 대한 값이므로 실제 사용할 대역을
따로 확인하세요. 메시 수렴으로 부적절한 재료 모델을 고칠 수는 없습니다. 불확실한
재료 계수의 변화는 [수치 수렴 검사](../validation/convergence.md)와 구분해 수행합니다.
