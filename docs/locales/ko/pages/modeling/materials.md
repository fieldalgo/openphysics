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

먼저 라이브러리에 무엇이 있는지 봅니다. 이름은 정확히 같아야 하고, 목록은 넷입니다.

```python
import physmat

print(physmat.names())                      # 광학 레코드: SiO2, Si, Cu, H2O, ...
print(physmat.thermomechanical_names())     # 물성마다 293.15 K 상수 하나: copper, silicon, liquid_water, ...
print(physmat.temperature_table_names())    # 온도 표: copper_vs_temperature, ...
print(physmat.electrical_names())           # 293.15 K 전기전도율: copper_electrical, ...
for key, prop in physmat.material("copper").properties.items():
    print(key, prop.value, prop.unit, prop.relative_uncertainty)
```

같은 물질이 네 목록에 모두 있을 수 있고 이름은 서로 다릅니다. `Cu`는 광학 레코드, `copper`는 상수,
`copper_vs_temperature`는 표, `copper_electrical`은 전기전도율입니다. 문서가 이름으로 쓸 수 있는 것은 앞의 세 목록입니다. 열과 역학에서는 상수부터 쓰십시오.

**이름을 그대로 받는 물리가 있습니다.** 영역의 재료 자리에 `"physmat:copper"`라고 씁니다. `materials`에는 아무것도 넣지 않습니다.

| 물리 종류 | 라이브러리에서 읽는 것 |
|---|---|
| `em.modes2d` | `refractive_index` |
| `thermal.steady2d`, `thermal.steady3d`, `thermal.buoyant2d` | `thermal_conductivity` |
| `thermal.transient_buoyant2d` | `thermal_conductivity`, `mass_density`, `specific_heat_capacity` |
| `mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d` | `youngs_modulus`, `poisson_ratio`, `mass_density`, `linear_expansion_coefficient` |
| `fsi.steady2d`, `fsi.transient2d` | `youngs_modulus`, `poisson_ratio`, `mass_density` |

부력 유동과 `fsi`에서는 고체에만 해당합니다. 유체에는 문서 자신의 레코드가 필요합니다.

[layered_wall.json](../../../../../examples/simcase/layered_wall.json)을 `copper_wall.json`으로 복사하고, `left_layer` 도형의
`"material": "high_k"`를 `"material": "physmat:copper"`로 바꿔 실행해 보십시오.

```sh
python -m simcase run copper_wall.json -o copper_wall
```

로그에 쓰인 값이 나옵니다(293.15 K에서 396.9 W/(m K)). 벽의 오른쪽 면은 319.990 K이며, 직렬 열저항
0.01/396.9 + 0.03/1 + 1/50 m² K/W로 계산한 값과 같습니다.

이름으로 쓴 레코드의 값이 성립하지 않는 곳에 쓰이면 알려 줍니다. 결과는 바뀌지 않습니다.

- `I-LIBRARY-TEMPERATURE`: 상수를 그 온도(293.15 K, 광학 레코드의 핸드북 값은 300 K)에서 1 K 넘게 떨어진 곳에 씁니다. 정상 열은
  그 재료를 쓰는 영역의 풀린 온도로, 부력 유동은 `reference_temperature`로 판단합니다.
- `W-LIBRARY-TEMPERATURE`: 100 K 이상 떨어졌거나, 그 물질의 표가 있는 범위를 벗어났습니다. 물은 273.15–368.15 K입니다. 상수 자신의
  온도를 빼놓는 쪽의 표 끝은 따지지 않습니다. 실리콘과 몰리브덴의 표는 298.15 K에서 시작합니다. 레코드에
  녹는점은 없습니다.
- `W-LIBRARY-DIRECTION`: `LiNbO3`의 정상광 굴절률처럼 한 방향에서만 성립하는 값을 모든 방향에 씁니다.

뜻한 대로라면 물리 항목에서 이유와 함께 인정합니다. 예: `"accept": {"W-LIBRARY-DIRECTION": "얇은 막이고 열이 가로지름"}`. `--strict`에서는
인정하지 않은 경고가 있으면 종료 코드 3으로 끝납니다.

**그 밖의 물리는 이름을 거부합니다**(`E-CONTRACT`. 전자기 종류는 대부분 `physmat:vacuum`만 받습니다). 이때는 수치를 문서의
레코드로 옮깁니다. 아래 명령은 그 물리가 읽는 키와 단위로 수치를 출력하고, 값마다 출처를 적습니다.

```sh
python -m simcase material physmat:copper --for mechanics.elasticity3d
python -m simcase material physmat:copper --for mechanics.elasticity3d --into model.json --name cu -o model_with_copper.json
```

둘째 줄은 `model.json`의 사본에 이 항목을 `materials.cu`로 넣어 씁니다. 이미 있는 파일은 덮어쓰지 않습니다. 영역의 재료에는 `physmat:`
없이 `cu`라고 씁니다. 이 명령은 없는 값을 채우지 않습니다.

- 레코드에 없는 물성은 이름을 밝히고, 같은 물질의 다른 레코드에 있으면 그 이름도 알려 줍니다. 이때는 아무것도 출력하거나 쓰지
  않습니다(종료 코드 2). `--keys youngs_modulus,mass_density`는 적은 물성만 가져옵니다. 물리가 선택 물성을 함께 읽거나, 유체와
  고체의 물성을 함께 읽을 때 필요합니다.
- 온도 표에는 `--temperature "350 K"`가 필요합니다. 상수는 자기 온도에서 성립하며, 1 K 넘게 떨어진 온도를 주면 거부합니다.
- 굴절률에는 `--wavelength "1550 nm"`가 필요하며, 데이터의 온도에서 1 K 넘게 떨어진 온도를 주면 거부합니다.
- 정적 비유전율(지금 라이브러리에는 물의 값 하나)은 `em.electrostatics2d` 같은 정적 해석에만 줍니다. 주파수에서 잰 비유전율과
  손실 탄젠트에는 레코드의 범위 안에 있는 `--frequency "1 GHz"`가 필요합니다.
- 한 방향에서만 성립하는 값이 있는데, 문서는 모든 방향에 수 하나를 씁니다. 그래도 쓰려면 거부 문장이 알려 주는 낱말을 주십시오.
  예: `--direction in_plane`. 값마다 방향이 다르면 `--direction crystal_110,unknown`처럼 모두 적습니다.

| 낱말 | 값 |
|---|---|
| `in_plane`, `through_thickness` | FR-4, 폴리이미드와 PET 필름(면내, 두께 방향) |
| `ordinary_ray` | `Al2O3`, `MgF2`, `LiNbO3`, `TiO2`의 굴절률(정상광). 이상광의 값은 라이브러리에 없습니다 |
| `crystal_110` | `Si`의 영률. `silicon`은 여러 방향의 평균을 줍니다 |
| `unknown` | 재료에 방향이 있는데 출처가 밝히지 않음: 필름과 `Al2O3`(사파이어)의 열전도율, `Si`의 푸아송 비 |

- 출처가 온도 구간의 평균으로 준 열팽창 계수와 비열은 `source`에 평균이라고 적습니다.
- `volumetric_heat_capacity`는 그 레코드의 밀도와 비열의 곱이며 `source`에 그렇게 적습니다.
- 레코드 여럿으로 항목 하나를 채울 수 있습니다. 예를 들어 구리의 전기전도율은 별도의 레코드에 있습니다. 두 레코드에 함께 있는
  물성은 고르지 않고 거부합니다. `--keys`로 빼거나 다른 레코드를 쓰십시오. 서로 다른 재료의 레코드도 함께 받지 않습니다.

```sh
python -m simcase material physmat:copper physmat:copper_electrical --for joule.steady3d
```

물리가 표를 읽는 경우에는 물성 하나만 표
이름으로 줄 수도 있습니다. 예:
[`"thermal_conductivity": "physmat:copper_vs_temperature"`](../packages/simcase/thermal_conductivity_table.md#physmat의-표).

이름 대신 결과 폴더를 주면 `simcase material`은 [3D 균질화](../packages/simcase/homogenization.md#결과를-재료로-쓰기)의 결과를
재료로 바꿉니다.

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
