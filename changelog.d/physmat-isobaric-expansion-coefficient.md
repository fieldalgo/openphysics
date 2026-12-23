# Added

## English

- `physmat`: **`isobaric_expansion_coefficient`**, a fluid's beta = −(1/ρ)(∂ρ/∂T) at constant pressure: the coefficient of the Boussinesq buoyancy, 1/T for an ideal gas. Units 1/K and ppm/K.
  - The plausibility band is −1e-4 to 2e-2 1/K, with |value| ≥ 1e-8 unless 0. Its lower end is liquid water below 4 °C: physmat's water density table gives −6.0e-5 1/K at 273.15 K. Its upper end is an ideal gas at 50 K.
  - So air at room temperature (3.4e-3) passes, while a ppm/K number written with 1/K, or a 1/K number written with ppm/K, is still warned.
  - `volumetric_expansion_coefficient` keeps its band (a solid's cubic expansion, three times the linear band); its description now says so.

## 한국어

- `physmat`: **`isobaric_expansion_coefficient`**, 일정 압력에서 유체의 beta = −(1/ρ)(∂ρ/∂T): Boussinesq 부력의 계수이며 이상 기체는 1/T입니다. 단위는 1/K와 ppm/K.
  - 타당 범위는 −1e-4에서 2e-2 1/K이며, 0이 아니면 |값| ≥ 1e-8입니다. 아래 끝은 4 °C 아래의 물입니다: physmat의 물 밀도 표가 273.15 K에서 −6.0e-5 1/K를 줍니다. 위 끝은 50 K의 이상 기체입니다.
  - 그래서 상온 공기(3.4e-3)는 통과하고, 1/K로 쓴 ppm/K 숫자나 ppm/K로 쓴 1/K 숫자는 여전히 경고합니다.
  - `volumetric_expansion_coefficient`는 범위를 그대로 둡니다(고체의 체적 팽창, 선팽창 범위의 세 배). 설명이 이제 그렇게 말합니다.
