# Added

## English

- `simcase`: **the CAD materials picker offers physmat's thermal and mechanical constants as well.** After the optical and electrical library (SiO2 … Al), **From the library** now lists copper, aluminum, aluminum_6061_t6, structural_steel, dry_air and the other materials physmat gives a thermal conductivity in that set, each value with its own source and its reference temperature (293.15 K). `aluminum` brings Young's modulus, Poisson's ratio, the expansion coefficient and the specific heat that `Al` lacks, so a structural study no longer needs them typed by hand. No value is new: they are physmat's, as `physmat.material("aluminum")` gives them. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **CAD 재료 고르기가 physmat의 열·기계 상수도 보여 줍니다.** **라이브러리에서**는 광학·전기 라이브러리(SiO2 … Al) 다음에 copper, aluminum, aluminum_6061_t6, structural_steel, dry_air 등 그 묶음에서 physmat이 열전도율을 주는 재료를 보여 주며, 값마다 제 출처와 기준 온도(293.15 K)가 붙습니다. `aluminum`에는 `Al`에 없는 영률, 푸아송 비, 열팽창 계수, 비열이 있어 구조 스터디를 위해 손으로 넣지 않아도 됩니다. 새 값은 없습니다. `physmat.material("aluminum")`이 주는 physmat의 값입니다. [작업 공간 안내](packages/simcase/workspace.md).
