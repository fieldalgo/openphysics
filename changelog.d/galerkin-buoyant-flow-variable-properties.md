# Added

## English

- `galerkin`: **temperature laws of a material property.** The new module `galerkin.property_laws` has `SutherlandLaw` (Sutherland's law with its exact derivative) and `TemperatureLaw` (a vector callback with an inclusive Kelvin range and an optional derivative, the form of `galerkin.thermal.ThermalConductivityModel` for any property; `from_model` wraps such a model, which stays a separate type, and `from_table` a temperature table such as physmat's, with the slope of the segment that holds T). Both refuse a temperature outside their range or at or below 0 K. physmat's registry adds `prandtl_number` (dimensionless; usual band 0.6 to 1e4: gases about 0.7, liquids 1 to 1e4) and `sutherland_temperature` (K). The air constants 1.716e-5 Pa s, 273.15 K and 110.4 K agree with physmat's NBS Circular 564 viscosity table to 6.6e-4 at its 65 points from 200 to 1000 K. See [buoyant flow in 2D](docs/packages/galerkin/buoyant_flow.md).

## 한국어

- `galerkin`: **재료 물성의 온도 법칙.** 새 모듈 `galerkin.property_laws`에 `SutherlandLaw`(정확한 도함수를 갖춘 Sutherland 법칙)와 `TemperatureLaw`(닫힌 Kelvin 범위와 선택적 도함수를 갖는 벡터 콜백. 어떤 물성에도 쓰는 `galerkin.thermal.ThermalConductivityModel`의 형식. `from_model`은 그런 모델을 감싸며 모델은 따로인 형으로 남고, `from_table`은 physmat의 것 같은 온도 표를 감싸며 T가 든 구간의 기울기를 씀)가 있습니다. 둘 다 범위 밖이거나 0 K 이하인 온도를 거부합니다. physmat 레지스트리에 `prandtl_number`(무차원, 흔한 범위 0.6에서 1e4: 기체 약 0.7, 액체 1에서 1e4)와 `sutherland_temperature`(K)를 더했습니다. 공기 상수 1.716e-5 Pa s, 273.15 K, 110.4 K는 physmat의 NBS Circular 564 점성 표와 200–1000 K의 65점에서 6.6e-4까지 같습니다. [2D 부력 유동](packages/galerkin/buoyant_flow.md) 참고.
