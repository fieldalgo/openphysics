# Changed

## English

- `galerkin`: **turbulent heat transfer uses P2 by default and warns of a turbulent Prandtl number outside 0.5–2.** `solve_turbulent_heat_2d` now defaults to `element_order=2`: on the validation plate M2 the wall heat flux of P1 departs from a smooth fit by up to 31 % away from the ends, P2's by 1 %. A `turbulent_prandtl_number` outside 0.5–2 (values such as 1e-6 or 100 were accepted silently) issues `TurbulentHeatPrandtlWarning`. The page now states how the model itself departs from Gnielinski's correlation with the Prandtl number: in a fully developed channel at Re_Dh 27,698 its exact 1D Nusselt number is 16.0 % above it at Pr 0.71, 1.3 % below at Pr 7 and 18.9 % below at Pr 100. [2D turbulent forced-convection heat transfer](docs/packages/galerkin/turbulent_heat.md).

## 한국어

- `galerkin`: **난류 열전달이 기본으로 P2를 쓰고, 0.5–2 밖의 난류 Prandtl 수에 경고합니다.** `solve_turbulent_heat_2d`의 기본은 이제 `element_order=2`입니다. 검증 평판 M2에서 P1의 벽 열유속은 끝을 빼고도 매끈한 맞춤에서 31 %까지 벗어나고 P2는 1 %입니다. 0.5–2 밖의 `turbulent_prandtl_number`(1e-6이나 100 같은 값을 말없이 받았음)에는 `TurbulentHeatPrandtlWarning`을 냅니다. 페이지에는 모형 자체가 Prandtl 수에 따라 Gnielinski 상관식에서 벗어나는 정도를 적었습니다. Re_Dh 27,698의 완전 발달 수로에서 정확한 1D Nusselt 수가 Pr 0.71에서 16.0 % 크고, Pr 7에서 1.3 %, Pr 100에서 18.9 % 작습니다. [2D 난류 강제 대류 열전달](packages/galerkin/turbulent_heat.md).
