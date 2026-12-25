# Fixed

## English

- `galerkin`: **turbulent heat transfer warns when the wall is not resolved.** `TurbulentHeatResolutionWarning` (first wall vertex of the flow above y⁺ = 1, with the largest y⁺) stood after a `raise` and was never issued: in a channel at Re_Dh 30,000 the Nusselt number came out 8 % high at y⁺ 29 and 65 % high at y⁺ 36 (Pr 0.71; +132 and +435 % at Pr 7) without a word. The page now has an example, the Reynolds numbers checked, the y⁺ of the Pr 7 check and a sentence on °C. [2D turbulent forced-convection heat transfer](docs/packages/galerkin/turbulent_heat.md#limits).

## 한국어

- `galerkin`: **난류 열전달이 벽이 해상되지 않았을 때 경고합니다.** `TurbulentHeatResolutionWarning`(유동의 첫 벽 꼭짓점이 y⁺ = 1 위, 가장 큰 y⁺와 함께)이 `raise` 뒤에 있어서 나오지 않았습니다. Re_Dh 30,000의 수로에서 Nusselt 수가 y⁺ 29에서 8 %, y⁺ 36에서 65 % 높게 나와도(Pr 0.71. Pr 7에서는 +132, +435 %) 아무 말이 없었습니다. 페이지에 예, 확인한 레이놀즈 수, Pr 7 검사의 y⁺, °C에 대한 문장을 더했습니다. [2D 난류 강제 대류 열전달](packages/galerkin/turbulent_heat.md#한계).
