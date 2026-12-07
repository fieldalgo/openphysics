# Added

## English

- `simcase`: **`thermal.steady3d` takes `convection`.** `{name: {"heat_transfer_coefficient", "ambient_temperature"}}`, the names read as for `prescribed_temperature`, in the form `joule.steady3d` and `mechanics.thermoelastic3d` take. A document held by a convection with a positive coefficient needs no `prescribed_temperature`, and a separate body with such a face counts as held. A result with convection is `thermal.steady3d-result-v3`: v2 plus `convection`, `outward_convective_heat_rate` (summary and (N,) field) and the convective term in the balance; a result without convection stays v2, byte for byte. Checked against closed-form 1D answers (one layer, two layers, convection on both faces, the meshloom route) to 1e-10. With a volume source, the nodal error next to the convective face is 1.92e-3 of the rise at 0.0625 mm against a registered 1e-3: that check fails, and the decision on it is pending. `inward_heat_flux` is still refused. [Steady 3D heat](docs/packages/simcase/thermal_steady3d.md#convection-2026-12-07).

## 한국어

- `simcase`: **`thermal.steady3d`가 `convection`을 받습니다.** `{이름: {"heat_transfer_coefficient", "ambient_temperature"}}`이고, 이름은 `prescribed_temperature`처럼 읽습니다. `joule.steady3d`와 `mechanics.thermoelastic3d`가 받는 꼴과 같습니다. 계수가 양수인 대류가 붙든 문서는 `prescribed_temperature`가 없어도 되고, 그런 면이 있는 분리 몸체도 붙든 것으로 셉니다. 대류가 있는 결과는 `thermal.steady3d-result-v3`입니다. v2에 `convection`, `outward_convective_heat_rate`(요약과 (N,) 필드), 균형의 대류 항을 더합니다. 대류가 없는 결과는 바이트까지 같은 v2입니다. 닫힌 1D 해(한 층, 두 층, 두 면 대류, meshloom 경로)와 1e-10까지 비교했습니다. 체적 원천이 있으면 대류 면 가까이의 절점 오차가 0.0625 mm에서 상승의 1.92e-3이고, 등록 기준은 1e-3입니다. 이 검사는 실패하며 결정을 기다립니다. `inward_heat_flux`는 여전히 거부합니다. [정상 3D 열](packages/simcase/thermal_steady3d.md#대류2026-12-07).
