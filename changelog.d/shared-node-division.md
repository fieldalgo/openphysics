# Fixed

## English

- `simcase`: **two terminals, electrodes or heated boundaries that meet at one value now divide the node between them; their separate currents, charges and heat rates change, their sum does not.** The node counted whole for one of the two, so equal terminals side by side read 99.9 and 72.1 A/m with 0.25 mm elements in `electric.steady2d`, `joule.steady2d` and `joule.temperature2d`; they read 86.0 and 86.0 A/m now. The same holds for the charges of `em.electrostatics2d` (8.85 and 6.38 pC/m, now 7.61 and 7.61) and `em.electrostatics3d`, and for the heat rates of `thermal.conjugate2d`, `thermal.conjugate3d` and `thermal.buoyant2d`, which depended on the order of the names. Documents whose fixed boundaries do not touch keep their values bit for bit. [Terminal currents](docs/packages/simcase/electric_joule.md), [electrostatics](docs/packages/simcase/em_electrostatics2d.md#shared-nodes-the-order-of-prescribed_electric_potential-decides), [conjugate heat](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **같은 값으로 맞닿은 두 단자, 전극, 가열 경계가 이제 절점을 나누어 갖습니다. 각각의 전류, 전하, 열량이 바뀌고 합은 그대로입니다.** 지금까지는 절점을 둘 중 하나에 모두 세어, `electric.steady2d`, `joule.steady2d`, `joule.temperature2d`에서 나란한 같은 단자 둘이 0.25 mm 요소에서 99.9와 72.1 A/m로 나왔습니다. 이제는 86.0과 86.0 A/m입니다. `em.electrostatics2d`의 전하(8.85와 6.38 pC/m가 7.61과 7.61로)와 `em.electrostatics3d`의 전하, 그리고 이름을 적는 순서에 따라 갈리던 `thermal.conjugate2d`, `thermal.conjugate3d`, `thermal.buoyant2d`의 열량도 같습니다. 고정한 경계가 서로 닿지 않는 문서의 값은 비트까지 그대로입니다. [단자 전류](packages/simcase/electric_joule.md), [정전기](packages/simcase/em_electrostatics2d.md#공유-절점-prescribed_electric_potential의-순서가-정함), [복합 열전달](packages/simcase/conjugate_heat.md).
