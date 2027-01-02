# Added

## English

- `W-CONTACT-WITHOUT-AREA` also tells of bodies that pass heat along an edge or at a point only in `joule.steady3d`, `joule.transient3d`, `mechanics.thermoelastic3d` on tetrahedra, among the solids of `thermal.conjugate3d`, and in the 2D documents `thermal.steady2d`, `thermal.transient2d`, `mechanics.thermoelastic2d`, `joule.steady2d` and `joule.temperature2d`; and of two liquids of `flow.mhd2d` that meet at a point between electrodes, whose current comes out too small. Some of these gave a temperature or a current that depends on the mesh without a word, and the 2D ones advised smaller elements, which do not help. The answers are unchanged. See [bodies that meet along an edge or at a point](docs/packages/simcase/thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point) and [currents that pass through sides only](docs/packages/simcase/contact_without_area_currents.md#currents-that-pass-through-sides-only).

## 한국어

- `W-CONTACT-WITHOUT-AREA`가 모서리나 점으로만 열을 넘기는 물체를 `joule.steady3d`, `joule.transient3d`, 사면체로 푸는 `mechanics.thermoelastic3d`, `thermal.conjugate3d`의 고체 사이, 그리고 2D 문서 `thermal.steady2d`, `thermal.transient2d`, `mechanics.thermoelastic2d`, `joule.steady2d`, `joule.temperature2d`에서도 알립니다. `flow.mhd2d`에서 전극 사이의 두 액체가 점으로 닿아 전류가 너무 적게 나오는 것도 알립니다. 지금까지는 메시에 따라 달라지는 온도나 전류를 말없이 내거나, 2D에서는 소용없는 더 작은 요소를 권했습니다. 답은 그대로입니다. [모서리나 꼭짓점으로만 닿은 물체](packages/simcase/thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체)와 [변으로만 지나는 전류](packages/simcase/contact_without_area_currents.md#변으로만-지나는-전류)를 보십시오.
