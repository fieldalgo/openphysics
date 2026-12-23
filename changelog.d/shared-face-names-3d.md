# Fixed

## English

- `simcase`: **`piezoelectric.static3d` keeps the traction of a face that also has a surface charge.** Where `surface_charge_density` named part of the faces of a `traction` or `gauge_pressure` (or of a face under another name), that part's mechanical load was dropped without a warning: a 1 kPa traction on 3 mm² with a charge on 2 mm² of it gave a reaction of 1 mN, not 3 mN. The load and the charge now act together, and the result is the sum of the two alone. **Results of such documents change; compute them again.** The same whole face under two names, refused before, now runs. Two charges on one face are refused. [Static piezoelectricity in 3D](docs/packages/simcase/piezoelectric_static3d.md).
- `simcase`: **`em.cavity3d` refuses two conductivities on one wall face.** Where one name covered part of another's wall, one value was used without a word: that of the name that is not a mesh tag such as `x0`, whatever the order in the document. **Check the Q and the wall losses of such documents again.** [3D cavity](docs/packages/simcase/cavity3d.md).
- `simcase`: **`mechanics.thermoelastic3d` and the thermal prestress of `mechanics.buckling3d` take `convection` and `inward_heat_flux` on a selection or a `domain.*` name at `element_order: 2`.** They were refused ("exterior faces are tagged more than once") unless the boundary was named by its mesh tag (`z0`). The three names give the same result; `element_order: 1` is unchanged to the bit.
- `simcase`: `em.driven3d` refuses two names that share a mesh face at the second name's path; some of these stopped with a bare `KeyError`. [Driven field in 3D](docs/packages/simcase/em_driven3d.md).

## 한국어

- `simcase`: **`piezoelectric.static3d`가 표면 전하도 받는 면의 견인력을 버리지 않습니다.** `surface_charge_density`가 `traction`이나 `gauge_pressure`를 받는 면의 일부를 가리키면 그 부분의 기계 하중이 경고 없이 사라졌습니다. 3 mm²에 1 kPa 견인력을 주고 그중 2 mm²에 전하를 주면 반력이 3 mN이 아니라 1 mN이었습니다. 이제 하중과 전하가 함께 작용하고, 결과는 둘을 따로 푼 것의 합입니다. **이런 문서의 결과는 바뀌므로 다시 계산해야 합니다.** 전에는 거절하던, 같은 면 전체를 두 이름으로 부른 문서도 이제 풉니다. 한 면에 전하를 둘 주면 거절합니다. [3D 정적 압전](packages/simcase/piezoelectric_static3d.md).
- `simcase`: **`em.cavity3d`가 벽의 한 면에 준 두 전도도를 거절합니다.** 한 이름이 다른 이름의 벽 일부를 덮으면 한쪽 값만 말없이 쓰였습니다. 문서에 적은 순서와 상관없이, `x0` 같은 메시 태그가 아닌 이름의 값이었습니다. **이런 문서의 Q와 벽 손실은 다시 확인해야 합니다.** [3D 공동](packages/simcase/cavity3d.md).
- `simcase`: **`mechanics.thermoelastic3d`와 `mechanics.buckling3d`의 열 예응력이 `element_order: 2`에서 선택 이름이나 `domain.*` 이름에 준 `convection`과 `inward_heat_flux`를 받습니다.** 경계를 메시 태그(`z0`)로 부르지 않으면 "exterior faces are tagged more than once"로 거절했습니다. 세 이름의 결과는 같고, `element_order: 1`은 비트까지 그대로입니다.
- `simcase`: `em.driven3d`가 메시 면을 함께 쓰는 두 이름을 뒤 이름의 경로에서 거절합니다. 그중 일부는 설명 없는 `KeyError`로 멈췄습니다. [3D 구동 전자기장](packages/simcase/em_driven3d.md).
