# Fixed

## English

- `simcase`: refusals of the 3D stress and modal documents say what is wrong. `mechanics.elasticity3d`, `.thermoelastic3d`, `.hygrothermal3d` and `.transient_thermoelastic3d` answered a component held at zero (`prescribed_displacement`) with "a prescribed nonzero displacement is not taken yet"; they now say that zero components are not taken either. `mechanics.modes3d`, `.prestressed_modes3d` and `.rotating_modes3d` refused `material_axes` as an unknown key; they now say that they take isotropic materials only and name the kinds that read the axes. [Page](docs/packages/simcase/mechanics_thermoelastic3d.md#orthotropic-materials).

## 한국어

- `simcase`: 3D 응력·진동 문서의 거부 문구가 까닭을 바르게 말합니다. `mechanics.elasticity3d`, `.thermoelastic3d`, `.hygrothermal3d`, `.transient_thermoelastic3d`는 성분을 0으로 잡아도(`prescribed_displacement`) 0이 아닌 변위를 받지 않는다고 답했는데, 이제 0인 성분도 받지 않는다고 말합니다. `mechanics.modes3d`, `.prestressed_modes3d`, `.rotating_modes3d`는 `material_axes`를 모르는 키로 거부했는데, 이제 등방 재료만 받는다고 말하고 축을 읽는 종류를 알려 줍니다. [문서](packages/simcase/mechanics_thermoelastic3d.md#직교이방성-재료).
