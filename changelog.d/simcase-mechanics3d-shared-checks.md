# Changed

## English

- `simcase`: **the thermal-stress kind's material, support-note and roller-plane checks are shared helpers in `mechanics3d`.** `check_materials`, `support_notes` and `plane_axis` hold the checks that `validate_mechanics3d` ran inline, so a second 3D mechanics kind can use them. Messages, codes and results are unchanged. No behaviour changes. [Documentation](docs/packages/simcase/mechanics_thermoelastic3d.md).

## 한국어

- `simcase`: **열응력 종류의 재료, 지지 안내, 롤러 평면 검사가 `mechanics3d`의 공용 도우미가 됩니다.** `check_materials`, `support_notes`, `plane_axis`는 `validate_mechanics3d`가 안에서 하던 검사를 담아, 두 번째 3D 역학 종류가 같은 검사를 쓸 수 있게 합니다. 메시지, 코드, 결과는 같습니다. 동작은 바뀌지 않습니다. [문서](packages/simcase/mechanics_thermoelastic3d.md).
