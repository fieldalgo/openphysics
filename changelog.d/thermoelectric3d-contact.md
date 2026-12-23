# Added

## English

- `galerkin`: `thermoelectric3d` takes electrical and thermal contact resistance between bodies that touch: potential and temperature jumps, with half of the contact's Joule heat entering each side. `physmat` registers the quantity name `electrical_contact_conductance` (S/m²), without material values. [Contract and validation](docs/packages/galerkin/thermoelectric3d.md#contact-resistance).

## 한국어

- `galerkin`: `thermoelectric3d`가 맞닿은 물체 사이의 전기·열 접촉 저항을 받습니다. 전위와 온도가 접촉에서 뛰고, 접촉 줄열은 양쪽에 반씩 들어갑니다. `physmat`에는 물리량 이름 `electrical_contact_conductance`(S/m²)가 더해지며 재료 값은 없습니다. [계약과 검증](packages/galerkin/thermoelectric3d.md#접촉-저항).
