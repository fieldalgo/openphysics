# Fixed

## English

- `simcase`: **`joule.steady3d` refuses a heat flux or convection on a fixed-temperature face with a code and a path.** A document that fixed the temperature of `z1` and put a heat flux or convection on the same faces, under `z1` or another name such as `domain.z1`, ended in galerkin's error without a code ("inward_heat_flux on 'domain.z1' overlaps a fully prescribed temperature face"). It is now refused after meshing with `E-CONTRACT` at `physics.<n>.inward_heat_flux.<name>` (or `convection`), in the words `thermal.transient3d` uses ("domain.z1 names faces that z1 holds at a fixed temperature; a heat flux cannot act on a fully prescribed-temperature face"). Both kinds now take their natural conditions from `simcase.thermal3d_natural`; every result that solved before is byte-identical. [Steady 3D Joule heating](docs/packages/simcase/joule_steady3d.md).

## 한국어

- `simcase`: **`joule.steady3d`가 고정 온도 면의 열유속이나 대류를 코드와 경로를 붙여 거부합니다.** `z1`의 온도를 고정하고 같은 면에 `z1`이나 `domain.z1` 같은 다른 이름으로 열유속이나 대류를 준 문서는 코드 없는 galerkin 오류("inward_heat_flux on 'domain.z1' overlaps a fully prescribed temperature face")로 끝났습니다. 이제 메시한 뒤 `physics.<n>.inward_heat_flux.<name>`(또는 `convection`)의 `E-CONTRACT`로, `thermal.transient3d`와 같은 말("domain.z1 names faces that z1 holds at a fixed temperature; a heat flux cannot act on a fully prescribed-temperature face")로 거부합니다. 두 종류 모두 자연 조건을 `simcase.thermal3d_natural`에서 받으며, 전에 풀리던 모든 결과는 바이트 단위로 같습니다. [정상 3D Joule 가열](packages/simcase/joule_steady3d.md).
