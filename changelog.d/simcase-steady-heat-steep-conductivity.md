# Added

## English

- `galerkin`, `simcase`: **steady heat solves with conductivity tables that change steeply (`W-CONDUCTIVITY-RESOLUTION`).** A table that changed a hundredfold within a few kelvin was refused with "extend the table" although the solution lay inside it, or solved to a heat rate up to 64 % off without notice. A second try by way of milder tables now solves more of them, the refusal names the true cause, and a warning tells the solves whose elements are too large for the table. Solves that worked before keep every bit. Still refused: about a third of such steep tables. [Page](docs/packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply).

## 한국어

- `galerkin`, `simcase`: **급히 바뀌는 열전도도 표의 정상 열 풀이(`W-CONDUCTIVITY-RESOLUTION`).** 몇 K 안에서 백 배 바뀌는 표는 해가 표 안에 있는데도 "표를 넓히라"며 거부되거나, 열량이 64 %까지 틀린 채 아무 말 없이 풀렸습니다. 이제 더 완만한 표를 거치는 두 번째 시도로 더 많이 풀리고, 거부는 참된 까닭을 말하며, 표에 비해 요소가 너무 큰 풀이를 경고합니다. 전에 풀리던 해는 비트까지 같습니다. 이런 급한 표의 3분의 1쯤은 아직 거부됩니다. [문서](packages/simcase/thermal_conductivity_table.md#급히-바뀌는-표).
