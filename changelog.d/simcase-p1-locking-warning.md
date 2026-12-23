# Changed

## English

- `simcase`: **the 3D structure kinds warn when tetrahedra are too few or too long for a slender or thin body (`W-P1-LOCKING`, `W-P2-THIN-PLATE`).** A body that reaches at least two thicknesses from its supports with fewer than six linear tetrahedra across the thickness is reported before the solve, at `mesh.element_size`, with the size that would do. Such runs gave deflections up to 76 % too small and frequencies up to 93 % too high without a word, and worse on longer bodies. At `element_order: 2` a thin plate on long ten-node tetrahedra is reported. The kinds: `elasticity3d`, `modes3d`, `thermoelastic3d`, `transient_thermoelastic3d`, `buckling3d`, `harmonic3d`, `transient3d`, `response_spectrum3d`, `random_vibration3d` and `topology3d` (its starting shape only). `physics.<name>.accept` acknowledges it; `simcase run --strict` now exits 3 on such a document otherwise. Result arrays are unchanged; `summary.json` gains the diagnostic. [Rule and what it misses](docs/packages/simcase/mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending).
- `galerkin`: **`slender_solid3d.slender_solids`**, the rule behind these warnings, from a mesh and its supports. [Contract and measurements up to 1000 thicknesses](docs/packages/galerkin/slender_solid3d.md).

## 한국어

- `simcase`: **가늘거나 얇은 물체에 사면체가 모자라거나 너무 길면 3D 구조 종류가 경고합니다(`W-P1-LOCKING`, `W-P2-THIN-PLATE`).** 받침에서 두께의 2배 이상 뻗고 두께에 걸친 선형 사면체가 6개보다 적은 물체를 풀이 전에 `mesh.element_size`에서 알리고, 알맞은 크기를 적습니다. 지금까지 이런 실행은 처짐을 76 %까지 작게, 진동수를 93 %까지 높게 내면서 아무 말도 하지 않았고, 더 긴 물체에서는 더 나빴습니다. `element_order: 2`에서는 얇은 판에 긴 10절점 사면체를 쓴 경우를 알립니다. 대상은 `elasticity3d`, `modes3d`, `thermoelastic3d`, `transient_thermoelastic3d`, `buckling3d`, `harmonic3d`, `transient3d`, `response_spectrum3d`, `random_vibration3d`, `topology3d`(처음 형상만)입니다. `physics.<name>.accept`로 인정하며, 인정하지 않으면 `simcase run --strict`는 이런 문서에서 이제 3으로 끝납니다. 결과 배열은 그대로이고 `summary.json`에 진단이 더해집니다. [규칙과 놓치는 경우](packages/simcase/mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고).
- `galerkin`: **`slender_solid3d.slender_solids`**. 이 경고의 규칙을 메시와 받침에서 바로 씁니다. [계약과 길이가 두께의 1000배일 때까지의 측정](packages/galerkin/slender_solid3d.md).
