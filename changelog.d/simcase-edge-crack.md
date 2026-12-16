# Added

## English

- `simcase`: **crack-tip values on `mechanics.elasticity2d` rectangles.** An optional `edge_crack` (`side`, `mouth_position`, `length`, `integration_annulus_radii`) cuts a straight slit along the grid from a side and reports, per annulus, the J-integral, K_I, K_II and the energy release rate at its tip in the summary's `crack_tip` (`galerkin.fracture.crack_tip_integrals`). Validated against Tada's single-edge-cracked strip (a/b = 0.5 within 1.3 % at 128 cells across; a/b = 0.25 at −1.6 %, registered 1.5 %, not met), a direct engine run bit for bit and mesh convergence. A thermoelastic or region crack is refused. physmat: `integration_annulus_radii` may be written in documents. [Edge crack](docs/packages/simcase/mechanics2d.md#edge-crack-and-crack-tip-values).

## 한국어

- `simcase`: **`mechanics.elasticity2d` 직사각형의 균열 끝 값.** 선택 항목 `edge_crack`(`side`, `mouth_position`, `length`, `integration_annulus_radii`)은 한 변에서 격자를 따라 곧은 슬릿을 자르고, 그 끝의 J 적분, K_I, K_II, 에너지 해방률을 고리마다 요약의 `crack_tip`에 보고합니다(`galerkin.fracture.crack_tip_integrals`). Tada의 한쪽 가장자리 균열 띠(a/b = 0.5는 가로 128칸에서 1.3 % 이내, a/b = 0.25는 −1.6 %로 등록 기준 1.5 % 미충족), 엔진 직접 실행과의 비트 단위 일치, 메시 수렴으로 검증했습니다. 열탄성·영역 문서의 균열은 거부합니다. physmat: 문서에 `integration_annulus_radii`를 쓸 수 있습니다. [가장자리 균열](packages/simcase/mechanics2d.md#가장자리-균열과-균열-끝-값).
