# Added

## English

- `simcase`: **`em.eddy_current2d` document kind**, time-harmonic eddy currents in long conductors through `galerkin.eddy_current`: conductor currents with phases (peak values), flux walls or a return conductor, a uniform applied field, several frequencies, P1 or P2. Each run gives the fields, the loss and the impedance matrix per metre. It warns (`W-SKIN-DEPTH`) when an element at a conductor's surface is longer than the skin depth. Results equal direct engine calls bit for bit. One registered check is not met: a wire of 1 µm or 1 m radius does not reproduce the 1 mm result to 1e-9, because the mesh differs. [2D eddy currents at a frequency](docs/packages/simcase/em_eddy_current2d.md#validation).
- `physmat`: `applied_magnetic_flux_density` can be written in documents; diagnostic code `W-SKIN-DEPTH`.

## 한국어

- `simcase`: **`em.eddy_current2d` 문서 종류**, 긴 도체의 시간 조화 와전류를 `galerkin.eddy_current`로 풉니다. 위상이 있는 도체 전류(최댓값), 자속 벽 또는 귀환 도체, 균일 외부장, 여러 주파수, P1 또는 P2를 씁니다. 실행마다 장, 손실, 1 m당 임피던스 행렬을 냅니다. 도체 표면의 요소가 표피 깊이보다 길면 경고합니다(`W-SKIN-DEPTH`). 결과는 엔진을 직접 부른 값과 비트까지 같습니다. 등록한 검사 하나는 미충족입니다. 반지름 1 µm와 1 m 도선은 메시가 달라져 1 mm 결과를 1e-9까지 재현하지 못합니다. [주파수에서의 2D 와전류](packages/simcase/em_eddy_current2d.md#검증).
- `physmat`: `applied_magnetic_flux_density`를 문서에 적을 수 있습니다. 진단 코드 `W-SKIN-DEPTH`를 더했습니다.
