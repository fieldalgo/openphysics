# Changed

## English

- `galerkin`, `simcase`: phase-field fracture after the review of its example.
  - The shipped `phase_field_edge_crack` example meshes its crack line at 0.01 mm (l/10) and the rest below l/2, so
    it runs without a warning. Seven load factors take it past the peak (463 kN/m at 1.4) to a broken ligament.
    The uniform 0.04 mm mesh before it gave a reaction 7 % below the mesh-converged value and missed the peak.
  - The length-scale warning measures the body's smaller extent: a 20 × 1 strip with l up to four times its width
    was silent, while a crack across it keeps only about tanh(H / (2 l)) of Gc.
  - A step that raises the load by more than 10 % and grows the crack by more than 2 l warns
    (`PhaseFieldLoadStepWarning`): the crack path then depends on the step.
  - A step warns once for its coarse triangles. Resolution and load-step warnings carry `step_index` and
    `load_factor`.
  - The document kind turns the engine's warnings into diagnostics (`W-RESOLUTION` at the load factors,
    `W-LOAD-STEP`, `W-LENGTH-SCALE`) instead of dropping them.
  - The page states that h ≤ l/2 resolves the band but is not an accuracy limit, and that a narrow remaining
    section and holes smaller than l are not warned.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#inputs-and-refusals),
  [documents](docs/packages/simcase/mechanics_phase_field_fracture2d.md).

## 한국어

- `galerkin`, `simcase`: 예제 검토를 반영한 상장 파괴.
  - 출하 예제 `phase_field_edge_crack`은 균열 선을 0.01 mm(l/10)로, 나머지를 l/2 아래로 메시해 경고 없이 돕니다. 하중계수
    일곱 개로 최고점(1.4에서 463 kN/m)을 지나 리가먼트가 끊어질 때까지 갑니다. 그 전의 고른 0.04 mm 메시는 반력이 메시
    수렴값보다 7 % 낮았고 최고점을 놓쳤습니다.
  - 길이 척도 경고는 몸체의 작은 쪽 길이를 봅니다. 폭의 네 배까지의 l을 준 20 × 1 띠가 조용했는데, 그 띠를 가로지르는
    균열은 Gc의 약 tanh(H / (2 l))만 지닙니다.
  - 하중을 10 % 넘게 올리며 균열을 2 l 넘게 키운 단계는 경고합니다(`PhaseFieldLoadStepWarning`). 그러면 균열 경로가 단계에
    따라 달라집니다.
  - 한 단계는 거친 삼각형에 대해 한 번만 경고합니다. 해상도·하중 단계 경고에는 `step_index`와 `load_factor`가 있습니다.
  - 문서 종류는 엔진 경고를 버리지 않고 진단으로 바꿉니다(하중계수의 `W-RESOLUTION`, `W-LOAD-STEP`, `W-LENGTH-SCALE`).
  - 페이지에 h ≤ l/2는 띠를 해상하지만 정확도 한계가 아니라는 것, 좁게 남은 단면과 l보다 작은 구멍은 경고하지 않는다는 것을
    적었습니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#입력과-거부),
  [문서](packages/simcase/mechanics_phase_field_fracture2d.md).
