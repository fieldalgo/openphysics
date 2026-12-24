# Added

## English

- `galerkin`, `simcase`: **MHD flows with inertia tell when they may have several steady states** (`MhdSteadyStatesWarning`; `W-MHD-ENGINE` in a document). Where only a weak current holds the liquid as a whole, the answer could depend on the units of the input without a word. `solve_mhd_flow` and `solve_mhd_flow_3d` now solve such a flow again from three other starts. The answers do not change. [MHD flow](docs/packages/galerkin/mhd.md).

## 한국어

- `galerkin`, `simcase`: **관성이 있는 자기 유체 유동에 정상 상태가 여럿일 수 있으면 알립니다**(`MhdSteadyStatesWarning`, 문서에서는 `W-MHD-ENGINE`). 약한 전류만이 액체를 통째로 막으면 답이 입력의 단위에 따라 말없이 달라질 수 있었습니다. 이제 `solve_mhd_flow`와 `solve_mhd_flow_3d`가 그런 유동을 다른 시작 셋에서 다시 풉니다. 답은 바뀌지 않습니다. [자기 유체 유동](packages/galerkin/mhd.md).
